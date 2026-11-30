"""Topology-only populations and their diagnostic invariants."""

from contextlib import redirect_stdout
import io
import unittest

import numpy as np

from test_remesher import domain, state
from benchmark_remesher import ROOT, square
from boundary_reference import BoundaryReference
from mesh_adaptation import FINAL_QUALITY, Mesh, MetricField, Remesher
from remeshing_populations import OperationPopulations, classify, statistics


def mesh_from(data, protected=None):
    points = data["points"]
    field = MetricField(points, data["triangles"], np.tile(np.eye(2), (len(points), 1, 1)))
    baseline = BoundaryReference(points, data["boundary_edges"], data["boundary_tags"])
    mesh = Mesh(points, data["triangles"], data["boundary_edges"], data["boundary_tags"],
                data["boundary_nodes"] if protected is None else protected, field, boundary_reference=baseline)
    return mesh, Remesher(mesh, field, .707, 1.41)


class PopulationTests(unittest.TestCase):
    def independent_masks(self, mesh):
        result = classify(mesh)
        boundary = set(mesh.boundary_edges.ravel())
        faces = {face: bool(set(mesh.triangles.nodes[face]) & boundary) for face in result.faces}
        np.testing.assert_array_equal(result.boundary_adjacent, list(faces.values()))
        np.testing.assert_array_equal(result.boundary_influenced,
                                     [any(faces[face] for face in mesh.owners(edge)) for edge in result.edges])
        return result

    def test_zero_one_two_and_three_boundary_vertices(self):
        data = square(5)
        mesh, _ = mesh_from(data)
        populations = self.independent_masks(mesh)
        counts = populations.boundary_vertices[mesh.triangles.nodes[populations.faces]].sum(axis=1)
        self.assertEqual(set(counts), {0, 1, 2, 3})
        self.assertTrue(populations.boundary_adjacent[counts == 1].all())
        self.assertFalse(populations.boundary_adjacent[counts == 0].any())
        endpoints_free = ~populations.boundary_vertices[mesh.edges.endpoints[populations.edges]].any(axis=1)
        self.assertTrue(np.any(endpoints_free & populations.boundary_influenced))
        protected = np.union1d(data["boundary_nodes"], [12])
        other, _ = mesh_from(data, protected)
        np.testing.assert_array_equal(classify(other).boundary_adjacent, populations.boundary_adjacent)

    def test_multiple_components_and_arbitrary_markers(self):
        data = domain(10, holes=True)
        used = np.unique(data["triangles"])
        renumber = np.full(len(data["points"]), -1)
        renumber[used] = np.arange(len(used))
        data.update(points=data["points"][used], triangles=renumber[data["triangles"]],
                    boundary_edges=renumber[data["boundary_edges"]],
                    boundary_nodes=renumber[data["boundary_nodes"]])
        mesh, _ = mesh_from(data)
        result = self.independent_masks(mesh)
        self.assertTrue(result.boundary_adjacent.any())
        self.assertTrue((~result.boundary_adjacent).any())
        fields = statistics(mesh, .707, 1.41, FINAL_QUALITY,
                            np.zeros(len(result.edges), dtype=bool), np.zeros(len(result.edges), dtype=bool))
        for entity in ("edge", "quality"):
            self.assertEqual(fields[f"all_{entity}_count"],
                             fields[f"pure_interior_{entity}_count"]+fields[f"boundary_influenced_{entity}_count"])
            self.assertAlmostEqual(fields[f"pure_interior_{entity}_fraction"]
                                   + fields[f"boundary_influenced_{entity}_fraction"], 1.)

    def test_boundary_edits_refresh_membership_and_event_attribution(self):
        data = square(5)
        mesh, remesher = mesh_from(data)
        observer = OperationPopulations(mesh)
        initial = self.independent_masks(mesh)
        edge = mesh.edge_ids[0, 1]
        self.assertEqual(observer.population("split", edge), "boundary_influenced")
        vertex = remesher.split(edge)
        self.assertIsNotNone(vertex)
        observer.split(vertex)
        mesh.validate(check_fans=True)
        after = self.independent_masks(mesh)
        self.assertEqual(int(after.boundary_vertices.sum()), int(initial.boundary_vertices.sum())+1)
        self.assertIn(vertex, observer.boundary_vertices)
        endpoints = [0, vertex]
        self.assertTrue(remesher.collapse(mesh.edge_ids[0, vertex], set()))
        observer.collapse(endpoints)
        mesh.validate(check_fans=True)
        self.assertNotIn(vertex, observer.boundary_vertices)
        result = self.independent_masks(mesh)
        self.assertEqual(result.boundary_vertices.sum(), initial.boundary_vertices.sum())
        self.assertFalse(mesh.vertices.active[vertex])
        reused = remesher.split(mesh.edge_ids[0, 1])
        self.assertEqual(reused, vertex)
        observer.split(reused)
        mesh.validate(check_fans=True)
        self.assertIn(reused, observer.boundary_vertices)
        self.independent_masks(mesh)

    def test_empty_interior_is_explicit(self):
        mesh, _ = mesh_from(square(2))
        result = statistics(mesh, .707, 1.41, FINAL_QUALITY)
        self.assertEqual(result["pure_interior_edge_count"], 0)
        self.assertEqual(result["pure_interior_quality_count"], 0)
        self.assertIsNone(result["pure_interior_conformity"])
        self.assertIsNone(result["pure_interior_quality_min"])

    def test_a_pure_triangle_can_have_no_pure_edge(self):
        outer = np.array(((0., 0.), (3., 0.), (1.5, 2.6)))
        inner = outer.mean(axis=0)+.3*(outer-outer.mean(axis=0))
        triangles = [(3, 4, 5)]
        for a in range(3):
            b = (a+1) % 3
            triangles.extend(((a, b, b+3), (a, b+3, a+3)))
        mesh, _ = mesh_from(dict(
            points=np.vstack((outer, inner)), triangles=np.array(triangles),
            boundary_edges=np.array(((0, 1), (1, 2), (2, 0))),
            boundary_tags=np.array(("first", "second", "third")), boundary_nodes=np.arange(3)))
        fields = statistics(mesh, .707, 1.41, FINAL_QUALITY)
        self.assertEqual(fields["pure_interior_quality_count"], 1)
        self.assertEqual(fields["pure_interior_edge_count"], 0)


class InteriorStoppingTests(unittest.TestCase):
    def tracker(self, *, enabled=True):
        from remeshing_convergence import ConvergenceSettings, ConvergenceTracker

        data = square(5)
        # A permanent short segment and a skinny adjacent triangle in a square.
        # All pure interior lengths and qualities stay those of the regular grid.
        x, y = np.meshgrid(np.linspace(0, 1, 5), np.linspace(0, 1, 5))
        data["points"] = np.column_stack((x.ravel(), y.ravel()))
        data["points"][1, 0] = .001
        points = data["points"]
        field = MetricField(points, data["triangles"], np.tile(np.eye(2)*16, (len(points), 1, 1)))
        baseline = BoundaryReference(points, data["boundary_edges"], data["boundary_tags"])
        mesh = Mesh(points, data["triangles"], data["boundary_edges"], data["boundary_tags"],
                    data["boundary_nodes"], field, boundary_reference=baseline)
        remesher = Remesher(mesh, field, .707, 2.1)
        settings = ConvergenceSettings()
        tracker = ConvergenceTracker(mesh, remesher, FINAL_QUALITY, settings,
                                     interior_convergence=enabled)
        mesh.validate(check_fans=True)
        return mesh, remesher, tracker

    def observe_window(self, tracker, mesh):
        for step in range(1, 6):
            tracker.observe(step, float(mesh.triangles.quality[mesh.triangles.ids()].min()), (0, 0, 0, 0), ())

    def test_conforming_interior_with_valid_poor_boundary_quality(self):
        mesh, _, tracker = self.tracker()
        self.observe_window(tracker, mesh)
        self.assertLess(tracker.last["all_quality_min"], .20)
        self.assertGreater(tracker.last["pure_interior_quality_min"], .20)
        self.assertEqual(tracker.last["unresolved_marked_boundary_violations"], 0)
        self.assertGreater(tracker.last["pure_interior_quality_count"], 0)
        self.assertEqual(tracker.termination(), "interior_convergence")
        tracker.interior_convergence = False
        self.assertEqual(tracker.termination(), "stagnation")

    def test_threshold_and_window_failures_are_retained(self):
        for field, value in (("conformity", .97), ("rms", .051), ("maximum", .351),
                             ("quality", .199), ("boundary", 1), ("edges", 0), ("triangles", 0)):
            with self.subTest(field=field):
                mesh, _, tracker = self.tracker()
                self.observe_window(tracker, mesh)
                sample = dict(zip(("edges", "triangles", "conformity", "rms", "maximum", "quality", "boundary"),
                                  tracker.interior_window[0]))
                sample[field] = value
                tracker.interior_window[0] = tuple(sample.values())
                self.assertEqual(tracker.termination(), "stagnation")
        mesh, _, tracker = self.tracker()
        for step in range(1, 5):
            tracker.observe(step, .01, (0, 0, 0, 0), ())
        self.assertIsNone(tracker.termination())

    def test_unresolved_interior_or_marked_edge_prevents_interior_success(self):
        for marked in (False, True):
            mesh, _, tracker = self.tracker()
            result = classify(mesh)
            selected = mesh.edges.ids()[mesh.edges.frozen[mesh.edges.ids()]] if marked \
                else result.edges[~result.boundary_influenced]
            edge = next(edge for edge in selected if mesh.edges.length[edge] > .707)
            mesh.edges.length[edge] = 4.
            self.observe_window(tracker, mesh)
            if marked:
                self.assertGreater(tracker.last["unresolved_marked_boundary_violations"], 0)
            else:
                self.assertGreater(tracker.last["pure_interior_violation_max"], .35)
            self.assertEqual(tracker.termination(), "stagnation")

    def test_global_motion_gates_and_constrained_priority(self):
        mesh, _, tracker = self.tracker()
        self.observe_window(tracker, mesh)
        original = tracker.window[0]
        tracker.window[0] = (*original[:4], .021, 0.)
        self.assertIsNone(tracker.termination())
        tracker.window[0] = (*original[:4], 0., .081)
        self.assertIsNone(tracker.termination())
        tracker.window.clear()
        tracker.window.extend([(1., 0., 0., .9, 0., 0.)] * 5)
        self.assertEqual(tracker.termination(), "constrained_convergence")

    def test_final_validity_failure_has_priority_over_success(self):
        from unittest.mock import patch
        from mesh_adaptation import MeshAdaptation, MeshValidationError
        from remeshing_convergence import ConvergenceTracker

        mesh, remesher, tracker = self.tracker()
        with (patch.object(ConvergenceTracker, "termination", return_value="interior_convergence"),
              patch.object(mesh, "_validate_fans", side_effect=MeshValidationError("Invalid vertex fan")),
              redirect_stdout(io.StringIO())):
            with self.assertRaisesRegex(MeshValidationError, "fan"):
                MeshAdaptation(mesh, remesher).run(1, {}, convergence=tracker.settings)

    def test_strict_success_has_priority_over_interior(self):
        from unittest.mock import patch
        from test_remeshing_convergence import ConvergenceTests
        from mesh_adaptation import MeshAdaptation
        from remeshing_convergence import ConvergenceSettings, ConvergenceTracker

        mesh, remesher = ConvergenceTests().triangle(scale=2.2)
        with (patch.object(ConvergenceTracker, "termination", side_effect=AssertionError("Lower priority called")),
              redirect_stdout(io.StringIO())):
            result = MeshAdaptation(mesh, remesher).run(5, {}, convergence=ConvergenceSettings())
        self.assertEqual(result[-1], "strict_convergence")

    def test_local_numerical_operations_match_mission02_source(self):
        import ast
        import subprocess

        current = ast.parse((ROOT / "02_mesh_adaptation/mesh_adaptation.py").read_text())
        reference = ast.parse(subprocess.check_output(
            ["git", "show", "a51f57d:02_mesh_adaptation/mesh_adaptation.py"], cwd=ROOT, text=True))
        keep = ("MetricField", "Mesh", "Remesher", "recover_hessian", "regularised_curvature",
                "optimal_metric", "bounded_metric", "metric_quality", "_triangle_properties",
                "build_metric_field", "write_su2")
        def definitions(tree):
            return {node.name: ast.dump(node, include_attributes=False) for node in tree.body
                    if isinstance(node, (ast.FunctionDef, ast.ClassDef)) and node.name in keep}
        self.assertEqual(definitions(current), definitions(reference))


class InteriorRegressionTests(unittest.TestCase):
    def test_disabled_policy_recovers_mission02_trace_and_export(self):
        from pathlib import Path
        import subprocess
        import sys
        from tempfile import TemporaryDirectory
        from report_interior_convergence import verify

        with TemporaryDirectory() as work:
            directory = Path(work)
            reference = directory / "reference"
            reference.mkdir()
            for name in ("mesh_adaptation", "remeshing_convergence", "remeshing_history", "boundary_reference"):
                source = subprocess.check_output(["git", "show", f"a51f57d:02_mesh_adaptation/{name}.py"],
                                                 cwd=ROOT, text=True)
                (reference / f"{name}.py").write_text(source)
            for label, source in (("old", reference / "mesh_adaptation.py"),
                                  ("new", ROOT / "02_mesh_adaptation/mesh_adaptation.py")):
                subprocess.run([sys.executable, "-B", str(ROOT / "tests/benchmark_interior_convergence.py"),
                                str(source), str(directory / label), "--square", "8",
                                "--passes", "5", "--policy", "practical", "--trace"],
                               cwd=ROOT, check=True, capture_output=True, text=True, timeout=60)
            verify(directory / "old", directory / "new")

    def test_new_configuration_toggle_and_history_schema(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from adaptive_workflow import HISTORY_FIELDS, read_adaptation_config
        from remeshing_populations import POPULATION_FIELDS

        source = next((ROOT / "04_euler_simulations").glob("*/adaptation.cfg"))
        self.assertNotIn("REMESH_INTERIOR_CONVERGENCE", read_adaptation_config(source))
        with TemporaryDirectory() as work:
            config = Path(work) / "adaptation.cfg"
            config.write_text(source.read_text()+"\nREMESH_INTERIOR_CONVERGENCE=NO\n")
            self.assertFalse(read_adaptation_config(config)["REMESH_INTERIOR_CONVERGENCE"])
        self.assertTrue(set(POPULATION_FIELDS).issubset(HISTORY_FIELDS))
        self.assertEqual(len(HISTORY_FIELDS), len(set(HISTORY_FIELDS)))
