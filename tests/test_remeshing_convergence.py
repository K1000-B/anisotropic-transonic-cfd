"""Verify feasibility, strict and constrained termination and stagnation."""

from contextlib import redirect_stdout
import io
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from test_remesher import ROOT
from adaptive_workflow import read_adaptation_config
from boundary_reference import BoundaryReference
from mesh_adaptation import FINAL_QUALITY, Mesh, MeshAdaptation, MetricField, Remesher
from remeshing_convergence import ConvergenceSettings, ConvergenceTracker, subdivision_feasible


class ConvergenceTests(unittest.TestCase):
    def triangle(self, scale=1.):
        points = np.array(((0., 0.), (.5, 0.), (.25, .87)))
        triangles = np.array(((0, 1, 2),))
        edges = np.array(((0, 1), (1, 2), (2, 0)))
        tags = np.array(("short", "outer", "outer"))
        reference = BoundaryReference(points, edges, tags)
        field = MetricField(points, triangles, np.tile(np.eye(2) * scale, (3, 1, 1)))
        mesh = Mesh(points, triangles, edges, tags, np.arange(3), field, boundary_reference=reference)
        return mesh, Remesher(mesh, field, .707, 1.41)

    def test_subdivision_feasibility_and_roundoff(self):
        self.assertIs(subdivision_feasible(.5, .707, 1.41), False)
        self.assertIs(subdivision_feasible(1.08, .9, 1.05), False)
        self.assertIs(subdivision_feasible(2.1, .707, 1.41), True)
        self.assertIsNone(subdivision_feasible(.707, .707, 1.41))

    def test_unavoidable_short_edge_constrained_and_strict_are_distinct(self):
        mesh, remesher = self.triangle()
        settings = ConvergenceSettings(window=3)
        diagnostics = {}
        with redirect_stdout(io.StringIO()) as output:
            result = MeshAdaptation(mesh, remesher).run(5, diagnostics, convergence=settings)
        self.assertEqual(result[-1], "constrained_convergence")
        self.assertEqual(output.getvalue().count("Pass "), 3)
        self.assertEqual(diagnostics["geometrically_unavoidable_violations"], 1)
        self.assertEqual(diagnostics["unresolved_violations"], 0)
        self.assertEqual(diagnostics["constrained_edge_count"], 2)
        self.assertEqual(diagnostics["constrained_violation_rms"], 0)
        self.assertAlmostEqual(diagnostics["unavoidable_violation_max"], np.log(.707/.5))

        mesh, remesher = self.triangle(scale=2.2)
        with redirect_stdout(io.StringIO()) as output:
            result = MeshAdaptation(mesh, remesher).run(5, {}, convergence=settings)
        self.assertEqual(result[-1], "strict_convergence")
        self.assertEqual(output.getvalue().count("Pass "), 1)

    def test_witness_does_not_exempt_all_children_of_an_infeasible_segment(self):
        mesh, remesher = self.triangle()
        self.assertIsNotNone(remesher.split(mesh.edge_ids[0, 1]))
        mesh.validate(check_fans=True)
        tracker = ConvergenceTracker(mesh, remesher, FINAL_QUALITY)
        tracker.observe(0, .2, (0, 0, 0, 0), [])
        self.assertEqual(tracker.last["infeasible_baseline_segments"], 1)
        self.assertEqual(tracker.last["geometrically_unavoidable_violations"], 0)
        self.assertGreaterEqual(tracker.last["unclassified_violations"], 2)
        self.assertGreater(tracker.last["constrained_violation_rms"], 0)

    def test_low_quality_or_activity_cannot_signal_practical_convergence(self):
        mesh, remesher = self.triangle()
        tracker = ConvergenceTracker(mesh, remesher, FINAL_QUALITY, ConvergenceSettings(window=3))
        for step in (1, 2):
            tracker.observe(step, .09, (0, 0, 0, 0), ())
        self.assertIsNone(tracker.termination())
        tracker.observe(3, .09, (0, 0, 0, 0), ())
        self.assertEqual(tracker.termination(), "stagnation")
        tracker.observe(4, .1, (0, 0, 0, 0), ())
        self.assertIsNone(tracker.termination())
        tracker.observe(5, .21, (1, 0, 0, 0), ())
        self.assertIsNone(tracker.termination())
        tracker.observe(6, .21, (0, 0, 0, 0), (.15,))
        self.assertIsNone(tracker.termination())

    def test_hard_limit_before_stability_can_be_observed(self):
        mesh, remesher = self.triangle()
        with redirect_stdout(io.StringIO()):
            result = MeshAdaptation(mesh, remesher).run(1, {}, convergence=ConvergenceSettings(window=3))
        self.assertEqual(result[-1], "iteration_limit")

    def test_case_config_defaults_and_overrides(self):
        config = next((ROOT / "04_euler_simulations").glob("*/adaptation.cfg"))
        defaults = read_adaptation_config(config)
        self.assertNotIn("BOUNDARY_ADAPTATION", defaults)
        self.assertEqual(defaults["CONVERGENCE_SETTINGS"], ConvergenceSettings())
        with TemporaryDirectory() as directory:
            updated = Path(directory) / "adaptation.cfg"
            text = config.read_text() + "\nREMESH_CONVERGENCE_WINDOW=3\nREMESH_MAX_VIOLATION=0.5\n"
            updated.write_text(text)
            options = read_adaptation_config(updated)
            self.assertEqual(options["CONVERGENCE_SETTINGS"].window, 3)
            self.assertEqual(options["CONVERGENCE_SETTINGS"].maximum_violation, .5)
            updated.write_text(text + "REMESH_MAX_DISPLACEMENT_RMS=-1\n")
            with self.assertRaisesRegex(ValueError, "positive"):
                read_adaptation_config(updated)
