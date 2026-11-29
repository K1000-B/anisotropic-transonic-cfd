"""Topology-only populations and their diagnostic invariants."""

from contextlib import redirect_stdout
import io
import unittest

import numpy as np

from test_remesher import domain, state
from benchmark_remesher import square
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

    def test_empty_interior_is_explicit(self):
        mesh, _ = mesh_from(square(2))
        result = statistics(mesh, .707, 1.41, FINAL_QUALITY)
        self.assertEqual(result["pure_interior_edge_count"], 0)
        self.assertEqual(result["pure_interior_quality_count"], 0)
        self.assertIsNone(result["pure_interior_conformity"])
        self.assertIsNone(result["pure_interior_quality_min"])
