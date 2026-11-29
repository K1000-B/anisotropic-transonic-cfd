"""Verify the polygonal reference independently of the working vertex numbering."""

import unittest

import numpy as np

from test_remesher import domain, state
from boundary_reference import BoundaryReference
from mesh_adaptation import Mesh


class BoundaryReferenceTests(unittest.TestCase):
    def setUp(self):
        self.data = domain(10, holes=True)
        self.points = self.data["points"]
        self.edges = self.data["boundary_edges"]
        self.tags = self.data["boundary_tags"]
        self.reference = BoundaryReference(self.points, self.edges, self.tags)

    def test_subdivision_and_reordering_across_components_and_markers(self):
        a, b = self.edges[0]
        point = (self.points[a] + self.points[b]) / 2
        coordinates = np.vstack((self.points, point))[::-1]
        # New node has index zero after the reversal.
        edges = np.vstack((self.edges[1:][::-1, ::-1], ((a, len(self.points)), (len(self.points), b))))
        edges = len(self.points) - edges
        tags = [*self.tags[1:][::-1], self.tags[0], self.tags[0]]
        permanent, associations, ordered, tags = self.reference.match(coordinates, edges, tags)
        self.assertNotIn(0, permanent)
        self.assertEqual(len(permanent), len(self.data["boundary_nodes"]))
        self.assertEqual(len(associations), len(self.edges) + 1)
        self.assertEqual(np.count_nonzero(np.asarray(tags) == self.tags[0]),
                         np.count_nonzero(self.tags == self.tags[0]) + 1)
        np.testing.assert_array_equal(coordinates[ordered[:2]], np.array([
            [self.points[a], point], [point, self.points[b]]]))

    def test_rejects_missing_or_displaced_vertex_and_marker_changes(self):
        for points, edges, tags in (
            (self.points, self.edges[1:], self.tags[1:]),
            (self.points + 1e-6, self.edges, self.tags),
            (self.points, self.edges, np.roll(self.tags, 1)),
        ):
            with self.assertRaises(ValueError):
                self.reference.match(points, edges, tags)

    def test_mesh_verifies_reference_and_detects_drift(self):
        data = domain(6)
        field, _, _ = state(data)
        reference = BoundaryReference(data["points"], data["boundary_edges"], data["boundary_tags"])
        mesh = Mesh(data["points"], data["triangles"], data["boundary_edges"], data["boundary_tags"],
                    data["boundary_nodes"], field, boundary_reference=reference)
        mesh.validate(check_fans=True)
        boundary = next(iter(mesh.permanent_boundary))
        mesh.vertices.xy[boundary, 0] += 1e-6
        with self.assertRaisesRegex(ValueError, "permanent"):
            mesh.validate()


class BoundaryOperationTests(unittest.TestCase):
    def setUp(self):
        self.points = np.array(((0., 0.), (1., 0.), (1., 1.), (0., 1.), (.5, .5)))
        self.triangles = np.array(((0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)))
        self.edges = np.array(((0, 1), (1, 2), (2, 3), (3, 0)))
        self.tags = np.array(("floor", "side", "roof", "side"))
        self.reference = BoundaryReference(self.points, self.edges, self.tags)

    def make(self, metric, points=None, triangles=None, edges=None, tags=None, **config):
        from mesh_adaptation import MetricField, Remesher

        points = self.points if points is None else points
        triangles = self.triangles if triangles is None else triangles
        edges = self.edges if edges is None else edges
        tags = self.tags if tags is None else tags
        tensors = np.broadcast_to(np.eye(2)*metric, (len(points), 2, 2)).copy()
        field = MetricField(points, triangles, tensors)
        mesh = Mesh(points, triangles, edges, tags, np.unique(edges), field,
                    boundary_reference=self.reference)
        return mesh, Remesher(mesh, field, .707, 1.5, **config)

    def test_refine_export_reimport_then_coarsen_to_baseline(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory

        from extract_solution import read_su2_mesh
        from mesh_adaptation import edge_key, write_su2

        mesh, remesher = self.make(4.)
        vertex = remesher.split(mesh.edge_ids[0, 1])
        self.assertIsNotNone(vertex)
        self.assertNotIn(vertex, mesh.permanent_boundary)
        np.testing.assert_array_equal(mesh.vertices.xy[vertex], [.5, 0.])
        self.assertEqual(mesh.length(mesh.edge_ids[edge_key(0, vertex)]), 1.)
        self.assertEqual(mesh.length(mesh.edge_ids[edge_key(1, vertex)]), 1.)
        self.assertFalse(remesher.swap(mesh.edge_ids[edge_key(0, vertex)]))
        self.assertFalse(remesher.relocate(vertex))
        mesh.validate(check_fans=True)
        with TemporaryDirectory() as work:
            path = Path(work) / "refined.su2"
            write_su2(path, *mesh.export())
            remeshed = read_su2_mesh(path)
        restored, coarsener = self.make(1., *remeshed)
        self.assertNotIn(vertex, restored.permanent_boundary)
        self.assertFalse(coarsener.collapse(restored.edge_ids[0, 3], set()))
        self.assertFalse(coarsener.collapse(restored.edge_ids[0, vertex], {vertex}))
        self.assertTrue(coarsener.collapse(restored.edge_ids[0, vertex], set()))
        self.assertFalse(restored.vertices.active[vertex])
        restored.validate(check_fans=True)
        coordinates, _, edges, tags = restored.export()
        np.testing.assert_array_equal(coordinates[edges], self.points[self.edges])
        np.testing.assert_array_equal(tags, self.tags)
        # The next boundary split reuses the freed vertex slot.
        again = coarsener.split(restored.edge_ids[0, 1])
        self.assertEqual(again, vertex)
        self.assertNotIn(again, restored.permanent_boundary)
        restored.validate(check_fans=True)

    def test_interior_collapses_to_existing_boundary_vertex(self):
        mesh, remesher = self.make(1.)
        self.assertTrue(remesher.collapse(mesh.edge_ids[0, 4], set()))
        mesh.validate(check_fans=True)
        points, triangles, edges, tags = mesh.export()
        np.testing.assert_array_equal(points[edges], self.points[self.edges])
        self.assertEqual(len(triangles), 2)
        np.testing.assert_array_equal(tags, self.tags)

    def test_reject_boundary_merge_that_would_immediately_split(self):
        mesh, remesher = self.make(4.)
        vertex = remesher.split(mesh.edge_ids[0, 1])
        remesher.collapse_threshold = 1.1
        self.assertFalse(remesher.collapse(mesh.edge_ids[0, vertex], set()))
        mesh.validate(check_fans=True)
        self.assertEqual(len(mesh.boundary_edges), 5)

    def test_split_only_preserves_polygonal_chain(self):
        angles = np.arange(6)*np.pi/3
        self.points = np.column_stack((np.r_[np.cos(angles), 0.], np.r_[np.sin(angles), 0.]))
        self.edges = np.column_stack((np.arange(6), np.roll(np.arange(6), -1)))
        self.triangles = np.column_stack((self.edges, np.full(6, 6)))
        self.tags = np.full(6, "polygon")
        self.reference = BoundaryReference(self.points, self.edges, self.tags)
        mesh, remesher = self.make(4., boundary_collapse=False)
        midpoint = remesher.split(mesh.edge_ids[0, 1])
        self.assertIsNotNone(midpoint)
        self.assertFalse(remesher.collapse(mesh.edge_ids[0, midpoint], set()))
        mesh.validate(check_fans=True)
        self.assertEqual(len(mesh.boundary_edges), 7)
