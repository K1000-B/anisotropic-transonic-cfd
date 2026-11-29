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
