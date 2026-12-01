"""Exercise straight-segment boundary moves and their local safeguards."""

from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "02_mesh_adaptation"))
from extract_solution import read_su2_mesh
from mesh_adaptation import Mesh, MetricField, Remesher, _relocate_boundary, edge_key, write_su2
from boundary_reference import BoundaryReference


class BoundaryRelocationTests(unittest.TestCase):
    def triangle(self, *, top=(1., 1.), tensors=None):
        points = np.array([(0., 0.), (2., 0.), top, (.35, 0.)])
        faces = np.array([(0, 3, 2), (3, 1, 2)])
        reference_edges = np.array([(0, 1), (1, 2), (2, 0)])
        reference = BoundaryReference(points, reference_edges, ["segment", "right", "left"])
        edges = np.array([(0, 3), (3, 1), (1, 2), (2, 0)])
        tags = ["segment", "segment", "right", "left"]
        return self.remesher(points, faces, edges, tags, reference, tensors)

    @staticmethod
    def remesher(points, faces, edges, tags, reference, tensors=None):
        if tensors is None:
            tensors = np.broadcast_to(np.eye(2), (len(points), 2, 2))
        field = MetricField(points, faces, tensors)
        mesh = Mesh(points, faces, edges, tags, np.unique(edges), field, boundary_reference=reference)
        remesher = Remesher(mesh, field, .707, 1.41)
        remesher.tracker = object()  # Enable the existing rejection-reason mechanism.
        remesher.displacements = []
        return remesher

    def test_exact_midpoint_and_metric_displacement(self):
        r = self.triangle()
        m = r.mesh
        old_length = m.length(m.edge_ids[0, 3])
        old_owners = m.triangles.nodes[m.triangles.ids()].copy()
        moved = _relocate_boundary(r, 3, [0, 1])
        self.assertIsNotNone(moved)
        np.testing.assert_array_equal(m.vertices.xy[3], (1., 0.))
        self.assertAlmostEqual(moved[0], .65)
        self.assertEqual(moved[1], 2)
        self.assertGreater(moved[2], 0.)
        self.assertEqual(r.displacements, [moved[0]])
        self.assertLess(old_length, .707)
        self.assertAlmostEqual(m.length(m.edge_ids[0, 3]), m.length(m.edge_ids[1, 3]))
        np.testing.assert_array_equal(old_owners, m.triangles.nodes[m.triangles.ids()])
        m.validate(check_fans=True)

    def test_nonuniform_metric_and_successive_exports(self):
        r = self.triangle(tensors=np.repeat(np.eye(2)[None], 4, axis=0)
                          * np.array([.81, 1.21, 1., .88])[:, None, None])
        reference = r.mesh.boundary_reference
        midpoint = r.field.midpoint(r.mesh.vertices.xy[0], r.mesh.vertices.xy[1])
        self.assertNotAlmostEqual(midpoint[0], 1.)
        self.assertIsNotNone(_relocate_boundary(r, 3, [0, 1]))
        np.testing.assert_allclose(r.mesh.vertices.xy[3], midpoint, atol=1e-12, rtol=0)
        with TemporaryDirectory() as directory:
            path = Path(directory) / "mesh.su2"
            write_su2(path, *r.mesh.export())
            loaded = read_su2_mesh(path)
        next_cycle = self.remesher(*loaded, reference)
        self.assertNotIn(3, next_cycle.mesh.permanent_boundary)
        self.assertIsNotNone(_relocate_boundary(next_cycle, 3, [1, 0]))
        np.testing.assert_allclose(next_cycle.mesh.vertices.xy[3], (1., 0.), atol=1e-12, rtol=0)
        next_cycle.mesh.validate(check_fans=True)

    def test_permanent_junction_and_neighbor_crossing(self):
        r = self.triangle()
        self.assertIsNone(_relocate_boundary(r, 0, [2, 3]))
        self.assertEqual(r.rejection_reason, "boundary")
        with patch.object(r.field, "midpoint", return_value=np.array([2., 0.])):
            self.assertIsNone(_relocate_boundary(r, 3, [0, 1]))
        self.assertEqual(r.rejection_reason, "geometry")
        np.testing.assert_array_equal(r.mesh.vertices.xy[3], (.35, 0.))

    def test_quality_and_geometry_rejections_leave_mesh_unchanged(self):
        r = self.triangle(top=(.35, .2))
        self.assertIsNone(_relocate_boundary(r, 3, [0, 1]))
        self.assertEqual(r.rejection_reason, "quality")
        np.testing.assert_array_equal(r.mesh.vertices.xy[3], (.35, 0.))
        reference = r._reference([0, 1], guard=True)
        # Inverting a cavity must fail before edge caches are updated.
        self.assertIsNone(r._candidate_geometry(
            [(0, 3, 2)], r._geometry_stencil([(0, 3, 2)], (3,)),
            {3: ((-.35, 0.), (1., 0., 1.), 0, -1)}, reference, True))
        self.assertEqual(r.rejection_reason, "geometry")

    def test_disjoint_marked_components_are_preserved(self):
        # One polygon with a square hole. Refine a single edge of the hole.
        square = np.array([(0., 0.), (1., 0.), (1., 1.), (0., 1.)])
        points = np.vstack((3*square, 1+square, [1.35, 1.]))
        points[0, 0] = 1.4
        loop = [(0, 1), (1, 2), (2, 3), (3, 0)]
        faces = [(a, b, b+4) for a, b in loop]
        faces.extend([(0, 5, 8), (0, 8, 4), (1, 6, 5), (2, 7, 6), (3, 4, 7)])
        reference_edges = np.array(loop + [(b+4, a+4) for a, b in loop])
        tags = ["exterior"]*4 + ["component"]*4
        reference = BoundaryReference(points, reference_edges, tags)
        edges = np.vstack((reference_edges[:4], (5, 8), (8, 4), reference_edges[5:]))
        r = self.remesher(points, np.asarray(faces), edges, tags + ["component"], reference)
        before = r.mesh.vertices.xy.copy()
        self.assertIsNotNone(_relocate_boundary(r, 8, [4, 5]))
        r.mesh.validate(check_fans=True)
        self.assertEqual(r.mesh.boundary_segments[edge_key(4, 8)], 4)
        np.testing.assert_array_equal(r.mesh.vertices.xy[:8], before[:8])
