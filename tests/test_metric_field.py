"""Analytical regressions for fixed P1 metric integration and domain coverage.

These small mathematical domains contain no CFD or experimental data. Run with
the checkout's designated Python environment, without Docker or solver calls.
"""

from pathlib import Path
import sys
import unittest

PROJECT_ROOT = Path(__file__).resolve().parents[1]
EXPECTED_ENVIRONMENT = PROJECT_ROOT / '.PROJECT_CFDvenv'
if (Path(sys.prefix).absolute() != EXPECTED_ENVIRONMENT
        or Path(sys.executable).absolute().parent != EXPECTED_ENVIRONMENT / 'bin'):
    raise RuntimeError('Use this checkout\'s .PROJECT_CFDvenv/bin/python.')

import numpy as np

sys.path.insert(0, str(PROJECT_ROOT / '02_mesh_adaptation'))
from mesh_adaptation import BARY_TOL, MIDPOINT_RTOL, build_metric_field


class MetricFieldTests(unittest.TestCase):
    def setUp(self):
        # Two unit squares with a conforming interface at x=1.
        self.points = np.array([[0., 0.], [1., 0.], [2., 0.],
                                [0., 1.], [1., 1.], [2., 1.]])
        self.triangles = np.array([[0, 1, 4], [0, 4, 3],
                                   [1, 2, 5], [1, 5, 4]])

    def field(self, factors=None):
        if factors is None:
            factors = np.ones(len(self.points))
        metrics = factors[:, None, None] * np.eye(2)[None, :, :]
        return build_metric_field(self.points, self.triangles, metrics)

    def test_roundoff_endpoint_and_nearly_tangent_multitriangle_segment(self):
        # Point containment accepts this roundoff-sized displacement. Strict
        # zero clipping used to amplify it into a gap > BARY_TOL in segment t.
        a, b = np.array([0.25, -2e-16]), np.array([1.75, 1e-6])
        self.assertGreater(2e-16 / (b[1] - a[1]), BARY_TOL)
        metric_at, length, midpoint = self.field()
        np.testing.assert_allclose(metric_at(a), np.eye(2), rtol=0, atol=0)
        self.assertAlmostEqual(length(a, b), np.linalg.norm(b-a), places=12)
        self.assertEqual(length(a, b), length(b, a))
        m = midpoint(a, b)
        self.assertLessEqual(abs(length(a, m) / length(a, b) - 0.5), MIDPOINT_RTOL)

    def test_affine_metric_integral_across_triangles(self):
        # M(x,y)=(1+x)I: integral sqrt(1+x) dx has a closed form.
        _, length, _ = self.field(1.0 + self.points[:, 0])
        a, b = np.array([0.25, 0.25]), np.array([1.75, 0.25])
        exact = (2.0/3.0) * ((1.0+b[0])**1.5 - (1.0+a[0])**1.5)
        self.assertLessEqual(abs(length(a, b)-exact) / exact, 10*BARY_TOL)

    def test_metric_midpoint_bisects_nonuniform_length(self):
        _, length, midpoint = self.field(1.0 + self.points[:, 0])
        a, b = np.array([0.1, 0.2]), np.array([1.9, 0.8])
        m = midpoint(a, b)
        np.testing.assert_array_equal(m, midpoint(b, a))
        self.assertLessEqual(abs(length(a, m) / length(a, b) - 0.5), 2*MIDPOINT_RTOL)

    def test_segment_on_source_edges(self):
        _, length, _ = self.field()
        for a, b in (([0., 0.], [2., 0.]), ([0., 1.], [2., 1.]),
                     ([1., 0.], [1., 1.])):
            self.assertAlmostEqual(length(a, b), np.linalg.norm(np.subtract(b, a)), places=12)

    def test_genuine_exterior_point_is_rejected(self):
        metric_at, length, _ = self.field()
        a, b = np.array([0.25, -1e-4]), np.array([1.75, 0.25])
        with self.assertRaises(ValueError):
            metric_at(a)
        with self.assertRaises(ValueError):
            length(a, b)

    def test_interior_endpoints_do_not_bridge_a_domain_gap(self):
        # Two disjoint source squares: valid endpoints do not imply coverage.
        points = np.array([[0., 0.], [1., 0.], [1., 1.], [0., 1.],
                           [2., 0.], [3., 0.], [3., 1.], [2., 1.]])
        triangles = np.array([[0, 1, 2], [0, 2, 3], [4, 5, 6], [4, 6, 7]])
        metrics = np.broadcast_to(np.eye(2), (len(points), 2, 2)).copy()
        metric_at, length, _ = build_metric_field(points, triangles, metrics)
        a, b = np.array([0.5, 0.5]), np.array([2.5, 0.5])
        metric_at(a)
        metric_at(b)
        with self.assertRaises(ValueError):
            length(a, b)

    def test_source_arrays_are_unchanged(self):
        points, triangles = self.points.copy(), self.triangles.copy()
        _, length, midpoint = self.field()
        a, b = np.array([0.2, 0.2]), np.array([1.8, 0.7])
        length(a, b)
        midpoint(a, b)
        np.testing.assert_array_equal(self.points, points)
        np.testing.assert_array_equal(self.triangles, triangles)


if __name__ == '__main__':
    unittest.main()
