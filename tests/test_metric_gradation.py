"""Check the affine-invariant SPD distance used for offline analysis."""

import unittest

import numpy as np

from investigate_metric_gradation import tensor_variation


class MetricVariationTests(unittest.TestCase):
    def test_generalized_eigenvalue_distance(self):
        first = np.array([[5., 2.], [2., 3.]])
        second = np.array([[7., -1.], [-1., 2.]])
        transform = np.array([[2., 1.], [0., 3.]])
        baseline = tensor_variation(first, second)
        self.assertAlmostEqual(tensor_variation(second, first), baseline)
        self.assertAlmostEqual(tensor_variation(transform.T @ first @ transform,
                                                transform.T @ second @ transform), baseline)
        self.assertAlmostEqual(tensor_variation(first, first), 0.)
        self.assertAlmostEqual(tensor_variation(first, 4*first), np.log(4.))
