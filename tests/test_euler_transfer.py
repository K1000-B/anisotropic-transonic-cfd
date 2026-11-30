"""Analytical tests of Euler P1 transfer and the SU2 ASCII input contract."""

import csv
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "03_adaptive_workflow"))
from adaptive_workflow import prepare_cfd_config, read_assignments, warm_restart_gamma
from mesh_adaptation import write_su2
from transfer_euler_state import (
    HEADER, integral_diagnostics, interpolate_state, read_euler_state, transfer_euler_restart,
    validate_state, write_euler_restart,
)


class EulerTransferTests(unittest.TestCase):
    def setUp(self):
        self.points = np.array([[0., 0.], [1., 0.], [1., 1.], [0., 1.]])
        self.triangles = np.array([[0, 1, 2], [0, 2, 3]])
        self.edges = np.array([[0, 1], [1, 2], [2, 3], [3, 0]])
        self.tags = np.array(["outer"] * 4)

    @staticmethod
    def affine(points):
        x, y = points.T
        return np.column_stack((1+x, 0.7*x, -y, 8+x-y))

    def test_constant_affine_edge_and_vertex_recovery(self):
        target = np.vstack((self.points, [0.5, 0.5], [0.25, 0], [0.2, 0.3]))
        state = self.affine(self.points)
        result = interpolate_state(self.points, self.triangles, state, target, {})
        np.testing.assert_array_equal(result[:4], state)
        np.testing.assert_allclose(result, self.affine(target), atol=4e-15, rtol=0)
        constant = np.tile([1., 0.2, 0.3, 4.], (4, 1))
        result = interpolate_state(self.points, self.triangles, constant, target, {})
        np.testing.assert_allclose(result, np.repeat(constant[:1], len(target), axis=0),
                                   atol=4e-15, rtol=0)
        self.assertGreater(validate_state(result, 1.4, "Constant")["minimum_pressure"], 0)

    def test_source_diagonal_controls_non_affine_field(self):
        state = self.affine(self.points)
        state[2, 3] += 2.
        midpoint = np.array([[0.5, 0.5]])
        result = interpolate_state(self.points, self.triangles, state, midpoint, {})
        np.testing.assert_array_equal(result[0], (state[0] + state[2]) * .5)

    def test_equal_counts_distinct_meshes_and_integrals(self):
        source = np.vstack((self.points, [0.75, 0.5]))
        target = np.vstack((self.points, [0.25, 0.6]))
        faces = np.column_stack((self.edges, [4] * 4))
        state = self.affine(source)
        with TemporaryDirectory() as directory:
            root = Path(directory)
            source_mesh, target_mesh = root / "source.su2", root / "target.su2"
            write_su2(source_mesh, source, faces, self.edges, self.tags)
            write_su2(target_mesh, target, faces, self.edges, self.tags)
            old, new = root / "old.csv", root / "solution_flow.csv"
            write_euler_restart(old, source, state)
            diagnostics = {}
            transfer_euler_restart(source_mesh, old, target_mesh, new, 1.4, diagnostics)
            np.testing.assert_allclose(read_euler_state(new, target), self.affine(target), atol=4e-15, rtol=0)
            self.assertEqual(diagnostics["restart_validation"], "host_validated")
            self.assertEqual(diagnostics["interpolated_vertices"], len(target))
            for value in diagnostics["integrals"].values():
                self.assertLess(value["absolute_error"], 4e-15)

    def test_hole_and_arbitrary_markers(self):
        outer = 3 * self.points
        inner = self.points + 1
        points = np.vstack((outer, inner))
        faces = []
        for a, b in self.edges:
            faces.extend(((a, b, b+4), (a, b+4, a+4)))
        faces = np.asarray(faces)
        marked = np.vstack((self.edges, self.edges+4))
        tags = np.array(["polygon exterior"] * 4 + ["obstacle"] * 4)
        # An inner-boundary midpoint splits only its one incident face.
        target = np.vstack((points, [1.5, 1.]))
        target_faces = faces.copy()
        target_faces[1] = (0, 5, 8)
        target_faces = np.vstack((target_faces, [0, 8, 4]))
        target_edges = np.vstack((marked[:4], [4, 8], [8, 5], marked[5:]))
        with TemporaryDirectory() as directory:
            root = Path(directory)
            old_mesh, new_mesh = root / "old.su2", root / "new.su2"
            write_su2(old_mesh, points, faces, marked, tags)
            write_su2(new_mesh, target, target_faces, target_edges, np.append(tags, "obstacle"))
            write_euler_restart(root / "old.csv", points, self.affine(points))
            transfer_euler_restart(old_mesh, root / "old.csv", new_mesh, root / "new.csv", 1.4, {})
            np.testing.assert_allclose(read_euler_state(root / "new.csv", target), self.affine(target),
                                       atol=4e-15, rtol=0)
        diagnostics = {}
        with self.assertRaisesRegex(ValueError, "2 target points outside"):
            interpolate_state(points, faces, self.affine(points), np.array([[1.5, 1.5], [4., 2.]]),
                              diagnostics)
        self.assertEqual(diagnostics["unsupported_examples"][0]["coordinates"], [1.5, 1.5])

    def test_validation_and_serialization(self):
        state = self.affine(self.points)
        for column, bad in ((0, 0.), (0, -1.), (1, np.inf), (3, 0.), (3, np.nan)):
            invalid = state.copy()
            invalid[0, column] = bad
            with self.assertRaisesRegex(ValueError, r"PointIDs: \[0\]"):
                validate_state(invalid, 1.4, "Invalid")
        with TemporaryDirectory() as directory:
            path = Path(directory) / "restart.csv"
            write_euler_restart(path, self.points, state)
            with path.open() as stream:
                rows = list(csv.reader(stream))
            self.assertEqual(tuple(rows[0]), HEADER)
            self.assertEqual([int(row[0]) for row in rows[1:]], list(range(4)))
            np.testing.assert_array_equal(read_euler_state(path, self.points), state)
            with self.assertRaisesRegex(ValueError, "Coordinate mismatch"):
                read_euler_state(path, self.points[::-1])
            with self.assertRaises(FileExistsError):
                write_euler_restart(path, self.points, state)

    def test_integrals_report_zero_scale_and_nonconservative_transfer(self):
        state = np.tile([1., 0., 0., 3.], (4, 1))
        state[0, 3] += 1.
        values = integral_diagnostics(self.points, self.triangles, state, self.points,
                                      np.array([[0, 1, 3], [1, 2, 3]]), state)
        self.assertIsNone(values["Momentum_x"]["relative_error"])
        self.assertAlmostEqual(values["Energy"]["absolute_error"], 1/6)
        self.assertAlmostEqual(values["Energy"]["source"], 10/3)

    def test_configuration_keeps_physics_and_selects_steady_ascii_input(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            reference = root / "reference.cfg"
            reference.write_text("SOLVER= EULER\nFLUID_MODEL= IDEAL_GAS\nGAMMA_VALUE= 1.3\nAOA= 2.88\n")
            self.assertEqual(warm_restart_gamma(reference), 1.3)
            mesh = root / "mesh.su2"
            cold = prepare_cfd_config(reference, mesh, 10, root, "EULER", "Mach", {})
            self.assertEqual(read_assignments(cold)[1]["RESTART_SOL"], "NO")
            restart = root / "solution_flow.csv"
            write_euler_restart(restart, self.points, self.affine(self.points))
            warm = prepare_cfd_config(reference, mesh, 10, root, "EULER", "Mach", {}, restart=restart)
            self.assertEqual({key: read_assignments(warm)[1][key] for key in
                              ("RESTART_SOL", "SOLUTION_FILENAME", "READ_BINARY_RESTART", "AOA", "ITER")},
                             dict(RESTART_SOL="YES", SOLUTION_FILENAME="solution_flow",
                                  READ_BINARY_RESTART="NO", AOA="2.88", ITER="10"))
