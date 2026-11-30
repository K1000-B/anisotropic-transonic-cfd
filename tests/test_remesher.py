"""Code verification of differential recovery, cavity edits and public I/O."""

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from benchmark_remesher import ROOT, square

import numpy as np

sys.path[:0] = [str(ROOT / stage) for stage in ('02_mesh_adaptation', '03_adaptive_workflow')]
from adaptive_workflow import read_adaptation_config, validate_mesh
from extract_solution import identify_boundary_nodes
from mesh_adaptation import (
    MIDPOINT_RTOL, Mesh, MetricField, Remesher, bounded_metric, build_metric_field,
    complexity, element_gradients, incident_triangles, metric_quality, optimal_metric,
    recover_hessian, regularised_curvature, triangle_geometry,
)


def domain(n, *, holes=False):
    data = square(n)
    if holes:
        triangles = data['triangles']
        centers = data['points'][triangles].mean(axis=1)
        keep = ~((centers > 1/3).all(axis=1) & (centers < 2/3).all(axis=1))
        triangles = triangles[keep]
        pairs = np.sort(triangles[:, [[0, 1], [1, 2], [2, 0]]], axis=2).reshape(-1, 2)
        edges, counts = np.unique(pairs, axis=0, return_counts=True)
        boundary = edges[counts == 1]
        data.update(triangles=triangles, boundary_edges=boundary, boundary_nodes=np.unique(boundary))
    data['boundary_tags'] = np.resize(np.array(['wall', 'outlet', 'arbitrary']),
                                     len(data['boundary_edges']))
    return data


def state(data):
    points = data['points']
    factors = 1+points[:, 0] + 0.4*points[:, 1]
    metric = np.array(((45., 4.), (4., 18.)))[None] * factors[:, None, None]
    field = MetricField(points, data['triangles'], metric)
    mesh = Mesh(points, data['triangles'], data['boundary_edges'],
                data['boundary_tags'], data['boundary_nodes'], field)
    return field, mesh, Remesher(mesh, field, .707, 1.41)


class DifferentialTests(unittest.TestCase):
    def test_linear_gradient_and_quadratic_interior_hessian(self):
        data = square(9)
        x, y = np.meshgrid(np.linspace(0, 1, 9), np.linspace(0, 1, 9))
        points = np.column_stack((x.ravel(), y.ravel()))
        triangles = data['triangles']
        B, area = triangle_geometry(points, triangles)
        gradient = element_gradients(triangles, 2*points[:, 0]-3*points[:, 1]+7, B)
        np.testing.assert_allclose(gradient, np.broadcast_to([2., -3.], gradient.shape), atol=1e-13)
        area_sums = np.bincount(triangles.ravel(), weights=np.repeat(area, 3), minlength=len(points))
        scalar = x.ravel()**2 + 3*x.ravel()*y.ravel() + 2*y.ravel()**2
        hessian = recover_hessian(triangles, scalar, B, None, area, area_sums)
        legacy_api = recover_hessian(triangles, scalar, B, incident_triangles(triangles, len(points)),
                                     area, area_sums)
        np.testing.assert_allclose(hessian, legacy_api, atol=1e-13)
        interior = hessian.reshape(9, 9, 2, 2)[2:-2, 2:-2]
        expected = np.broadcast_to([[2., 3.], [3., 4.]], interior.shape)
        np.testing.assert_allclose(interior, expected, rtol=0, atol=1e-12)

    def test_complexity_size_bounds_positive_definiteness_and_aspect_limit(self):
        hessian = np.array([[[5., 2.], [2., -1.]], [[1., 0.], [0., 500.]],
                            [[0., 0.], [0., 0.]]])
        area = np.array([.2, .3, .5])
        curvature, det = regularised_curvature(hessian, 1e-3)
        self.assertTrue(np.all(np.linalg.eigvalsh(curvature) >= 1e-3*(1-1e-12)))
        optimal, target, _ = optimal_metric(area, curvature, det, 40, 2)
        bounded, _ = bounded_metric(optimal, area, target, .05, .5, 2.)
        eigenvalues = np.linalg.eigvalsh(bounded)
        self.assertAlmostEqual(target, np.sqrt(3)/2*40)
        self.assertLess(abs(complexity(area, bounded)/target-1), 1e-10)
        self.assertTrue(np.all(eigenvalues >= 4*(1-1e-12)))
        self.assertTrue(np.all(eigenvalues <= 400*(1+1e-12)))
        self.assertTrue(np.all(eigenvalues[:, 1]/eigenvalues[:, 0] <= 4*(1+1e-12)))


class IntegrationTests(unittest.TestCase):
    def test_crossing_distinct_affine_regions_walk_and_subdivision(self):
        points = np.array([[0., 0.], [1., 0.], [2., 0.], [0., 1.], [1., 1.], [2., 1.]])
        triangles = np.array([[0, 1, 4], [0, 4, 3], [1, 2, 5], [1, 5, 4]])
        # M = (1+x)I for x<1 and (2+4(x-1))I for x>1.
        factors = 1+points[:, 0]+3*np.maximum(0, points[:, 0]-1)
        tensors = factors[:, None, None]*np.eye(2)
        field = MetricField(points, triangles, tensors)
        a, b = (.2, .31), (1.8, .31)
        ma, ha = field.sample(a)
        mb, hb = field.sample(b)
        length, support = field.segment(a, b, ma, mb, ha, hb)
        exact = (2/3)*(2**1.5-1.2**1.5) + (2/12)*(5.2**1.5-2**1.5)
        self.assertAlmostEqual(length, exact, places=13)
        self.assertEqual(field.segment_fallbacks, 0)
        self.assertGreater(len(support), 1)
        t, left, right = field.bisect(a, b, ma, mb, length, support)
        middle = a[0]+(b[0]-a[0])*t, a[1]
        for x, y, child in ((a, middle, left), (middle, b, right)):
            self.assertAlmostEqual(field.length(x, y), length/2, places=13)
            if isinstance(child, tuple):
                self.assertAlmostEqual(sum(piece[3] for piece in child), length/2, places=13)
                self.assertAlmostEqual(child[-1][0], 1.)
        self.assertLess(abs(field.length(a, middle)/length-.5), MIDPOINT_RTOL)
        with self.assertRaises(ValueError):
            field.metrics[0, 0] = 5
        old = field.at(a)
        tensors[:] = 0.
        points[:] = 0.
        np.testing.assert_array_equal(field.at(a), old)

    def test_interior_endpoints_cannot_bridge_a_hole(self):
        data = domain(4, holes=True)
        field, mesh, _ = state(data)
        a, b = (.2, .5), (.8, .5)
        field.at(a)
        field.at(b)
        with self.assertRaisesRegex(ValueError, 'source domain'):
            field.length(a, b)
        area = mesh.triangles.area[mesh.triangles.ids()].sum()/2
        self.assertGreater(area, .85)
        self.assertLess(area, .93)


class CavityTests(unittest.TestCase):
    def check_mesh(self, mesh, field, data):
        mesh.validate(check_fans=True)
        points, triangles, edges, tags = mesh.export()
        self.assertEqual(len({tuple(sorted(t)) for t in triangles.tolist()}), len(triangles))
        np.testing.assert_array_equal(points[edges], data['points'][data['boundary_edges']])
        np.testing.assert_array_equal(tags, data['boundary_tags'])
        self.assertEqual(set(mesh.edge_ids.values()), set(mesh.edges.ids()))
        self.assertLessEqual(mesh.pieces.keys(), set(mesh.edges.ids()))
        self.assertLessEqual(mesh.midpoints.keys(), set(mesh.edges.ids()))
        for slot in mesh.vertices.free:
            self.assertFalse(mesh.vertices.active[slot])
            self.assertFalse(mesh.vertex_triangles[slot])

        expected_area = 0.
        for face in mesh.triangles.ids():
            nodes = mesh.triangles.nodes[face]
            coords = mesh.vertices.xy[nodes]
            u, v = coords[1:]-coords[0]
            area = u[0]*v[1]-u[1]*v[0]
            self.assertGreater(area, 0.)
            self.assertAlmostEqual(mesh.triangles.area[face], area, places=14)
            self.assertAlmostEqual(mesh.triangles.quality[face], metric_quality(coords, field.at), places=12)
            for i in nodes:
                self.assertIn(face, mesh.vertex_triangles[i])
            for edge in mesh.triangles.edges[face]:
                self.assertIn(face, mesh.owners(edge))
                self.assertLessEqual(set(mesh.edges.endpoints[edge]), set(nodes))
            expected_area += area
        self.assertAlmostEqual(expected_area, 2., places=12)
        for (a, b), edge in mesh.edge_ids.items():
            x, y = mesh.vertices.xy[[a, b]]
            self.assertAlmostEqual(mesh.edges.length[edge], field.length(x, y), places=10)
            if np.isfinite(mesh.edges.center_metric[edge, 0]):
                np.testing.assert_allclose(mesh.edges.center_metric[edge],
                    field.at(.5*(x+y))[[0, 0, 1], [0, 1, 1]], atol=1e-10)

        # Independent separating-axis check for interior intersection of
        # triangle pairs. Shared vertices and collinear sides may touch.
        coords = points[triangles]
        xmin, xmax = coords.min(axis=1), coords.max(axis=1)
        for i, triangle in enumerate(coords):
            nearby = np.flatnonzero(
                (np.arange(len(coords)) > i) & (xmin <= xmax[i]).all(axis=1)
                & (xmax >= xmin[i]).all(axis=1)
            )
            for j in nearby:
                vectors = np.roll(coords[[i, j]], -1, axis=1)-coords[[i, j]]
                normals = (vectors[..., ::-1]*[-1., 1.]).reshape(-1, 2)
                a, b = triangle @ normals.T, coords[j] @ normals.T
                separation = np.maximum(a.min(axis=0)-b.max(axis=0), b.min(axis=0)-a.max(axis=0))
                self.assertTrue(np.any(separation >= -1e-13), (i, j))

    def test_every_edit_cache_consistency_and_slot_reuse(self):
        data = domain(7)
        field, mesh, remesher = state(data)
        old_edge_ids = mesh.edges.ids()
        old_generations = dict(zip(old_edge_ids.tolist(), mesh.edges.generation[old_edge_ids].tolist()))

        eligible = sorted(mesh.edge_ids.values(), key=mesh.length, reverse=True)
        vertex = next(result for edge in eligible if (result := remesher.split(edge)) is not None)
        self.assertGreaterEqual(vertex, len(data['points']))
        self.check_mesh(mesh, field, data)

        eligible = sorted(mesh.edge_ids.values(), key=mesh.length)
        self.assertTrue(any(remesher.collapse(edge, set()) for edge in eligible))
        released = mesh.vertices.free[-1]
        self.check_mesh(mesh, field, data)

        eligible = sorted(mesh.edge_ids.values(), key=mesh.length, reverse=True)
        reused = next(result for edge in eligible if (result := remesher.split(edge)) is not None)
        self.assertEqual(reused, released)
        self.assertTrue(any(mesh.edges.active[edge] and mesh.edges.generation[edge] != generation
                            for edge, generation in old_generations.items()))
        self.check_mesh(mesh, field, data)

        self.assertTrue(any(remesher.swap(edge) for edge in list(mesh.edge_ids.values())))
        self.check_mesh(mesh, field, data)
        self.assertTrue(any(remesher.relocate(i) for i in mesh.vertices.ids().tolist()))
        self.check_mesh(mesh, field, data)

        before = mesh.export()
        boundary_edge = mesh.edge_ids[tuple(sorted(data['boundary_edges'][0]))]
        self.assertIsNone(remesher.split(boundary_edge))
        self.assertFalse(remesher.swap(boundary_edge))
        self.assertFalse(remesher.collapse(boundary_edge, set()))
        self.assertFalse(remesher.relocate(int(data['boundary_nodes'][0])))
        for original, current in zip(before, mesh.export()):
            np.testing.assert_array_equal(original, current)

    def test_rejected_out_of_domain_candidate_preserves_committed_data(self):
        data = domain(6)
        field, mesh, remesher = state(data)
        interior = int(np.flatnonzero(~mesh.vertices.protected[:mesh.vertices.size])[0])
        before = mesh.export()
        # Force the relocation sample to fail for all trial positions while
        # keeping cached center properties valid and independently checkable.
        for neighbor in mesh.neighbors(interior):
            key = tuple(sorted((interior, neighbor)))
            remesher._center_metric(mesh.edge_ids[key], interior, neighbor)
        sample = field.sample

        def reject(*unused):
            raise ValueError('Point outside the source mesh.')

        field.sample = reject
        self.assertFalse(remesher.relocate(interior))
        field.sample = sample
        for original, current in zip(before, mesh.export()):
            np.testing.assert_array_equal(original, current)
        self.check_mesh(mesh, field, data)

    def test_non_manifold_vertex_and_duplicate_triangles_are_rejected(self):
        points = np.array([[0., 0.], [1., 0.], [0., 1.], [-1., 0.], [0., -1.]])
        triangles = np.array([[0, 1, 2], [0, 3, 4]])
        edges = np.array([[0, 1], [1, 2], [2, 0], [0, 3], [3, 4], [4, 0]])
        field = MetricField(points, triangles, np.broadcast_to(np.eye(2), (5, 2, 2)))
        with self.assertRaisesRegex(ValueError, 'vertex fan'):
            Mesh(points, triangles, edges, ['wall']*6, np.unique(edges), field)
        data = domain(4)
        data['triangles'] = np.array([[0, 1, 5], [0, 1, 5]])
        with self.assertRaises(ValueError):
            state(data)


class InterfaceTests(unittest.TestCase):
    def test_npz_cli_generic_boundary_su2_round_trip_and_case_config(self):
        data = domain(6)
        data['boundary_tags'][0] = 'airfoil'
        # Historical NPZ bundles may list only some marked boundary vertices.
        data['boundary_nodes'] = data['boundary_nodes'][::2]
        np.testing.assert_array_equal(
            identify_boundary_nodes(data['boundary_edges'], data['boundary_tags']),
            np.unique(data['boundary_edges'])
        )
        with tempfile.TemporaryDirectory() as temp:
            input_path, output_path = Path(temp) / 'input.npz', Path(temp) / 'mesh.su2'
            np.savez(input_path, **data)
            completed = subprocess.run([
                sys.executable, '-B', str(ROOT / '02_mesh_adaptation/mesh_adaptation.py'),
                str(input_path), '42', '1e-8', '2', '1e-4', '10', '100', '.707', '1.41',
                '2', str(output_path),
            ], capture_output=True, text=True, check=True)
            self.assertIn('Remeshing status:', completed.stdout)
            points, triangles, edges, tags = validate_mesh(output_path)
            self.assertGreater(len(triangles), 0)
            boundary = {(tuple(sorted(map(tuple, pair))), tag) for pair, tag in
                        zip(points[edges], tags)}
            expected = {(tuple(sorted(map(tuple, pair))), tag) for pair, tag in
                        zip(data['points'][data['boundary_edges']], data['boundary_tags'])}
            self.assertEqual(boundary, expected)
        case = ROOT / '04_euler_simulations/NACA0012_Harris_Ma0p76_AOA2p88deg_EULER/adaptation.cfg'
        self.assertEqual(read_adaptation_config(case)['SENSOR'], 'MACH')

    def test_public_metric_callables_remain_symmetric(self):
        data = square(6)
        m = np.broadcast_to(np.eye(2), (len(data['points']), 2, 2))
        _, length, midpoint = build_metric_field(data['points'], data['triangles'], m)
        a, b = (.05, .21), (.92, .77)
        self.assertAlmostEqual(length(a, b), np.linalg.norm(np.subtract(a, b)), places=13)
        self.assertEqual(length(a, b), length(b, a))
        np.testing.assert_array_equal(midpoint(a, b), midpoint(b, a))


if __name__ == '__main__':
    unittest.main()
