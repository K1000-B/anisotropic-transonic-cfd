"""Compare completed benchmark exports and exact metrics on identical segments."""

import argparse
import importlib.util
import json
from pathlib import Path
import sys

from benchmark_remesher import ROOT, np

sys.path.insert(0, str(ROOT / '02_mesh_adaptation'))
import mesh_adaptation as current
from extract_solution import read_su2_mesh


def quantiles(values):
    return np.quantile(values, (0., .05, .5, .95, 1.)).tolist()


def source_metric(module, points, triangles, scalar, controls):
    target, h_min, h_max, aspect = controls
    jacobian, areas = module.triangle_geometry(points, triangles)
    incident = module.incident_triangles(triangles, len(points))
    weights = np.asarray([areas[faces].sum() for faces in incident])
    hessian = module.recover_hessian(
        triangles, scalar, jacobian, incident if module is not current else None, areas, weights,
    )
    curvature, det = module.regularised_curvature(hessian, 1e-8)
    lumped = weights/3
    ideal, expected, _ = module.optimal_metric(lumped, curvature, det, target, 2)
    metric, _ = module.bounded_metric(ideal, lumped, expected, h_min, h_max, aspect)
    return metric, module.complexity(lumped, metric)


def boundary(points, edges, tags):
    return {(tuple(sorted(map(tuple, pair))), tag) for pair, tag in zip(points[edges], tags)}


def check_export(path, original_boundary, original_area):
    points, triangles, edges, tags = read_su2_mesh(path)
    x = points[triangles]
    u, v = x[:, 1]-x[:, 0], x[:, 2]-x[:, 0]
    area2 = u[:, 0]*v[:, 1]-u[:, 1]*v[:, 0]
    if np.any(area2 <= 0):
        raise AssertionError('Non-positive triangle area.')
    if len(np.unique(np.sort(triangles, axis=1), axis=0)) != len(triangles):
        raise AssertionError('Duplicate triangles.')
    area = float(area2.sum()/2)
    if not np.isclose(area, original_area, rtol=1e-12):
        raise AssertionError('Physical area changed.')
    if boundary(points, edges, tags) != original_boundary:
        raise AssertionError('Physical boundary changed.')
    # The existing reader checks edge ownership and references.
    return points, triangles, area


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path, help='Source recovered from the reference commit')
    parser.add_argument('reference_run', type=Path)
    parser.add_argument('current_run', type=Path)
    parser.add_argument('--euler', action='store_true')
    parser.add_argument('--samples', type=int, default=300)
    args = parser.parse_args()
    spec = importlib.util.spec_from_file_location('reference', args.reference)
    reference = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(reference)
    a = json.loads((args.reference_run / 'result.json').read_text())
    b = json.loads((args.current_run / 'result.json').read_text())
    if a['input_sha256'] != b['input_sha256'] or a['passes'] != b['passes']:
        raise ValueError('Benchmark inputs or pass limits differ.')
    with np.load(args.current_run / 'input.npz') as data:
        points, triangles, scalar = data['points'], data['triangles'], data['scalar']
        original_boundary = boundary(points, data['boundary_edges'], data['boundary_tags'])
    controls = (a['target_nodes'], 1e-5, 100., 1000.) if args.euler else (
        a['target_nodes'], 1e-4, 10., 100.)
    mr, cr = source_metric(reference, points, triangles.copy(), scalar, controls)
    mc, cc = source_metric(current, points, triangles.copy(), scalar, controls)
    tensor_error = np.linalg.norm((mc-mr).reshape(-1, 4), axis=1)
    tensor_scale = np.linalg.norm(mr.reshape(-1, 4), axis=1)
    _, areas = current.triangle_geometry(points, triangles)
    old_field = reference.build_metric_field(points, triangles, mr)
    new_field = current.build_metric_field(points, triangles, mc)
    outputs = {}
    rng = np.random.default_rng(625)
    for name, run in (('reference', args.reference_run), ('rewrite', args.current_run)):
        xy, faces, area = check_export(run / 'mesh.su2', original_boundary, float(areas.sum()))
        pairs = np.sort(faces[:, [[0, 1], [1, 2], [2, 0]]], axis=2).reshape(-1, 2)
        edges = np.unique(pairs, axis=0)
        samples = edges[rng.choice(len(edges), min(args.samples, len(edges)), replace=False)]
        errors = []
        for i, j in samples:
            before, after = (field[1](xy[i], xy[j]) for field in (old_field, new_field))
            errors.append(abs(after/before-1.))
        # Evaluate both exports through the same immutable field.
        lengths = [new_field[1](xy[i], xy[j]) for i, j in edges]
        nodal_metrics = {tuple(x): new_field[0](x) for x in xy}
        qualities = [current.metric_quality(x, lambda p: nodal_metrics[tuple(p)]) for x in xy[faces]]
        outputs[name] = dict(
            nodes=len(xy), triangles=len(faces), area=area, sampled_edges=len(samples),
            max_relative_metric_length_error=max(errors), length_quantiles=quantiles(lengths),
            quality_quantiles=quantiles(qualities),
        )
    print(json.dumps(dict(max_relative_source_tensor_error=float(np.max(tensor_error/tensor_scale)),
                          reference_complexity=float(cr), rewrite_complexity=float(cc),
                          **outputs), indent=2))


if __name__ == '__main__':
    main()
