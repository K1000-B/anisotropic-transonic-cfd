"""Benchmark one implementation and one workload per process for independent RSS."""

import argparse
import cProfile
import hashlib
import importlib.util
import json
from pathlib import Path
import platform
import pstats
import resource
import struct
import subprocess
import sys
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]
ENVIRONMENT = ROOT / '.PROJECT_CFDvenv'
if Path(sys.prefix) != ENVIRONMENT or Path(sys.executable).parent != ENVIRONMENT / 'bin':
    raise RuntimeError('Use the project Python environment.')

import numpy as np


def square(n):
    """Structured square with perturbed interior and a smooth nonuniform field."""
    indices = np.arange(n*n).reshape(n, n)
    x, y = np.meshgrid(np.linspace(0, 1, n), np.linspace(0, 1, n))
    u = x + 0.15/(n-1)*np.sin(13*x)*np.sin(7*y)*np.sin(np.pi*x)*np.sin(np.pi*y)
    v = y + 0.15/(n-1)*np.sin(11*x)*np.sin(9*y)*np.sin(np.pi*x)*np.sin(np.pi*y)
    points = np.column_stack((u.ravel(), v.ravel()))
    a, b = indices[:-1, :-1].ravel(), indices[:-1, 1:].ravel()
    c, d = indices[1:, 1:].ravel(), indices[1:, :-1].ravel()
    triangles = np.stack((np.column_stack((a, b, c)), np.column_stack((a, c, d))),
                         axis=1).reshape(-1, 3)
    perimeter = np.concatenate((indices[0, :-1], indices[:-1, -1],
                                indices[-1, :0:-1], indices[:0:-1, 0]))
    edges = np.column_stack((perimeter, np.roll(perimeter, -1)))
    scalar = np.sin(4*points[:, 0]) + 0.4*np.cos(3*points[:, 1]) + points[:, 0]*points[:, 1]
    return dict(points=points, triangles=triangles, scalar=scalar, boundary_edges=edges,
                boundary_tags=np.full(len(edges), 'farfield'), boundary_nodes=np.unique(edges),
                field_name='analytical')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('module', type=Path)
    parser.add_argument('workdir', type=Path)
    workload = parser.add_mutually_exclusive_group(required=True)
    workload.add_argument('--square', type=int)
    workload.add_argument('--input', type=Path, help='Retained Euler first-cycle input')
    parser.add_argument('--passes', type=int, default=2)
    parser.add_argument('--profile', action='store_true')
    parser.add_argument('--history', action='store_true', help='Record pass diagnostics.')
    parser.add_argument('--live-monitor', action='store_true', help='Open the live monitor during measurement.')
    parser.add_argument('--monitor-script', type=Path,
                        default=ROOT / '03_adaptive_workflow/workflow_monitor.py',
                        help='Monitor implementation to use with --live-monitor.')
    parser.add_argument('--trace', action='store_true', help='Hash ordered remesher decisions.')
    parser.add_argument('--case-controls', type=Path,
                        help='Use first-cycle controls from an existing adaptation configuration.')
    parser.add_argument('--boundary-mode', choices=('fixed', 'split', 'refine', 'practical'), default='fixed')
    parser.add_argument('--baseline-mesh', type=Path, help='Permanent baseline for boundary adaptation.')
    parser.add_argument('--distributions', action='store_true',
                        help='Save source tensors and independently evaluate final distributions')
    args = parser.parse_args()
    if args.live_monitor and not args.history:
        parser.error('--live-monitor requires --history.')
    if args.boundary_mode != 'fixed' and args.baseline_mesh is None:
        parser.error('Adaptive boundary modes require --baseline-mesh.')
    args.workdir.mkdir(parents=True, exist_ok=False)
    spec = importlib.util.spec_from_file_location('benchmark_implementation', args.module)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    sys.path.insert(0, str(args.module.absolute().parent))
    spec.loader.exec_module(module)

    input_path = args.workdir / 'input.npz'
    if args.square:
        arrays = square(args.square)
        np.savez(input_path, **arrays)
        target, h_min, h_max, aspect = int(1.15*args.square**2), 1e-4, 10., 100.
    else:
        with np.load(args.input) as archive:
            arrays = dict(archive)
        # The reference permits editing a marker named outlet. Protect the
        # same geometry by merging outlet into the existing farfield marker.
        if not args.case_controls:
            arrays['boundary_tags'] = np.where(arrays['boundary_tags'] == 'outlet',
                                               'farfield', arrays['boundary_tags'])
            arrays['boundary_nodes'] = np.unique(arrays['boundary_edges'])
        np.savez(input_path, **arrays)
        target, h_min, h_max, aspect = 10000, 1e-5, 100., 1000.

    input_count = len(arrays['points'])
    input_hash = hashlib.sha256(input_path.read_bytes()).hexdigest()
    del arrays
    epsilon, p, low, high, passes = 1e-8, 2, .707, 1.41, args.passes
    if args.case_controls:
        sys.path.insert(0, str(ROOT / '03_adaptive_workflow'))
        from adaptive_workflow import read_adaptation_config

        controls = read_adaptation_config(args.case_controls)
        target, p, aspect = (controls[key][0] for key in ('BUDGET', 'P_NORMS', 'ARMAXS'))
        h_min = controls['HMINS'][0] * controls['CHORD']
        h_max = controls['HMAX'] * controls['CHORD']
        epsilon, low, high, passes = (controls[key] for key in
            ('EPSILON', 'COLLAPSE_THRESHOLD', 'SPLIT_THRESHOLD', 'REMESH_MAX_ITER'))
    observations = {}
    decision_digest = hashlib.sha256()
    if args.trace:
        def trace_operation(method, operation):
            def traced(self, slot, *parameters):
                endpoints = (slot, -1) if operation == 3 else tuple(self.mesh.edges.endpoints[slot])
                result = method(self, slot, *parameters)
                outcome = (-1 if result is None else result) if operation == 0 else int(result)
                decision_digest.update(struct.pack('<Bqqq', operation, *endpoints, outcome))
                return result
            return traced

        for operation, name in enumerate(('split', 'collapse', 'swap', 'relocate')):
            setattr(module.Remesher, name, trace_operation(getattr(module.Remesher, name), operation))
    if args.distributions:
        build = module.build_metric_field
        adapt = module.adapt_mesh

        def watch_field(points, triangles, metric):
            observations['tensors'] = metric
            return build(points, triangles, metric)

        def watch_mesh(*positional, **keywords):
            result = adapt(*positional, **keywords)
            observations['mesh'] = result
            observations['functions'] = positional[5:7]
            return result

        module.build_metric_field = watch_field
        module.adapt_mesh = watch_mesh

    if args.profile and hasattr(module, 'MeshAdaptation'):
        run = module.MeshAdaptation.run

        def watch_run(self, *positional, **keywords):
            result = run(self, *positional, **keywords)
            field = self.remesher.field
            observations['counters'] = dict(metric_evaluations=field.evaluations,
                segment_queries=field.segment_queries, point_fallbacks=field.point_fallbacks,
                segment_fallbacks=field.segment_fallbacks, edge_cache_reads=self.mesh.cache_reads,
                initial_analytical_edges=len(field.edges))
            return result

        module.MeshAdaptation.run = watch_run
    diagnostics = {}
    profiler = cProfile.Profile()
    history = {'history_path': args.workdir / 'remeshing_history.csv'} if args.history else {}
    boundary = {}
    if args.boundary_mode != 'fixed':
        from boundary_reference import BoundaryReference
        from extract_solution import read_su2_mesh
        from remeshing_convergence import ConvergenceSettings

        points, _, edges, tags = read_su2_mesh(args.baseline_mesh)
        boundary = dict(boundary_reference=BoundaryReference(points, edges, tags),
                        boundary_collapse=args.boundary_mode != 'split',
                        convergence=ConvergenceSettings() if args.boundary_mode == 'practical' else None)
    monitor = None
    monitor_log = None
    if args.live_monitor:
        monitor_log = (args.workdir / 'monitor.log').open('w', encoding='utf-8')
        monitor = subprocess.Popen([sys.executable, '-B', str(args.monitor_script),
                                    str(args.workdir)], stdout=monitor_log, stderr=subprocess.STDOUT,
                                   start_new_session=True)
    # Reading project controls may prepend the current sources to sys.path.
    # Keep the selected revision's companion modules first during measurement.
    sys.path.insert(0, str(args.module.absolute().parent))
    start = perf_counter()
    if args.profile:
        profiler.enable()
    try:
        status = module.mesh_adaptation(
            input_path, target, epsilon, p, h_min, h_max, aspect, low, high, passes,
            args.workdir / 'mesh.su2', diagnostics=diagnostics, **history, **boundary,
        )
    finally:
        elapsed = perf_counter() - start
        monitor_status = monitor.poll() if monitor else None
        if monitor is not None:
            if monitor_status is None:
                monitor.terminate()
            monitor.wait()
            monitor_log.close()
    if args.profile:
        profiler.disable()
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    child_rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss if monitor else 0
    if sys.platform != 'darwin':
        rss *= 1024
        child_rss *= 1024
    diagnostic_bytes = sum((args.workdir / path).stat().st_size for path in
                           ('remeshing_history.csv', 'boundary_marker_history.csv',
                            'remeshing_distributions.json') if (args.workdir / path).exists())
    result = dict(seconds=elapsed, peak_rss_bytes=rss, initial_nodes=input_count,
                  input_sha256=input_hash, passes=passes, target_nodes=target,
                  status=status, boundary_mode=args.boundary_mode, diagnostics=diagnostics, python=platform.python_version(),
                  numpy=np.__version__, machine=platform.machine(), profiled=args.profile,
                  diagnostic_bytes=diagnostic_bytes, monitor_peak_rss_bytes=child_rss,
                  monitor_exited_before_remesher=monitor_status is not None,
                  implementation_sha256=hashlib.sha256(args.module.read_bytes()).hexdigest())
    if args.trace:
        result['operation_decisions_sha256'] = decision_digest.hexdigest()
    if args.profile:
        profiler.dump_stats(args.workdir / 'profile.prof')
        functions = ('triangle_geometry', 'incident_triangles', 'recover_hessian',
                     'regularised_curvature', 'optimal_metric', 'bounded_metric',
                     'build_metric_field', '_edge_topology', 'adapt_mesh',
                     'metric_at', 'metric_cached', 'candidates', 'sample', 'segment',
                     'metric_length', 'edge_pieces', '_walk', '_clip', 'split',
                     'collapse', 'swap', 'relocate', 'patch_valid', '_candidate_geometry',
                     '_candidate_topology', '_candidate_integrals', 'statistics')
        result['profile'] = {
            name: dict(calls=calls, self_seconds=own, inclusive_seconds=total)
            for (file, _, name), (_, calls, own, total, _) in pstats.Stats(profiler).stats.items()
            if Path(file) == args.module.resolve() and name in functions
        }
        result.update(observations.get('counters', {}))
    (args.workdir / 'result.json').write_text(json.dumps(result, indent=2) + '\n')
    if args.distributions:
        points, triangles, _, _, _ = observations['mesh']
        metric_at, length = observations['functions']
        pairs = np.sort(triangles[:, [[0, 1], [1, 2], [2, 0]]], axis=2).reshape(-1, 2)
        edges = np.unique(pairs, axis=0)
        lengths = [length(points[a], points[b]) for a, b in edges]
        metrics = {tuple(x): metric_at(x) for x in points}
        qualities = [module.metric_quality(x, lambda p: metrics[tuple(p)]) for x in points[triangles]]
        np.savez(args.workdir / 'distributions.npz', tensors=observations['tensors'],
                 metric_lengths=lengths, metric_qualities=qualities)


if __name__ == '__main__':
    main()
