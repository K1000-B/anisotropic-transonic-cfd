"""Measure one revision with fixed inputs and an explicitly selected stopping policy."""

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import resource
import struct
import sys
from time import perf_counter

from benchmark_remesher import ROOT, square

import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("module", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--input", type=Path)
    parser.add_argument("--square", type=int)
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--config", type=Path)
    parser.add_argument("--cycle", type=int, default=1)
    parser.add_argument("--passes", type=int, default=20)
    parser.add_argument("--policy", choices=("original", "practical", "interior"), default="original")
    parser.add_argument("--trace", action="store_true")
    args = parser.parse_args()
    if bool(args.input) == bool(args.square):
        parser.error("Select one retained input or square grid size.")
    args.output.mkdir(parents=True, exist_ok=False)
    # Parse controls before selecting the implementation and its companion modules.
    sys.path.insert(0, str(ROOT / "03_adaptive_workflow"))
    from adaptive_workflow import read_adaptation_config
    controls = read_adaptation_config(args.config) if args.config else None
    for name in ("mesh_adaptation", "remeshing_convergence", "boundary_reference", "remeshing_history"):
        sys.modules.pop(name, None)
    sys.path.insert(0, str(args.module.resolve().parent))
    spec = importlib.util.spec_from_file_location("measured_remesher", args.module)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    from boundary_reference import BoundaryReference
    from remeshing_convergence import ConvergenceSettings
    from remeshing_history import RemeshingHistory

    if args.input:
        if args.baseline is None or controls is None:
            parser.error("Retained workloads require --baseline and --config.")
        from extract_solution import read_su2_mesh
        points, _, edges, tags = read_su2_mesh(args.baseline)
        baseline = BoundaryReference(points, edges, tags)
        input_path = args.input
        c = args.cycle-1
        target, exponent, aspect = (controls[key][c] for key in ("BUDGET", "P_NORMS", "ARMAXS"))
        minimum, maximum = controls["HMINS"][c]*controls["CHORD"], controls["HMAX"]*controls["CHORD"]
        epsilon, low, high = (controls[key] for key in ("EPSILON", "COLLAPSE_THRESHOLD", "SPLIT_THRESHOLD"))
    else:
        data = square(args.square)
        data["boundary_tags"] = np.full(len(data["boundary_edges"]), "polygon")
        baseline = BoundaryReference(data["points"], data["boundary_edges"], data["boundary_tags"])
        input_path = args.output / "input.npz"
        np.savez(input_path, **data)
        target, exponent, aspect = int(1.15*args.square**2), 2, 100.
        minimum, maximum, epsilon, low, high = 1e-4, 10., 1e-8, .707, 1.41

    digest = hashlib.sha256()
    pass_digests = []
    if args.trace:
        record = RemeshingHistory.record
        def record_trace(self, *parameters, **keywords):
            pass_digests.append(digest.hexdigest())
            return record(self, *parameters, **keywords)
        RemeshingHistory.record = record_trace
        def traced(method, index):
            def call(self, slot, *parameters):
                endpoints = (slot, -1) if index == 3 else tuple(self.mesh.edges.endpoints[slot])
                result = method(self, slot, *parameters)
                outcome = (-1 if result is None else result) if index == 0 else int(result)
                digest.update(struct.pack("<Bqqq", index, *endpoints, outcome))
                return result
            return call
        for index, name in enumerate(("split", "collapse", "swap", "relocate")):
            setattr(module.Remesher, name, traced(getattr(module.Remesher, name), index))

    tensors = {}
    build = module.build_metric_field
    def capture(points, triangles, metric):
        tensors["sha256"] = hashlib.sha256(metric.tobytes()).hexdigest()
        return build(points, triangles, metric)
    module.build_metric_field = capture
    settings = ConvergenceSettings() if args.policy != "original" else None
    extra = {}
    if args.policy == "interior":
        extra["interior_convergence"] = True
    elif "interior_convergence" in module.mesh_adaptation.__kwdefaults__:
        extra["interior_convergence"] = False
    diagnostics = {}
    began = perf_counter()
    status = module.mesh_adaptation(
        input_path, target, epsilon, exponent, minimum, maximum, aspect, low, high, args.passes,
        args.output / "mesh.su2", diagnostics=diagnostics, history_path=args.output / "remeshing_history.csv",
        boundary_reference=baseline, convergence=settings, cycle=args.cycle, **extra,
    )
    elapsed = perf_counter()-began
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    result = dict(status=status, seconds=elapsed, peak_rss_bytes=rss, diagnostics=diagnostics,
                  source_metric_sha256=tensors["sha256"], max_passes=args.passes, policy=args.policy,
                  input_sha256=hashlib.sha256(input_path.read_bytes()).hexdigest(),
                  mesh_sha256=hashlib.sha256((args.output / "mesh.su2").read_bytes()).hexdigest(),
                  decisions_sha256=digest.hexdigest() if args.trace else None,
                  pass_decisions_sha256=pass_digests)
    (args.output / "result.json").write_text(json.dumps(result, indent=2)+"\n")


if __name__ == "__main__":
    main()
