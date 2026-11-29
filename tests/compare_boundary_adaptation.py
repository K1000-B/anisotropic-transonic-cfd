"""Audit and summarize four matched remeshing benchmarks."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

from benchmark_remesher import ROOT
import numpy as np

sys.path.insert(0, str(ROOT / "02_mesh_adaptation"))
from boundary_reference import BoundaryReference
from extract_solution import read_su2_mesh
from remeshing_convergence import subdivision_feasible


def read_benchmarks(work, baseline):
    original, _, baseline_edges, baseline_tags = read_su2_mesh(baseline)
    reference = BoundaryReference(original, baseline_edges, baseline_tags)
    first = None
    for label, mode in (("V1", "fixed"), ("V2.1", "split"), ("V2.2", "refine"), ("V2.3", "practical")):
        path = work / mode
        result = json.loads((path / "result.json").read_text())
        with (path / "remeshing_history.csv").open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        points, triangles, edges, markers = read_su2_mesh(path / "mesh.su2")
        permanent, associations, _, _ = reference.match(points, edges, markers)
        with np.load(path / "distributions.npz") as distributions:
            tensors = distributions["tensors"]
            fingerprint = (result["input_sha256"], result["passes"],
                           hashlib.sha256(tensors.tobytes()).hexdigest())
            if first is None:
                first = fingerprint
            elif first != fingerprint:
                raise ValueError(f"Input, pass budget or source tensors differ for {label}.")
            length = distributions["metric_lengths"]
        last = rows[-1]
        low, high = float(last["collapse_threshold"]), float(last["split_threshold"])
        if mode == "fixed":
            # V1 retains one edge per segment. Use independently evaluated lengths
            # to apply the same exemption retrospectively.
            if len(edges) != len(reference.segments):
                raise ValueError("Unexpected subdivision in the frozen reference run.")
            keys = np.unique(np.sort(triangles[:, [[0, 1], [1, 2], [2, 0]]], axis=2).reshape(-1, 2), axis=0)
            index = {tuple(key): row for row, key in enumerate(keys)}
            exempt = np.zeros(len(length), dtype=bool)
            for key in associations:
                row = index[key]
                exempt[row] = (length[row] < low or length[row] > high) and \
                    subdivision_feasible(length[row], low, high) is False
            violation = np.maximum.reduce((np.log(low)-np.log(length), np.log(length)-np.log(high),
                                           np.zeros(len(length))))
            constrained = float(np.sqrt(np.mean(violation[~exempt]**2))) if not exempt.all() else None
            unavoidable = int(exempt.sum())
            unresolved = int(np.count_nonzero(violation[~exempt]))
        else:
            constrained = float(last["constrained_violation_rms"])
            unavoidable = int(last["geometrically_unavoidable_violations"])
            unresolved = int(last["unresolved_violations"])
        yield dict(version=label, passes=int(last["pass"]), status=result["status"],
                   nodes=len(points), target_nodes=result["target_nodes"],
                   relative_node_error=float(last["relative_node_budget_error"]),
                   permanent=len(permanent), adaptive=len(np.unique(edges))-len(permanent),
                   boundary_splits=result["diagnostics"].get("boundary_split_count", 0),
                   boundary_collapses=result["diagnostics"].get("boundary_collapse_count", 0),
                   interior_to_boundary=result["diagnostics"].get("interior_to_boundary_count", 0),
                   interior_conformity=float(last["interior_conformity"]),
                   boundary_conformity=float(last["boundary_conformity"]),
                   global_rms=float(last["global_violation_rms"]), constrained_rms=constrained,
                   maximum_unresolved=float(last["constrained_violation_max"])
                   if mode != "fixed" else float(violation[~exempt].max()),
                   quality_min=float(last["metric_quality_min"]), quality_p05=float(last["metric_quality_p05"]),
                   quality_median=float(last["metric_quality_median"]), unavoidable=unavoidable,
                   unresolved=unresolved, wall_seconds=result["seconds"],
                   peak_rss_mib=result["peak_rss_bytes"]/2**20, source_metric_sha256=fingerprint[2])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="Directory containing the fixed, split, refine and practical runs.")
    parser.add_argument("baseline", type=Path)
    args = parser.parse_args()
    records = list(read_benchmarks(args.work, args.baseline))
    writer = csv.DictWriter(sys.stdout, fieldnames=list(records[0]))
    writer.writeheader()
    writer.writerows(records)
