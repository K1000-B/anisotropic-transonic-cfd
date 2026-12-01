"""Summarize recorded populations and verify paired fixed-pass numerical identities."""

import argparse
import csv
import json
from pathlib import Path

from benchmark_remesher import ROOT


def read(path):
    with (path / "remeshing_history.csv").open(newline="") as stream:
        return list(csv.DictReader(stream))


def verify(reference, observed):
    left = json.loads((reference / "result.json").read_text())
    right = json.loads((observed / "result.json").read_text())
    for key in ("input_sha256", "source_metric_sha256", "decisions_sha256", "mesh_sha256", "status"):
        if left[key] is None or left[key] != right[key]:
            raise ValueError(f"The paired {key} differs or was not recorded.")
    old_rows, rows = read(reference), read(observed)
    if len(old_rows) != len(rows):
        raise ValueError("The fixed-pass histories have different lengths.")
    timing_fields = {"pass_seconds", "remeshing_seconds", "boundary_relocation_seconds"}
    for old, row in zip(old_rows, rows):
        for key, value in old.items():
            if key not in timing_fields and row[key] != value:
                raise ValueError(f"Existing diagnostic {key} differs at pass {row['pass']}.")
        for suffix in ("edge_count", "quality_count", "unresolved_violations",
                       "unavoidable_violations", "blocked_violations", "other_unresolved_violations",
                       "quality_below_count"):
            if int(row["all_"+suffix]) != sum(int(row[population+"_"+suffix])
                                             for population in ("pure_interior", "boundary_influenced")):
                raise ValueError(f"Population counts do not partition {suffix}.")
        for operation in ("split", "collapse", "swap", "relocation"):
            for suffix in ("attempted", "accepted", "rejected",
                           *("rejected_"+reason for reason in
                             ("boundary", "topology", "geometry", "quality", "length", "support", "other"))):
                if int(row[operation+"_"+suffix]) != sum(int(row[p+"_"+operation+"_"+suffix])
                                                        for p in ("pure_interior", "boundary_influenced")):
                    raise ValueError(f"Operation populations do not partition {operation} {suffix}.")


def summary(path):
    result = json.loads((path / "result.json").read_text())
    row = read(path)[-1]
    return dict(run=path.name, status=result["status"], passes=row["pass"],
                nodes=row["actual_nodes"], budget_error=row["relative_node_budget_error"],
                seconds=result["seconds"], peak_rss_mib=result["peak_rss_bytes"]/2**20,
                **{key: row.get(key) for key in (
                    "all_conformity", "pure_interior_conformity", "boundary_influenced_conformity",
                    "all_violation_rms", "pure_interior_violation_rms", "all_violation_max",
                    "pure_interior_violation_max", "all_quality_min", "pure_interior_quality_min",
                    "pure_interior_quality_p05", "boundary_influenced_quality_min",
                    "boundary_influenced_quality_p05", "boundary_influenced_quality_median",
                    "pure_interior_quality_fraction", "pure_interior_edge_fraction",
                    "pure_interior_unresolved_violations", "boundary_influenced_unresolved_violations",
                    "pure_interior_blocked_violations", "boundary_influenced_blocked_violations",
                    "all_quality_below_count", "pure_interior_quality_below_count",
                    "boundary_influenced_quality_below_count", "unresolved_marked_boundary_violations")})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path, nargs="+")
    parser.add_argument("--reference", type=Path, help="Verify the first run against this fixed-pass revision.")
    args = parser.parse_args()
    if args.reference:
        verify(args.reference, args.runs[0])
    records = [summary(path) for path in args.runs]
    import sys
    writer = csv.DictWriter(sys.stdout, fieldnames=list(records[0]))
    writer.writeheader()
    writer.writerows(records)
