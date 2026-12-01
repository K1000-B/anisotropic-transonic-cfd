"""Pass-level observations of committed remeshing state."""

from collections import Counter
import csv
from hashlib import sha256
import json
import os
from pathlib import Path

import numpy as np


OPERATIONS = ("split", "collapse", "swap", "relocation")
BOUNDARY_OPERATIONS = ("boundary_split", "boundary_collapse", "interior_to_boundary", "boundary_relocation")
REASONS = ("boundary", "topology", "geometry", "quality", "length", "support", "other")


def edge_statistics(lengths, low, high):
    """Use the same inclusive length interval as strict convergence."""
    n = len(lengths)
    short = int(np.count_nonzero(lengths < low))
    long = int(np.count_nonzero(lengths > high))
    conforming = n - short - long
    log_lengths = np.log(lengths)
    violation = np.maximum.reduce((np.log(low) - log_lengths, log_lengths - np.log(high),
                                   np.zeros(n)))
    return dict(edge_count=n, short_count=short, conforming_count=conforming, long_count=long,
                conformity=conforming / n if n else None,
                short_fraction=short / n if n else None, long_fraction=long / n if n else None,
                edge_rms=float(np.sqrt(np.mean((lengths - 1)**2))) if n else None,
                violation_rms=float(np.sqrt(np.mean(violation**2))) if n else None,
                violation_max=float(violation.max()) if n else None)


def distribution(values, percentiles):
    names = ("min", "max", "mean", "median", "std", *(f"p{p:02}" for p in percentiles))
    if not len(values):
        return dict.fromkeys(names)
    quantiles = np.percentile(values, (*percentiles, 50))
    return dict(zip(names, (float(values.min()), float(values.max()), float(values.mean()),
                            float(quantiles[-1]), float(values.std()), *map(float, quantiles[:-1]))))


def quality_statistics(values, threshold):
    return dict(count=len(values), **distribution(values, (1, 5, 25)),
                below_threshold_fraction=float(np.mean(values < threshold)) if len(values) else None)


def prefixed(prefix, fields):
    return {prefix + "_" + name: value for name, value in fields.items()}


def append_rows(path, rows):
    if not rows:
        return
    with path.open("a", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        if stream.tell() == 0:
            writer.writeheader()
        writer.writerows(rows)
        stream.flush()


class RemeshingHistory:
    """Write committed arrays and event counts without updating numerical caches."""

    def __init__(self, path, snapshot, *, stage, cycle, subiteration, target_nodes,
                 target_complexity, optimal_complexity, bounded_complexity, quality_threshold,
                 max_passes=None):
        self.path = Path(path)
        self.snapshot = Path(snapshot) if snapshot is not None else None
        self.context = dict(stage=stage, cycle=cycle, subiteration=subiteration,
                            target_nodes=target_nodes, max_passes=max_passes, target_complexity=target_complexity,
                            optimal_metric_complexity=optimal_complexity,
                            bounded_metric_complexity=bounded_complexity,
                            complexity_relative_error=abs(bounded_complexity - target_complexity)
                            / target_complexity, quality_threshold=quality_threshold)
        self.quality_threshold = quality_threshold
        self.active = True
        self.previous_nodes = None
        self.computational_seconds = 0.
        self.begin_pass()

    def begin_pass(self):
        self.attempts = Counter()
        self.rejections = Counter()
        self.population_attempts = Counter()
        self.population_rejections = Counter()
        self.blocked = Counter()
        self.eligible = Counter()
        self.displacements = []
        self.boundary_relocation_changes = []
        self.boundary_relocation_seconds = 0.

    def attempt(self, operation, accepted, reason, population=None):
        self.attempts[operation] += 1
        if not accepted:
            self.rejections[operation, reason] += 1
        if population is not None:
            self.population_attempts[population, operation] += 1
            if not accepted:
                self.population_rejections[population, operation, reason] += 1

    def record(self, mesh, remesher, pass_number, elapsed, status, accepted=(0, 0, 0, 0)):
        if not self.active:
            return
        try:
            self._record(mesh, remesher, pass_number, elapsed, status, accepted)
        except (OSError, ArithmeticError, ValueError) as error:
            self.active = False
            print(f"Warning: remeshing history is unavailable: {error}", flush=True)

    def _record(self, mesh, remesher, pass_number, elapsed, status, accepted):
        e, t, v = mesh.edges, mesh.triangles, mesh.vertices
        edge_ids, face_ids = e.ids(), t.ids()
        lengths = e.length[edge_ids]
        frozen = e.frozen[edge_ids]
        protected = v.protected[e.endpoints[edge_ids]].sum(axis=1)
        low, high = remesher.collapse_threshold, remesher.split_threshold
        n = len(v)
        self.computational_seconds += elapsed
        metadata = {**self.context, "pass": pass_number}
        if mesh.boundary_reference is not None:
            self.start(mesh)
        row = dict(metadata, status=status, actual_nodes=n, triangle_count=len(t),
                   termination_reason=status if status not in ("initial", "running") else None,
                   protected_node_count=int(np.count_nonzero(v.protected[v.ids()])),
                   boundary_node_count=len(self.boundary_nodes),
                   collapse_threshold=low, split_threshold=high, pass_seconds=elapsed,
                   remeshing_seconds=self.computational_seconds,
                   relative_node_budget_error=(n - self.context["target_nodes"])
                   / self.context["target_nodes"],
                   topology_activity=sum(accepted[:3]) / n,
                   relative_node_change=(n - self.previous_nodes) / self.previous_nodes
                   if self.previous_nodes is not None else None)
        self.previous_nodes = n
        for operation, count in zip(OPERATIONS, accepted):
            attempts = self.attempts[operation]
            row.update(prefixed(operation, dict(accepted=count, attempted=attempts,
                                                rejected=attempts - count,
                                                acceptance_rate=count / attempts if attempts else None,
                                                boundary_excluded=self.blocked[operation],
                                                phase_start_eligible=self.eligible[operation],
                                                **{f"rejected_{r}": self.rejections[operation, r]
                                                   for r in REASONS})))
        if mesh.boundary_reference is not None:
            for operation in BOUNDARY_OPERATIONS:
                attempts = self.attempts[operation]
                reasons = {f"rejected_{reason}": self.rejections[operation, reason] for reason in REASONS}
                rejected = sum(reasons.values())
                row.update(prefixed(operation, dict(attempted=attempts, rejected=rejected,
                                                    accepted=attempts-rejected,
                                                    acceptance_rate=(attempts-rejected)/attempts
                                                    if attempts else None, **reasons)))
            changes = self.boundary_relocation_changes
            row.update(
                boundary_relocation_seconds=self.boundary_relocation_seconds,
                boundary_relocation_displacement_rms=float(np.sqrt(np.mean([d*d for d, _, _ in changes])))
                if changes else None,
                boundary_relocation_conforming_edge_gain=sum(gain for _, gain, _ in changes),
                boundary_relocation_mean_cavity_quality_gain=float(np.mean([q for _, _, q in changes]))
                if changes else None,
            )
        groups = {"global": np.ones(len(lengths), dtype=bool), "interior": ~frozen,
                  "boundary": frozen, "interior_two_protected": ~frozen & (protected == 2),
                  "interior_one_protected": ~frozen & (protected == 1),
                  "interior_two_free": ~frozen & (protected == 0)}
        for name, mask in groups.items():
            row.update(prefixed(name, edge_statistics(lengths[mask], low, high)))
        row.update(prefixed("edge_length", distribution(lengths, (1, 5, 25, 75, 95, 99))))
        boundary_lengths = e.length[self.boundary_ids]
        row["frozen_boundary_violations"] = 0
        row["frozen_length_sha256"] = None
        if mesh.boundary_reference is None:
            row["frozen_boundary_violations"] = row["boundary_short_count"] + row["boundary_long_count"]
            row["frozen_length_sha256"] = sha256(boundary_lengths.astype("<f8", copy=False).tobytes()).hexdigest()
        if pass_number == 0 and row["frozen_boundary_violations"]:
            print("Strict convergence is impossible for the current fixed metric because "
                  f"{row['frozen_boundary_violations']} frozen boundary edges violate "
                  "the metric length thresholds.", flush=True)
        if remesher.tracker is not None:
            row.update(remesher.tracker.last)
        else:
            from remeshing_populations import statistics

            row.update(statistics(mesh, low, high, self.quality_threshold))
        for population in ("pure_interior", "boundary_influenced"):
            for operation in OPERATIONS:
                attempts = self.population_attempts[population, operation]
                rejected = {reason: self.population_rejections[population, operation, reason]
                            for reason in REASONS}
                row.update(prefixed(population+"_"+operation, dict(
                    attempted=attempts, rejected=sum(rejected.values()),
                    accepted=attempts-sum(rejected.values()),
                    **{"rejected_"+reason: count for reason, count in rejected.items()})))

        nodes = t.nodes[face_ids]
        a, b, c = v.xy[nodes].transpose(1, 0, 2)
        u, w, z = b - a, c - b, a - c
        physical = 2 * np.sqrt(3) * t.area[face_ids] / np.sum(u*u + w*w + z*z, axis=1)
        metric = t.quality[face_ids]
        touched = v.protected[nodes].any(axis=1)
        boundary_face = e.frozen[t.edges[face_ids]].any(axis=1)
        row.update(prefixed("physical_quality", quality_statistics(physical, self.quality_threshold)))
        for name, values in (("metric_quality", metric), ("boundary_quality", metric[boundary_face]),
                             ("protected_quality", metric[touched]),
                             ("interior_quality", metric[~touched])):
            row.update(prefixed(name, quality_statistics(values, self.quality_threshold)))

        moved = np.asarray(self.displacements)
        row.update(displacement_rms=float(np.sqrt(np.mean(moved**2))) if moved.size else None,
                   displacement_mean=float(moved.mean()) if moved.size else None,
                   displacement_max=float(moved.max()) if moved.size else None,
                   displacement_p95=float(np.percentile(moved, 95)) if moved.size else None,
                   relocated_prepass_vertices=len(moved),
                   relocated_fraction=len(moved) / (n - accepted[0]) if n > accepted[0] else None)

        marker_rows = []
        for marker, indices in self.markers.items():
            values = boundary_lengths[indices]
            marker_rows.append({**metadata, "marker": marker, **edge_statistics(values, low, high),
                                **distribution(values, (1, 5, 25, 75, 95, 99))})
        if self.snapshot is not None:
            lower = min(float(lengths.min()), low) / 1.001
            upper = min(max(float(lengths.max()), high) * 1.001, np.finfo(float).max)
            length_bins = np.geomspace(lower, upper, 49)
            quality_bins = np.linspace(0., max(1.000000000001, metric.max(), physical.max()), 41)
            snapshot = dict(metadata, distributions={})
            for name, values, bins in (("edge_length", lengths, length_bins),
                                       ("metric_quality", metric, quality_bins),
                                       ("physical_quality", physical, quality_bins)):
                snapshot["distributions"][name] = np.histogram(values, bins)[0].tolist()
            snapshot["boundary"] = {marker: np.histogram(boundary_lengths[indices], length_bins)[0].tolist()
                                    for marker, indices in self.markers.items()}
            snapshot.update(length_bins=length_bins.tolist(), quality_bins=quality_bins.tolist(),
                            thresholds=[low, high, self.quality_threshold])
            temporary = self.snapshot.with_suffix(".tmp")
            temporary.write_text(json.dumps(snapshot) + "\n", encoding="utf-8")
            os.replace(temporary, self.snapshot)
        append_rows(self.path.with_name("boundary_marker_history.csv"), marker_rows)
        append_rows(self.path, [row])

    def start(self, mesh):
        self.boundary_nodes = np.unique(mesh.boundary_edges)
        self.boundary_ids = [mesh.edge_ids[tuple(sorted(pair))] for pair in mesh.boundary_edges.tolist()]
        self.markers = {str(tag): np.flatnonzero(mesh.boundary_tags == tag)
                        for tag in np.unique(mesh.boundary_tags)}
