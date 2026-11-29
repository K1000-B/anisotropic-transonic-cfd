"""Feasibility diagnostics and stopping controls for one fixed metric."""

from collections import deque
from dataclasses import dataclass
from math import ceil, fsum, isfinite, ulp

import numpy as np


def subdivision_feasible(length, low, high):
    """Conservatively decide whether an integer equal-length subdivision exists."""
    # Sum and integration roundoff near threshold multiples cannot prove infeasibility.
    margin = max(64 * ulp(length), 1e-10 * length)
    lower = (length - margin) / high
    upper = (length + margin) / low
    upper_lower = (length + margin) / high
    lower_upper = (length - margin) / low
    if not all(isfinite(value) for value in (lower, upper, upper_lower, lower_upper)):
        return None
    if max(1, ceil(lower)) > upper:
        return False
    if max(1, ceil(upper_lower)) <= lower_upper:
        return True
    return None


@dataclass(frozen=True)
class ConvergenceSettings:
    window: int = 5
    minimum_conformity: float = .98
    maximum_rms: float = .05
    maximum_violation: float = .35
    maximum_activity: float = .02
    maximum_displacement: float = .08
    minimum_relative_improvement: float = .01

    def __post_init__(self):
        if not isinstance(self.window, int) or self.window < 2:
            raise ValueError("The remeshing convergence window must be an integer of at least two.")
        for value in (self.minimum_conformity, self.minimum_relative_improvement):
            if not isfinite(value) or not 0 < value <= 1:
                raise ValueError("Conformity and improvement tolerances must be in (0, 1].")
        for value in (self.maximum_rms, self.maximum_violation, self.maximum_activity,
                      self.maximum_displacement):
            if not isfinite(value) or value <= 0:
                raise ValueError("Remeshing residual, activity and displacement limits must be positive.")
        if self.maximum_rms > self.maximum_violation:
            raise ValueError("The remeshing RMS limit cannot exceed the maximum violation limit.")


class ConvergenceTracker:
    def __init__(self, mesh, remesher, quality_threshold, settings=None, *, interior_convergence=True):
        self.mesh = mesh
        self.low, self.high = remesher.collapse_threshold, remesher.split_threshold
        self.boundary_collapse = remesher.boundary_collapse
        self.quality_threshold = quality_threshold
        self.settings = settings
        self.interior_convergence = interior_convergence
        self.window = deque(maxlen=settings.window if settings is not None else 1)
        self.interior_window = deque(maxlen=self.window.maxlen)
        self.rejected = {}
        self.last = {}
        self.segment_lengths = []
        if mesh.boundary_reference is not None:
            pieces = [[] for _ in mesh.boundary_reference.segments]
            for key, segment in mesh.boundary_segments.items():
                pieces[segment].append(float(mesh.edges.length[mesh.edge_ids[key]]))
            self.segment_lengths = [fsum(lengths) for lengths in pieces]
        possibilities = [subdivision_feasible(length, self.low, self.high) for length in self.segment_lengths]
        self.feasible = np.array([value is True for value in possibilities], dtype=bool)
        self.infeasible = np.array([value is False for value in possibilities], dtype=bool)

    def reject(self, edge):
        e = self.mesh.edges
        self.rejected[edge] = int(e.generation[edge]), float(e.length[edge])

    def observe(self, pass_number, qmin, accepted, displacements):
        mesh = self.mesh
        e, v = mesh.edges, mesh.vertices
        ids = e.ids()
        lengths = e.length[ids]
        violated = (lengths < self.low) | (lengths > self.high)
        log_lengths = np.log(lengths)
        violation = np.maximum.reduce((np.log(self.low) - log_lengths,
                                       log_lengths - np.log(self.high), np.zeros(len(ids))))
        boundary_slots = np.zeros(e.size, dtype=bool)
        unavoidable = np.zeros(e.size, dtype=bool)
        correctable = np.zeros(e.size, dtype=bool)
        if mesh.boundary_segments:
            slots = [mesh.edge_ids[key] for key in mesh.boundary_segments]
            segments = np.fromiter(mesh.boundary_segments.values(), dtype=np.int64)
            subdivisions = np.bincount(segments, minlength=len(self.feasible))
            boundary_slots[slots] = True
            # On an infeasible subdivided segment no individual defect is certified.
            unavoidable[slots] = self.infeasible[segments] & (subdivisions[segments] == 1)
            correctable[slots] = self.feasible[segments]

        exempt = violated & unavoidable[ids]
        protected = v.protected[e.endpoints[ids]]
        policy_block = protected.all(axis=1) & ~boundary_slots[ids] if self.boundary_collapse \
            else protected.any(axis=1)
        blocked = (lengths < self.low) & policy_block
        if self.rejected:
            last_rejected = np.zeros(e.size, dtype=bool)
            for edge, state in self.rejected.items():
                if e.active[edge] and state == (e.generation[edge], e.length[edge]):
                    last_rejected[edge] = True
            blocked |= last_rejected[ids]
        blocked &= violated & ~exempt
        feasible_defects = violated & correctable[ids] & ~blocked
        unresolved = violated & ~exempt
        self.exempt, self.blocked = exempt, blocked
        selected = ~exempt
        n = int(np.count_nonzero(selected))
        distances = np.asarray(displacements)
        self.last = dict(
            baseline_geometry_verified=True, permanent_boundary_vertices=len(mesh.permanent_boundary),
            adaptive_boundary_vertices=len(np.unique(mesh.boundary_edges))-len(mesh.permanent_boundary),
            infeasible_baseline_segments=int(np.count_nonzero(self.infeasible)),
            indeterminate_baseline_segments=int(np.count_nonzero(~(self.feasible | self.infeasible))),
            conforming_edges=int(np.count_nonzero(~violated)),
            geometrically_unavoidable_violations=int(np.count_nonzero(exempt)),
            correctable_boundary_violations=int(np.count_nonzero(feasible_defects)),
            algorithmically_blocked_violations=int(np.count_nonzero(blocked)),
            unclassified_violations=int(np.count_nonzero(unresolved & ~blocked & ~feasible_defects)),
            unresolved_violations=int(np.count_nonzero(unresolved)),
            unavoidable_violation_rms=float(np.sqrt(np.mean(violation[exempt]**2))) if exempt.any() else None,
            unavoidable_violation_max=float(violation[exempt].max()) if exempt.any() else None,
            constrained_edge_count=n,
            constrained_conformity=1. - np.count_nonzero(unresolved) / n if n else None,
            constrained_violation_rms=float(np.sqrt(np.mean(violation[selected]**2))) if n else None,
            constrained_violation_max=float(violation[selected].max()) if n else None,
        )
        from remeshing_populations import statistics

        self.last.update(statistics(mesh, self.low, self.high, self.quality_threshold, exempt, blocked))
        if self.settings is not None and pass_number:
            self.window.append((
                self.last["constrained_conformity"], self.last["constrained_violation_rms"],
                self.last["constrained_violation_max"], qmin, sum(accepted[:3]) / len(v),
                float(np.sqrt(np.mean(distances**2))) if distances.size else 0.,
            ))
            self.interior_window.append((
                self.last["pure_interior_edge_count"], self.last["pure_interior_quality_count"],
                self.last["pure_interior_conformity"], self.last["pure_interior_violation_rms"],
                self.last["pure_interior_violation_max"], self.last["pure_interior_quality_min"],
                self.last["unresolved_marked_boundary_violations"],
            ))

    def termination(self):
        settings = self.settings
        if settings is None or len(self.window) < settings.window:
            return None
        if any(sample[0] is None for sample in self.window):
            return None
        if any(activity > settings.maximum_activity or movement > settings.maximum_displacement
               for _, _, _, _, activity, movement in self.window):
            return None
        if all(conformity >= settings.minimum_conformity and rms <= settings.maximum_rms
               and maximum <= settings.maximum_violation and quality >= self.quality_threshold
               for conformity, rms, maximum, quality, _, _ in self.window):
            return "constrained_convergence"
        if self.interior_convergence and len(self.interior_window) == settings.window:
            if all(edges > 0 and triangles > 0 and boundary_defects == 0
                   and conformity >= settings.minimum_conformity and rms <= settings.maximum_rms
                   and maximum <= settings.maximum_violation and quality >= self.quality_threshold
                   for edges, triangles, conformity, rms, maximum, quality, boundary_defects
                   in self.interior_window):
                return "interior_convergence"

        defect = [(1. - conformity, rms, maximum, max(self.quality_threshold - quality, 0.))
                  for conformity, rms, maximum, quality, _, _ in self.window]
        for series in zip(*defect):
            initial = series[0]
            if initial > 0 and (initial - min(series)) / initial >= settings.minimum_relative_improvement:
                return None
        return "stagnation"
