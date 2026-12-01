"""Connectivity-only populations and reductions of committed metric caches."""

from dataclasses import dataclass

import numpy as np

EDGE_FIELDS = (
    "edge_count", "edge_fraction", "conformity", "short_count", "long_count",
    "violation_rms", "violation_max", "unavoidable_violations", "blocked_violations",
    "unresolved_violations", "other_unresolved_violations", "unresolved_share", "contains_worst_edge",
)
QUALITY_FIELDS = (
    "quality_count", "quality_fraction", "quality_min", "quality_p05", "quality_median",
    "quality_below_count", "quality_below_fraction", "quality_below_share", "contains_worst_triangle",
)
POPULATION_FIELDS = tuple(population+"_"+field for population in
                          ("all", "pure_interior", "boundary_influenced")
                          for field in EDGE_FIELDS+QUALITY_FIELDS) + ("unresolved_marked_boundary_violations",)


@dataclass
class Populations:
    faces: np.ndarray
    edges: np.ndarray
    boundary_vertices: np.ndarray
    boundary_adjacent: np.ndarray
    boundary_influenced: np.ndarray


def classify(mesh):
    """Partition active entities using marked one-sided edges and their owners."""
    e, t = mesh.edges, mesh.triangles
    edges, faces = e.ids(), t.ids()
    boundary_vertices = np.zeros(mesh.vertices.size, dtype=bool)
    boundary_vertices[e.endpoints[edges[e.frozen[edges]]].ravel()] = True
    boundary_adjacent = boundary_vertices[t.nodes[faces]].any(axis=1)
    face_mask = np.zeros(t.size, dtype=bool)
    face_mask[faces] = boundary_adjacent
    owners = e.owners[edges]
    influenced = face_mask[owners[:, 0]]
    second = owners[:, 1] >= 0
    influenced[second] |= face_mask[owners[second, 1]]
    return Populations(faces, edges, boundary_vertices, boundary_adjacent, influenced)


def statistics(mesh, low, high, quality_threshold, exempt=None, blocked=None):
    """Read cached values once; all masks are aligned with the active edge IDs."""
    population = classify(mesh)
    lengths = mesh.edges.length[population.edges]
    quality = mesh.triangles.quality[population.faces]
    violated = (lengths < low) | (lengths > high)
    logs = np.log(lengths)
    violation = np.maximum.reduce((np.log(low)-logs, logs-np.log(high), np.zeros(len(lengths))))
    if exempt is None:
        exempt = np.zeros(len(lengths), dtype=bool)
    unresolved = violated & ~exempt
    low_quality = quality < quality_threshold
    result = {}
    for name, edge_mask, face_mask in (
        ("all", np.ones(len(lengths), dtype=bool), np.ones(len(quality), dtype=bool)),
        ("pure_interior", ~population.boundary_influenced, ~population.boundary_adjacent),
        ("boundary_influenced", population.boundary_influenced, population.boundary_adjacent),
    ):
        selected_lengths, selected_violation = lengths[edge_mask], violation[edge_mask]
        n = int(np.count_nonzero(edge_mask))
        short = int(np.count_nonzero(selected_lengths < low))
        long = int(np.count_nonzero(selected_lengths > high))
        defects = int(np.count_nonzero(unresolved & edge_mask))
        certified_blocked = int(np.count_nonzero(blocked & edge_mask)) if blocked is not None else None
        values = dict(edge_count=n, edge_fraction=n/len(lengths),
                      conformity=1.-(short+long)/n if n else None,
                      short_count=short, long_count=long,
                      violation_rms=float(np.sqrt(np.mean(selected_violation**2))) if n else None,
                      violation_max=float(selected_violation.max()) if n else None,
                      unavoidable_violations=int(np.count_nonzero(exempt & edge_mask)) if blocked is not None else None,
                      blocked_violations=certified_blocked, unresolved_violations=defects if blocked is not None else None,
                      other_unresolved_violations=defects-certified_blocked if blocked is not None else None,
                      unresolved_share=defects/int(unresolved.sum()) if blocked is not None and unresolved.any() else None,
                      contains_worst_edge=bool(np.any(edge_mask & (violation == violation.max()))))
        selected_quality = quality[face_mask]
        count = int(np.count_nonzero(face_mask))
        bad = int(np.count_nonzero(low_quality & face_mask))
        values.update(quality_count=count, quality_fraction=count/len(quality),
                      quality_min=float(selected_quality.min()) if count else None,
                      quality_p05=float(np.percentile(selected_quality, 5)) if count else None,
                      quality_median=float(np.median(selected_quality)) if count else None,
                      quality_below_count=bad, quality_below_fraction=bad/count if count else None,
                      quality_below_share=bad/int(low_quality.sum()) if low_quality.any() else None,
                      contains_worst_triangle=bool(np.any(face_mask & (quality == quality.min()))))
        result.update({name+"_"+key: value for key, value in values.items()})
    marked = mesh.edges.frozen[population.edges]
    result["unresolved_marked_boundary_violations"] = int(np.count_nonzero(marked & unresolved)) \
        if blocked is not None else None
    return result


class OperationPopulations:
    """Attribute an attempt to its pre-operation cavity using live marked vertices."""

    def __init__(self, mesh):
        self.mesh = mesh
        edges = mesh.edges.ids()
        self.boundary_vertices = set(mesh.edges.endpoints[
            edges[mesh.edges.frozen[edges]]].ravel().tolist())

    def population(self, operation, slot):
        mesh = self.mesh
        if operation == "relocation":
            faces = mesh.vertex_triangles[slot]
        elif operation == "collapse":
            a, b = mesh.edges.endpoints[slot]
            faces = mesh.vertex_triangles[a] | mesh.vertex_triangles[b]
        else:
            faces = mesh.owners(slot)
        for face in faces:
            if any(node in self.boundary_vertices for node in mesh.triangles.nodes[face]):
                return "boundary_influenced"
        return "pure_interior"

    def split(self, vertex):
        self.boundary_vertices.add(vertex)

    def collapse(self, endpoints):
        for vertex in endpoints:
            if not self.mesh.vertices.active[vertex]:
                self.boundary_vertices.discard(vertex)
