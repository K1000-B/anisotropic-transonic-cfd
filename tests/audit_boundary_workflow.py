"""Audit the geometry and edge incidence of independently re-read SU2 outputs."""

import argparse
import csv
from math import fsum
from pathlib import Path
import sys

from benchmark_remesher import ROOT
import numpy as np

sys.path.insert(0, str(ROOT / "02_mesh_adaptation"))
from boundary_reference import BoundaryReference
from extract_solution import read_su2_mesh


def topology(points, triangles, boundary):
    sides = triangles[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2)
    keys, inverse, count = np.unique(np.sort(sides, axis=1), axis=0,
                                    return_inverse=True, return_counts=True)
    if np.any(count > 2) or np.any(np.bincount(triangles.ravel(), minlength=len(points)) == 0):
        raise ValueError("Mesh has non-manifold edges or isolated vertices.")
    boundary_keys = {tuple(sorted(edge)) for edge in boundary}
    if boundary_keys != {tuple(edge) for edge in keys[count == 1]}:
        raise ValueError("Marking and one-sided edge incidence do not agree.")
    signed = np.bincount(inverse, weights=np.where(sides[:, 0] < sides[:, 1], 1, -1))
    if np.any(signed[count == 2]):
        raise ValueError("Interior edge orientations are inconsistent.")
    a, b, c = points[triangles].transpose(1, 0, 2)
    u, v = b - a, c - a
    area = (u[:, 0]*v[:, 1] - u[:, 1]*v[:, 0]) / 2
    if not np.all(np.isfinite(area) & (area > 0)):
        raise ValueError("A triangle has invalid area or orientation.")
    return len(points) - len(keys) + len(triangles), fsum(area)


def component_count(boundary):
    neighbors = {}
    for a, b in boundary:
        neighbors.setdefault(a, []).append(b)
        neighbors.setdefault(b, []).append(a)
    remaining = set(neighbors)
    count = 0
    while remaining:
        count += 1
        stack = [remaining.pop()]
        while stack:
            for node in neighbors[stack.pop()]:
                if node in remaining:
                    remaining.remove(node)
                    stack.append(node)
    return count


def audit(run):
    baseline, baseline_triangles, boundary, tags = read_su2_mesh(run / "baseline" / "mesh.su2")
    reference = BoundaryReference(baseline, boundary, tags)
    initial_characteristic, initial_area = topology(baseline, baseline_triangles, boundary)
    initial_components = component_count(boundary)

    with (run / "adaptation_history.csv").open(newline="") as stream:
        records = list(csv.DictReader(stream))
    for record in records:
        path = run / record["mesh_path"]
        points, triangles, edges, markers = read_su2_mesh(path)
        permanent, _, _, _ = reference.match(points, edges, markers)
        characteristic, area = topology(points, triangles, edges)
        components = component_count(edges)
        relative_delta = (area - initial_area) / initial_area
        if characteristic != initial_characteristic or components != initial_components:
            raise ValueError(f"Topology differs from the baseline in {path}.")
        if abs(relative_delta) > 128 * np.finfo(float).eps:
            raise ValueError(f"Domain area differs from the baseline in {path}.")
        yield dict(cycle=record["cycle"], subiteration=record["subiteration"],
                   nodes=len(points), triangles=len(triangles), original_segments=len(boundary),
                   permanent_vertices=len(permanent), adaptive_vertices=len(np.unique(edges))-len(permanent),
                   boundary_edges=len(edges), boundary_components=components, euler_characteristic=characteristic,
                   relative_area_change=relative_delta, marker_names="|".join(sorted(set(markers))),
                   cfd_iterations=record["actual_flow_iterations"],
                   cfd_status=record["cfd_convergence_status"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    args = parser.parse_args()
    rows = list(audit(args.run))
    if not rows:
        raise ValueError("The run contains no completed solves.")
    writer = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
