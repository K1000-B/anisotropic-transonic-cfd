"""Persistent polygonal boundary identity across working vertex renumbering."""

from collections import defaultdict

import numpy as np


class BoundaryReference:
    """Immutable directed baseline segments, including their original markers."""

    def __init__(self, points, edges, tags):
        if len(edges) != len(tags):
            raise ValueError("Baseline edges and markers are not aligned.")
        self.segments = tuple((tuple(points[a]), tuple(points[b]), str(tag))
                              for (a, b), tag in zip(edges, tags))
        adjacent = defaultdict(set)
        for a, b, _ in self.segments:
            if a == b or b in adjacent[a]:
                raise ValueError("Degenerate or duplicate baseline boundary segment.")
            adjacent[a].add(b)
            adjacent[b].add(a)
        if any(len(neighbors) != 2 for neighbors in adjacent.values()):
            raise ValueError("Baseline boundary components must be closed polygonal chains.")
        self.vertices = frozenset(adjacent)
        self.axes = tuple(int(abs(b[1]-a[1]) > abs(b[0]-a[0])) for a, b, _ in self.segments)
        # Account for roundoff in coordinate interpolation and SU2 round trips.
        self.roundoff = tuple(32*np.spacing(max(abs(a[0]), abs(a[1]), abs(b[0]), abs(b[1])))
                              for a, b, _ in self.segments)

    def parameter(self, segment, point):
        """Return the monotone segment coordinate, or None for an off-segment point."""
        a, b, _ = self.segments[segment]
        axis = self.axes[segment]
        other = 1-axis
        along = (point[axis]-a[axis])/(b[axis]-a[axis])
        if not 0 <= along <= 1:
            return None
        transverse = a[other] + along*(b[other]-a[other])
        if abs(point[other]-transverse) > self.roundoff[segment]:
            return None
        return along

    def match(self, points, edges, tags):
        """Recover complete marker-preserving subdivisions in baseline order."""
        adjacent = defaultdict(list)
        by_coordinate = {}
        for (a, b), tag in zip(edges, tags, strict=True):
            adjacent[a].append((b, tag))
            adjacent[b].append((a, tag))
        for i, neighbors in adjacent.items():
            coordinate = tuple(points[i])
            if len(neighbors) != 2 or coordinate in by_coordinate:
                raise ValueError("Working boundary has a branch or coincident vertices.")
            by_coordinate[coordinate] = i
        if not self.vertices.issubset(by_coordinate):
            raise ValueError("Permanent baseline boundary vertex is missing.")
        permanent = {by_coordinate[point] for point in self.vertices}
        ordered, markers = [], []
        associations = {}
        for segment, (a, b, marker) in enumerate(self.segments):
            current, end = by_coordinate[a], by_coordinate[b]
            position = 0.
            while current != end:
                following = []
                for neighbor, tag in adjacent[current]:
                    if tag != marker or (neighbor in permanent and neighbor != end):
                        continue
                    parameter = self.parameter(segment, points[neighbor])
                    if parameter is not None and parameter > position:
                        following.append((neighbor, parameter))
                if len(following) != 1:
                    raise ValueError(f"Baseline segment {segment} ({marker}) has an invalid subdivision.")
                neighbor, position = following[0]
                key = (min(current, neighbor), max(current, neighbor))
                if key in associations:
                    raise ValueError("Working boundary edge covers multiple baseline segments.")
                associations[key] = segment
                ordered.append((current, neighbor))
                markers.append(marker)
                current = neighbor
        if len(associations) != len(edges):
            raise ValueError("Working boundary contains edges outside the baseline subdivisions.")
        return permanent, associations, np.asarray(ordered, dtype=np.int64).reshape(-1, 2), np.asarray(markers, dtype=str)
