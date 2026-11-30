
"""Hessian-based anisotropic adaptation of a 2D triangular SU2 mesh.

Input: NPZ produced by extract_solution.py (seven arrays).
Output: a new SU2 ASCII mesh, with its original boundary markers.

The source mesh supports a fixed, continuous P1 metric field. The working
mesh is modified independently by edge splits, collapses, diagonal swaps
and vertex relocation. No CFD solution is interpolated or recomputed here.

Only NumPy and the Python standard library are required.
"""

import argparse
from math import cbrt, isfinite, log, sqrt
from pathlib import Path
from time import perf_counter

import numpy as np


# Numerical safeguards, not physical metric parameters.
COMPLEXITY_RTOL = 1e-10
BARY_TOL = 1e-10
QUALITY_GAIN = 1e-6
LOCAL_QUALITY = 0.08
FINAL_QUALITY = 0.20
MIDPOINT_RTOL = 1e-7
WALK_TOL = 32*np.finfo(float).eps
GEOMETRY_RTOL = 64*np.finfo(float).eps
QUALITY_FACTOR = 2*sqrt(3)


class MeshValidationError(ValueError):
    """The working mesh failed an existing topology or geometry check."""


# ============================================================
# 1. INPUT AND SOURCE MESH GEOMETRY
# ============================================================

def load_input(input_path):
    """Read the seven aligned NumPy arrays without changing their numbering."""

    with np.load(input_path, allow_pickle=False) as data:
        points = data['points'].astype(float)
        triangles = data['triangles']
        scalar = data['scalar'].astype(float)
        boundary_edges = data['boundary_edges']
        boundary_tags = data['boundary_tags'].astype(str)
        boundary_nodes = data['boundary_nodes']
        field_name = data['field_name'].item()

    if points.ndim != 2 or points.shape[1] != 2 or len(points) < 3:
        raise ValueError('Expected a nonempty (N, 2) points array.')

    if scalar.shape != (len(points),):
        raise ValueError('Invalid nodal scalar array.')

    if not np.isfinite(points).all() or not np.isfinite(scalar).all():
        raise ValueError('Non-finite coordinates or scalar values.')

    for array, width in ((triangles, 3), (boundary_edges, 2)):
        if (array.ndim != 2 or array.shape[1] != width or not len(array)
                or not np.issubdtype(array.dtype, np.integer)
                or np.any(array < 0) or np.any(array >= len(points))):
            raise ValueError('Invalid mesh connectivity.')

    if boundary_tags.shape != (len(boundary_edges),):
        raise ValueError('Boundary tags and edges are not aligned.')

    if np.any(boundary_tags == ''):
        raise ValueError('Empty boundary marker.')

    if (boundary_nodes.ndim != 1
            or not np.issubdtype(boundary_nodes.dtype, np.integer)
            or np.any(boundary_nodes < 0)
            or np.any(boundary_nodes >= len(points))):
        raise ValueError('Invalid boundary_nodes array.')

    protected = np.union1d(boundary_edges, boundary_nodes)

    return (
        points,
        triangles.copy(),
        scalar,
        boundary_edges,
        boundary_tags,
        protected,
        field_name
    )


def triangle_vertices(T, triangles):
    """Return the three vertex indices i, j, l of source triangle T."""

    return triangles[T]


def double_area(a, b, c):
    """Twice the signed physical area; positive for CCW triangles."""

    u, v = b - a, c - a

    return float(u[0] * v[1] - u[1] * v[0])


def triangle_geometry(points, triangles):
    """Build B_T and |T| for every source triangle, exactly as in the theory."""

    x = points[triangles]

    B = np.stack(
        (x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]),
        axis=1
    )

    signed = np.linalg.det(B)

    if not np.isfinite(signed).all() or np.any(signed == 0):
        raise ValueError('Degenerate source triangle.')

    # Orient the working/source connectivity consistently,
    # without moving nodes.

    reverse = signed < 0

    triangles[reverse] = triangles[reverse][:, [0, 2, 1]]

    x = points[triangles]

    B = np.stack(
        (x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]),
        axis=1
    )

    return B, 0.5 * np.abs(signed)


def incident_triangles(triangles, n_vertices):
    """Build vertex-to-triangle adjacency once for differential recovery."""

    incident = [[] for _ in range(n_vertices)]

    for T, (i, j, l) in enumerate(triangles):

        for vertex in (i, j, l):

            incident[vertex].append(T)

    return [
        np.asarray(ids, dtype=int)
        for ids in incident
    ]


# ============================================================
# 2. DOUBLE P1 DIFFERENTIAL RECONSTRUCTION
# ============================================================

def triangle_gradient(T, triangles, scalar, B):
    """Solve B_T g_T = [phi_j - phi_i, phi_l - phi_i] for one triangle."""

    i, j, l = triangle_vertices(T, triangles)

    return np.linalg.solve(
        B[T],
        [scalar[j] - scalar[i], scalar[l] - scalar[i]]
    )


def element_gradients(triangles, scalar, B):
    """The same linear solve for all triangles, using NumPy batch operations."""

    # Retrieve the scalar values of the three vertices
    # of every triangle.

    f = scalar[triangles]

    # Construct the edge differences of the scalar field.

    rhs = f[:, 1:] - f[:, :1]

    # Solve all independent 2x2 systems simultaneously.

    return np.linalg.solve(B, rhs[..., None])[..., 0]


def recover_at_nodes(element_values, incident, areas, area_sums):
    """Area-weighted nodal average of an elementwise vector field."""

    result = np.empty(
        (len(incident), element_values.shape[1])
    )

    for i, ids in enumerate(incident):

        result[i] = np.sum(
            areas[ids, None] * element_values[ids],
            axis=0
        ) / area_sums[i]

    return result


def recover_hessian(
    triangles,
    scalar,
    B,
    incident,
    areas,
    area_sums
):
    """Recover gradients, differentiate each component, then symmetrise D."""

    count = len(area_sums)

    def recover(values):
        if incident is not None:
            return recover_at_nodes(values, incident, areas, area_sums)
        weighted = values * areas[:, None]
        return np.column_stack([
            sum(np.bincount(triangles[:, side], weights=component, minlength=count)
                for side in range(3))
            for component in weighted.T
        ]) / area_sums[:, None]

    gradient = recover(element_gradients(triangles, scalar, B))
    nodal = np.stack([
        recover(element_gradients(triangles, component, B))
        for component in gradient.T
    ], axis=1)
    return 0.5*(nodal + nodal.transpose(0, 2, 1))


# ============================================================
# 3. CURVATURE AND ANALYTICAL OPTIMAL METRIC
# ============================================================

def regularised_curvature(H, epsilon):
    """
    K = Q diag(max(abs(lambda), epsilon)) Q^T
    det(K) = k1*k2
    """

    # Spectral decomposition of the symmetric Hessian.

    eigenvalues, Q = np.linalg.eigh(H)

    # Take the absolute value of the Hessian eigenvalues
    # and impose the strictly positive curvature floor.

    k = np.maximum(
        np.abs(eigenvalues),
        epsilon
    )

    # Reconstruct the regularised curvature tensors.

    K = (
        Q * k[:, None, :]
    ) @ Q.transpose(0, 2, 1)

    # Compute the determinant directly from the eigenvalues.

    det_K = k[:, 0] * k[:, 1]

    if (
        not np.isfinite(K).all()
        or not np.isfinite(det_K).all()
        or np.any(det_K <= 0)
    ):
        raise ValueError(
            'Invalid curvature spectrum; check epsilon and field scale.'
        )

    return K, det_K


def optimal_metric(A, K, det_K, target_nodes, p):
    """Apply the analytical result, using complexity as the actual budget."""

    # Convert the indicative vertex budget into the target
    # metric complexity.

    C_star = (
        np.sqrt(3.0) / 2.0
    ) * target_nodes

    # Compute the global scaling factor:
    #
    # s_star = C_star /
    #          sum_i(A_i * det(K_i)^(p/(2*(p+1))))

    s_star = C_star / np.sum(
        A * det_K ** (p / (2.0 * (p + 1)))
    )

    # Construct the optimal metric:
    #
    # M_star_i =
    #     s_star * det(K_i)^(-1/(2*(p+1))) * K_i

    M_star = (
        s_star * det_K ** (-1.0 / (2.0 * (p + 1)))
    )[:, None, None] * K

    if (
        not np.isfinite(M_star).all()
        or not np.isfinite(s_star)
        or s_star <= 0
    ):
        raise ValueError('Invalid optimal metric scaling.')

    return M_star, C_star, s_star


def complexity(A, M):
    """Discrete complexity: sum_i A_i sqrt(det(M_i))."""

    eig = np.linalg.eigvalsh(M)

    if np.any(eig <= 0) or not np.isfinite(eig).all():
        raise ValueError('Metric is not positive definite.')

    return float(
        np.sum(
            A
            * np.sqrt(eig[:, 0])
            * np.sqrt(eig[:, 1])
        )
    )


def bounded_metric(
    M_star,
    A,
    C_star,
    h_min,
    h_max,
    max_aspect_ratio
):
    """Apply spectral bounds and restore complexity by log-space bisection."""

    # The target element sizes and metric eigenvalues satisfy:
    #
    # h = 1 / sqrt(lambda)
    #
    # Consequently:
    #
    # 1 / h_max^2 <= lambda <= 1 / h_min^2

    low = 1.0 / h_max**2
    high = 1.0 / h_min**2

    area = np.sum(A)

    # Verify the feasibility of the prescribed complexity.

    C_min = area * low
    C_max = area * high

    if (
        C_star < C_min * (1 - COMPLEXITY_RTOL)
        or C_star > C_max * (1 + COMPLEXITY_RTOL)
    ):
        raise ValueError(
            f'Infeasible complexity {C_star:g}; '
            f'interval [{C_min:g}, {C_max:g}].'
        )

    # Diagonalise the optimal metric once.
    #
    # Positive scalar multiplication modifies the eigenvalues
    # but does not modify the eigenvectors.

    eigenvalues, Q = np.linalg.eigh(M_star)

    if np.any(eigenvalues <= 0) or not np.isfinite(eigenvalues).all():
        raise ValueError('Invalid optimal metric spectrum.')

    log_eigenvalues = np.log(eigenvalues)
    log_low, log_high = np.log(low), np.log(high)

    def evaluate(log_beta):

        # Scale BEFORE bounding.
        # The directions of the eigenvectors remain fixed.

        values = np.exp(
            np.clip(
                log_beta + log_eigenvalues,
                log_low,
                log_high
            )
        )

        # The eigenvalues are sorted in ascending order.
        #
        # lambda_minus = values[:, 0]
        # lambda_plus  = values[:, 1]
        #
        # Enforce:
        #
        # sqrt(lambda_plus / lambda_minus) <= A_max

        values[:, 0] = np.maximum(
            values[:, 0],
            values[:, 1] / max_aspect_ratio**2
        )

        # Compute the complexity of the bounded metric.

        C = np.sum(
            A
            * np.sqrt(values[:, 0])
            * np.sqrt(values[:, 1])
        )

        return C, values

    # Construct the initial bisection interval.
    #
    # At the lower endpoint, all metric eigenvalues
    # reach their minimum allowed value.
    #
    # At the upper endpoint, all metric eigenvalues
    # reach their maximum allowed value.

    left = np.log(low) - np.log(np.max(eigenvalues))

    right = np.log(high) - np.log(np.min(eigenvalues))

    # Endpoints also handle an isotropic fixed-size metric
    # and saturated budgets.

    for trial in (left, right):

        C, values = evaluate(trial)

        if abs(C - C_star) / C_star <= COMPLEXITY_RTOL:

            return (
                (Q * values[:, None, :]) @ Q.transpose(0, 2, 1),
                np.exp(trial)
            )

    # Restore the complexity using bisection in log(beta).

    for _ in range(100):

        trial = 0.5 * (left + right)

        C, values = evaluate(trial)

        if abs(C - C_star) / C_star <= COMPLEXITY_RTOL:

            return (
                (Q * values[:, None, :]) @ Q.transpose(0, 2, 1),
                np.exp(trial)
            )

        if C < C_star:

            left = trial

        else:

            right = trial

    raise RuntimeError(
        'Bounded metric complexity bisection failed.'
    )


# ============================================================
# 4. FIXED PIECEWISE-P1 METRIC FIELD
# ============================================================

def _edge_topology(triangles, vertex_count):
    """Extract canonical edges and owners opposite each triangle vertex."""
    pairs = np.sort(triangles[:, [[1, 2], [2, 0], [0, 1]]], axis=2)
    # A pair fits in int64 for any mesh representable in available memory.
    keys, inverse, counts = np.unique(
        (pairs[..., 0]*vertex_count + pairs[..., 1]).ravel(),
        return_inverse=True, return_counts=True,
    )
    if np.any(counts > 2):
        raise ValueError('Non-manifold edge.')
    order = np.argsort(inverse, kind='stable')
    starts = np.cumsum(counts) - counts
    owners = np.full((len(keys), 2), -1, dtype=np.int64)
    owners[:, 0] = order[starts] // 3
    shared = counts == 2
    owners[shared, 1] = order[starts[shared]+1] // 3
    edges = np.column_stack(divmod(keys, vertex_count))
    return edges, inverse.reshape(-1, 3), owners


def _quadratic(metric, dx, dy):
    xx, xy, yy = metric
    return dx*(xx*dx + xy*dy) + dy*(xy*dx + yy*dy)


def _affine_length(qa, qb, width=1.0):
    """Integral of the square root of a positive affine quadratic form."""
    if min(qa, qb) <= 0:
        raise ValueError('Non-positive metric edge integrand.')
    # Scale by the larger square root to avoid a product of squared values.
    a, b = sqrt(qa), sqrt(qb)
    hi, lo = max(a, b), min(a, b)
    ratio = lo / hi
    return (2*width/3) * hi * (1 + ratio*ratio/(1+ratio))


def _integral_fraction(qa, qb, fraction):
    """Coordinate fraction corresponding to a fraction of an affine integral."""
    # Factor the difference of cubes and the difference of squares. This
    # also gives the constant-integrand limit without subtracting close roots.
    scale = max(qa, qb)
    a, b = sqrt(qa/scale), sqrt(qb/scale)
    root = cbrt((1-fraction)*a**3 + fraction*b**3)
    return (fraction * (a*a + a*b + b*b) / (a*a + a*root + root*root)
            * (a+root) / (a+b))


class _SourceBoxes:
    """Linear-storage hierarchy of padded source triangle boxes."""

    def __init__(self, coordinates):
        lower, upper = coordinates.min(axis=1), coordinates.max(axis=1)
        padding = 2*BARY_TOL*(upper-lower)
        self.lower = np.nextafter(lower-padding, -np.inf)
        self.upper = np.nextafter(upper+padding, np.inf)
        # Spatial ordering of small contiguous leaves by interleaved grid bits.
        # Quantization affects search order only. Boxes keep full precision.
        center = (lower+upper)*0.5
        span = np.ptp(center, axis=0)
        grid = ((center-center.min(axis=0))/np.where(span > 0, span, 1)*65535)
        x, y = grid.astype(np.uint32).T
        for shift, mask in ((8, 0x00ff00ff), (4, 0x0f0f0f0f),
                            (2, 0x33333333), (1, 0x55555555)):
            x = (x | (x << shift)) & mask
            y = (y | (y << shift)) & mask
        self.order = np.argsort(x | (y << 1), kind='stable')
        self.leaf_size = 12
        starts = np.arange(0, len(self.order), self.leaf_size)
        lo = np.minimum.reduceat(self.lower[self.order], starts, axis=0)
        hi = np.maximum.reduceat(self.upper[self.order], starts, axis=0)
        self.levels = []
        while True:
            # Python tuples speed up scalar fallback tree traversal.
            self.levels.append(list(zip(*lo.T.tolist(), *hi.T.tolist())))
            if len(lo) == 1:
                break
            starts = np.arange(0, len(lo), 2)
            lo = np.minimum.reduceat(lo, starts, axis=0)
            hi = np.maximum.reduceat(hi, starts, axis=0)

    def candidates(self, a, b):
        low_x, high_x = sorted((a[0], b[0]))
        low_y, high_y = sorted((a[1], b[1]))
        stack = [(len(self.levels)-1, 0)]
        leaves = []
        while stack:
            level, index = stack.pop()
            lx, ly, hx, hy = self.levels[level][index]
            if lx > high_x or ly > high_y or hx < low_x or hy < low_y:
                continue
            if level:
                child = 2*index
                stack.append((level-1, child))
                if child+1 < len(self.levels[level-1]):
                    stack.append((level-1, child+1))
            else:
                start = self.leaf_size*index
                leaves.append(self.order[start:start+self.leaf_size])
        if not leaves:
            return np.empty(0, dtype=np.int64)
        ids = np.concatenate(leaves)
        lo, hi = self.lower[ids], self.upper[ids]
        return ids[(lo[:, 0] <= high_x) & (lo[:, 1] <= high_y)
                   & (hi[:, 0] >= low_x) & (hi[:, 1] >= low_y)]


class MetricField:
    """Immutable continuous P1 source metric and exact segment integrals.

    An integral is (length, support). Support is a source triangle for one
    affine region, or a tuple of pieces (end, qa, qb, length, triangle).
    Each piece starts at the previous end, initially zero.
    """

    def __init__(self, points, triangles, metrics):
        self.points = np.array(points, dtype=float, copy=True)
        self.triangles = np.array(triangles, dtype=np.int64, copy=True)
        self.metrics = np.array(metrics[:, [0, 0, 1], [0, 1, 1]], dtype=float)
        self.corner_metrics = self.metrics[self.triangles].reshape(-1, 9)
        edges, self.triangle_edges, self.edge_owners = _edge_topology(
            self.triangles, len(points))
        self.edges = edges
        neighbors = self.edge_owners[self.triangle_edges]
        self.neighbors = np.where(neighbors[..., 0] == np.arange(len(triangles))[:, None],
                                  neighbors[..., 1], neighbors[..., 0])
        coordinates = self.points[self.triangles]
        u, v = coordinates[:, 1]-coordinates[:, 0], coordinates[:, 2]-coordinates[:, 0]
        det = u[:, 0]*v[:, 1] - u[:, 1]*v[:, 0]
        if np.any(det == 0) or not np.isfinite(det).all():
            raise ValueError('Degenerate source triangle.')
        origins = coordinates[:, 0]
        inverse = np.column_stack((v[:, 1], -v[:, 0], -u[:, 1], u[:, 0])) / det[:, None]
        self.transforms = np.column_stack((origins, inverse))
        self.boxes = _SourceBoxes(coordinates)
        # CSR vertex fans support straight-walk initialization at a source vertex.
        flat = self.triangles.ravel()
        self.fan_triangles = np.argsort(flat, kind='stable') // 3
        self.fan_offsets = np.r_[0, np.cumsum(np.bincount(flat, minlength=len(points)))]
        for array in (self.points, self.triangles, self.metrics, self.corner_metrics, self.transforms,
                      self.neighbors, self.edges, self.triangle_edges, self.edge_owners,
                      self.fan_triangles, self.fan_offsets):
            array.flags.writeable = False
        self.evaluations = 0
        self.segment_queries = 0
        self.point_fallbacks = 0
        self.segment_fallbacks = 0

    def fan(self, vertex):
        lo, hi = self.fan_offsets[vertex:vertex+2]
        return self.fan_triangles[lo:hi]

    @staticmethod
    def _weights(point, transform):
        ox, oy, xx, xy, yx, yy = transform
        x, y = point
        u, v = x-ox, y-oy
        s, t = xx*u+xy*v, yx*u+yy*v
        return (1-s-t, s, t)

    def _interpolate(self, triangle, weights):
        w, u, v = weights
        if min(weights) < 0:
            w, u, v = max(w, 0.), max(u, 0.), max(v, 0.)
            total = w+u+v
            w, u, v = w/total, u/total, v/total
        ax, az, ay, bx, bz, by, cx, cz, cy = self.corner_metrics[triangle].tolist()
        return (w*ax+u*bx+v*cx, w*az+u*bz+v*cz, w*ay+u*by+v*cy)

    def sample(self, point, hint=-1):
        """Return packed xx, xy, yy tensor components and source triangle ID."""
        self.evaluations += 1
        xy = tuple(point)
        if hint >= 0:
            # A local adjacency walk. A cycle or the physical boundary hands
            # over to the full search, which also works on non-convex supports.
            previous = -1
            for _ in range(8):
                w = self._weights(xy, self.transforms[hint].tolist())
                if min(w) >= -BARY_TOL:
                    return self._interpolate(hint, w), hint
                side = min(range(3), key=w.__getitem__)
                neighbor = int(self.neighbors[hint, side])
                if neighbor == previous or neighbor < 0:
                    break
                previous, hint = hint, neighbor
        self.point_fallbacks += 1
        ids = self.boxes.candidates(xy, xy)
        for triangle in sorted(ids.tolist()):
            w = self._weights(xy, self.transforms[triangle].tolist())
            if min(w) >= -BARY_TOL:
                return self._interpolate(triangle, w), triangle
        raise ValueError('Point outside the source mesh.')

    def at(self, point):
        (xx, xy, yy), _ = self.sample(point)
        return np.array(((xx, xy), (xy, yy)))

    def _walk(self, a, b, dx, dy, seeds, ma, mb):
        tolerance = WALK_TOL
        for seed in seeds:
            triangle = seed
            transform = self.transforms[triangle].tolist()
            w0 = self._weights(a, transform)
            if min(w0) < -BARY_TOL:
                continue
            w1 = self._weights(b, transform)
            if min(w1) >= -BARY_TOL:
                return _affine_length(_quadratic(ma, dx, dy),
                                      _quadratic(mb, dx, dy)), triangle
            # A source vertex belongs to several triangles. Only attempt a
            # starting triangle whose interior contains the outgoing ray.
            u, v, w = w0
            p, q, r = w1
            if ((u <= tolerance and p < -BARY_TOL)
                    or (v <= tolerance and q < -BARY_TOL)
                    or (w <= tolerance and r < -BARY_TOL)):
                continue
            pieces = []
            start = 0.0
            qa = _quadratic(ma, dx, dy)
            while True:
                if min(w1) >= -BARY_TOL:
                    qb = _quadratic(mb, dx, dy)
                    pieces.append((1., qa, qb, _affine_length(qa, qb, 1-start), triangle))
                    return sum(p[3] for p in pieces), tuple(pieces)
                u, v, w = w0
                p, q, r = w1
                e0 = u/(u-p) if p < -BARY_TOL else 1.
                e1 = v/(v-q) if q < -BARY_TOL else 1.
                e2 = w/(w-r) if r < -BARY_TOL else 1.
                fraction = min(e0, e1, e2)
                side = 0 if fraction == e0 else (1 if fraction == e1 else 2)
                if (fraction <= tolerance
                        or ((e0-fraction <= tolerance) + (e1-fraction <= tolerance)
                            + (e2-fraction <= tolerance)) > 1):
                    break
                end = start+(1-start)*fraction
                if not start < end < 1.:
                    break
                neighbor = int(self.neighbors[triangle, side])
                if neighbor < 0:
                    break
                crossing = (u+fraction*(p-u), v+fraction*(q-v), w+fraction*(r-w))
                qb = _quadratic(self._interpolate(triangle, crossing), dx, dy)
                pieces.append((end, qa, qb, _affine_length(qa, qb, end-start), triangle))
                qa = qb
                start, triangle = end, neighbor
                transform = self.transforms[triangle].tolist()
                w0 = self._weights((a[0]+start*dx, a[1]+start*dy), transform)
                w1 = self._weights(b, transform)
                if min(w0) < -BARY_TOL:
                    break
            # Ambiguous crossings (including source vertices) need full coverage
            # checking. Progress in t prevents a connectivity-walk cycle.
            break
        return None

    def _clip(self, a, b, dx, dy):
        """Intersect candidate triangles, resolving ambiguous ownership by coverage."""
        self.segment_fallbacks += 1
        ids = self.boxes.candidates(a, b)
        transforms = self.transforms[ids]

        def weights(xy):
            delta = xy-transforms[:, :2]
            u = delta[:, 0]*transforms[:, 2]+delta[:, 1]*transforms[:, 3]
            v = delta[:, 0]*transforms[:, 4]+delta[:, 1]*transforms[:, 5]
            return np.column_stack((1-u-v, u, v))

        w0, w1 = weights(a), weights(b)
        dw = w1-w0
        # Snap endpoint roundoff before clipping. Use the actual zero crossing
        # in the interior. Tolerance-expanded intervals are reserved for
        # geometric ambiguities where strict clipping cannot cover the segment.
        for tolerance in (0., BARY_TOL):
            start = w0.copy()
            end = w1.copy()
            if not tolerance:
                start[np.abs(start) <= BARY_TOL] = 0.
                end[np.abs(end) <= BARY_TOL] = 0.
            delta = end-start
            crosses = np.zeros_like(start)
            np.divide(-tolerance-start, delta, out=crosses, where=delta != 0)
            lo = np.maximum(0., np.where(delta > 0, crosses, 0.).max(axis=1))
            hi = np.minimum(1., np.where(delta < 0, crosses, 1.).min(axis=1))
            valid = np.flatnonzero((hi > lo) & ~np.any((delta == 0) & (start < -tolerance), axis=1))
            order = valid[np.lexsort((ids[valid], -hi[valid], lo[valid]))]
            covered = 0.
            selected = []
            for k in order.tolist():
                if hi[k] <= covered:
                    continue
                if lo[k] > covered + BARY_TOL:
                    break
                end_t = float(hi[k])
                selected.append((k, covered, end_t))
                covered = end_t
                if covered == 1.:
                    break
            if selected and covered == 1.:
                pieces = []
                for k, start_t, end_t in selected:
                    triangle = int(ids[k])
                    ma = self._interpolate(triangle, (w0[k]+start_t*dw[k]).tolist())
                    mb = self._interpolate(triangle, (w0[k]+end_t*dw[k]).tolist())
                    qa, qb = _quadratic(ma, dx, dy), _quadratic(mb, dx, dy)
                    pieces.append((end_t, qa, qb, _affine_length(qa, qb, end_t-start_t), triangle))
                return sum(p[3] for p in pieces), tuple(pieces)
        raise ValueError(f'Edge leaves the source domain: {a} -> {b}.')

    def segment(self, a, b, ma, mb, hint_a, hint_b, vertex_a=-1, vertex_b=-1):
        """Integrate from a to b, using stored source ownership when available."""
        self.segment_queries += 1
        a, b = tuple(a), tuple(b)
        dx, dy = b[0]-a[0], b[1]-a[1]
        if dx == 0 and dy == 0:
            raise ValueError('Zero-length edge.')
        if hint_a == hint_b and hint_a >= 0:
            return _affine_length(_quadratic(ma, dx, dy), _quadratic(mb, dx, dy)), hint_a
        seeds = [hint for hint in (hint_a, hint_b) if hint >= 0]
        if vertex_a >= 0:
            seeds.extend(self.fan(vertex_a).tolist())
        result = self._walk(a, b, dx, dy, dict.fromkeys(seeds), ma, mb)
        if result is not None:
            return result
        if vertex_b >= 0:
            result = self._walk(b, a, -dx, -dy, self.fan(vertex_b).tolist(), mb, ma)
            if result is not None:
                length, support = result
                if isinstance(support, tuple):
                    support = self._reverse(support)
                return length, support
        return self._clip(a, b, dx, dy)

    @staticmethod
    def _reverse(pieces):
        starts = [0.] + [p[0] for p in pieces[:-1]]
        return tuple((1-start, qb, qa, length, triangle)
                     for start, (_, qa, qb, length, triangle) in
                     reversed(list(zip(starts, pieces))))

    def length(self, a, b):
        a, b = sorted((tuple(a), tuple(b)))
        if a == b:
            return 0.
        ma, ha = self.sample(a)
        mb, hb = self.sample(b)
        return self.segment(a, b, ma, mb, ha, hb)[0]

    def midpoint(self, a, b):
        a, b = sorted((tuple(a), tuple(b)))
        ma, ha = self.sample(a)
        mb, hb = self.sample(b)
        length, support = self.segment(a, b, ma, mb, ha, hb)
        t, _, _ = self.bisect(a, b, ma, mb, length, support)
        return np.asarray(a)+t*(np.asarray(b)-a)

    def bisect(self, a, b, ma, mb, length, support):
        """Return the midpoint parameter and both restricted support records."""
        if not isinstance(support, tuple):
            dx, dy = b[0]-a[0], b[1]-a[1]
            t = _integral_fraction(_quadratic(ma, dx, dy), _quadratic(mb, dx, dy), 0.5)
            return t, support, support
        remaining, start = 0.5*length, 0.
        for k, (end, qa, qb, piece_length, triangle) in enumerate(support):
            if remaining <= piece_length:
                fraction = _integral_fraction(qa, qb, max(0., remaining/piece_length))
                t = start + (end-start)*fraction
                q = (1-fraction)*qa+fraction*qb
                left = support[:k]
                right = support[k+1:]
                if t > start:
                    left += ((t, qa, q, remaining, triangle),)
                if end > t:
                    right = ((end, q, qb, piece_length-remaining, triangle),) + right
                return t, self._restrict(left, 0., t), self._restrict(right, t, 1.)
            remaining -= piece_length
            start = end
        raise RuntimeError('Metric midpoint not found.')

    @staticmethod
    def _restrict(pieces, start, end):
        width = end-start
        if len(pieces) == 1:
            return pieces[0][4]
        return tuple(((right-start)/width, qa*width*width, qb*width*width, length, triangle)
                     for right, qa, qb, length, triangle in pieces)


def build_metric_field(points, triangles, M):
    """Return the public evaluation, length and midpoint callables."""
    field = MetricField(points, triangles, M)
    return field.at, field.length, field.midpoint


# ============================================================
# 5. WORKING MESH AND LOCAL OPERATIONS
# ============================================================

def edge_key(a, b):
    """Return a canonical unoriented edge identifier."""

    return (a, b) if a < b else (b, a)


def triangle_edges(t):
    """Return the three unoriented edges of a triangle."""

    i, j, l = t

    return (
        edge_key(i, j),
        edge_key(j, l),
        edge_key(l, i)
    )


def metric_quality(coords, metric_at):
    """
    Mean ratio using the average of the three vertex
    metric tensors.

    Q_M = 4*sqrt(3)*A_M / sum(L_M^2)

    A value of one corresponds to an equilateral triangle
    in metric space.
    """

    a, b, c = coords

    area2 = double_area(a, b, c)

    if area2 <= 0:
        return 0.0

    # Approximate the metric inside the triangle by the
    # arithmetic mean of its three vertex metrics.

    M = (
        metric_at(a)
        + metric_at(b)
        + metric_at(c)
    ) / 3.0

    # Compute the three physical edge vectors.

    d = np.array([
        b-a,
        c-b,
        a-c
    ])

    # Sum of squared edge lengths in the averaged metric.

    den = np.einsum(
        'ni,ij,nj->',
        d,
        M,
        d
    )

    return float(
        2
        * np.sqrt(3)
        * area2
        * np.sqrt(np.linalg.det(M))
        / den
    )


def _triangle_properties(x, m):
    """Vectorized twice-area, geometric scale and mean-ratio quality."""
    u, v, w = x[:, 1]-x[:, 0], x[:, 2]-x[:, 1], x[:, 0]-x[:, 2]
    area = u[:, 1]*w[:, 0]-u[:, 0]*w[:, 1]
    scale = np.maximum.reduce(tuple(np.sum(d*d, axis=1) for d in (u, v, w)))
    xx, xy, yy = (m.sum(axis=1)/3).T
    den = sum(xx*d[:, 0]**2 + 2*xy*d[:, 0]*d[:, 1] + yy*d[:, 1]**2
              for d in (u, v, w))
    quality = QUALITY_FACTOR*area*np.sqrt(xx*yy-xy*xy)/den
    return area, scale, quality


class _Slots:
    """Geometrically growing, reusable slots for homogeneous numerical arrays."""

    def __init__(self, size, **fields):
        self.size = size
        self.capacity = max(size, 8)
        self.free = []
        self.fields = ('active', *fields)
        self.active = np.zeros(self.capacity, dtype=bool)
        self.active[:size] = True
        for name, (dtype, shape) in fields.items():
            setattr(self, name, np.empty((self.capacity, *shape), dtype=dtype))

    def next_id(self):
        return self.free[-1] if self.free else self.size

    def allocate(self):
        if self.free:
            slot = self.free.pop()
        else:
            slot = self.size
            if slot == self.capacity:
                self.capacity += self.capacity//2
                for name in self.fields:
                    old = getattr(self, name)
                    new = np.empty((self.capacity, *old.shape[1:]), dtype=old.dtype)
                    new[:slot] = old
                    setattr(self, name, new)
                self.active[slot:] = False
            self.size += 1
        self.active[slot] = True
        return slot

    def release(self, slot):
        self.active[slot] = False
        self.free.append(slot)

    def ids(self):
        return np.flatnonzero(self.active[:self.size])

    def __len__(self):
        return self.size-len(self.free)


class Mesh:
    """Working triangle mesh, stable entity IDs and committed property caches."""

    def __init__(self, points, triangles, boundary_edges, boundary_tags, boundary_nodes, field,
                 *, boundary_reference=None):
        self.boundary_edges = np.array(boundary_edges, dtype=np.int64, copy=True).reshape(-1, 2)
        self.boundary_tags = np.asarray(boundary_tags, dtype=str).copy()
        if len(self.boundary_edges) != len(self.boundary_tags):
            raise ValueError('Boundary tags and edges are not aligned.')
        self.boundaries = {edge_key(a, b) for a, b in self.boundary_edges.tolist()}
        if len(self.boundaries) != len(self.boundary_edges):
            raise MeshValidationError('Duplicate marked boundary edge.')
        boundary_vertices = np.unique(self.boundary_edges)
        protected_vertices = np.union1d(boundary_vertices, boundary_nodes)
        self.boundary_reference = boundary_reference
        self.boundary_dirty = False
        self.permanent_boundary = set(boundary_vertices.tolist())
        self.boundary_segments = {}
        if boundary_reference is not None:
            (self.permanent_boundary, self.boundary_segments, self.boundary_edges,
             self.boundary_tags) = self._match_boundary(points, self.boundary_edges, self.boundary_tags)
            extra = np.setdiff1d(boundary_nodes, boundary_vertices)
            self.protected = np.union1d(sorted(self.permanent_boundary), extra).astype(np.int64)
        else:
            self.protected = protected_vertices
        self.protected_points = points[self.protected].copy()

        triangles = np.asarray(triangles, dtype=np.int64)
        if isinstance(field, MetricField):
            edges, triangle_edges, owners = field.edges, field.triangle_edges, field.edge_owners
        else:
            edges, triangle_edges, owners = _edge_topology(triangles, len(points))
        self.edge_ids = dict(zip(map(tuple, edges.tolist()), range(len(edges))))
        self.pieces = {}
        self.midpoints = {}
        self.generation = 0
        self.cache_reads = 0

        self.vertices = vertices = _Slots(
            len(points), xy=(float, (2,)), metric=(float, (3,)),
            hint=(np.int64, ()), origin=(np.int64, ()), protected=(bool, ()),
        )
        self.edges = e = _Slots(
            len(edges), endpoints=(np.int64, (2,)), owners=(np.int64, (2,)),
            length=(float, ()), support=(np.int64, ()), generation=(np.int64, ()),
            center_metric=(float, (3,)), frozen=(bool, ()),
        )
        self.triangles = t = _Slots(
            len(triangles), nodes=(np.int64, (3,)), edges=(np.int64, (3,)),
            area=(float, ()), quality=(float, ()),
        )
        n, nt, ne = len(vertices), len(t), len(e)
        vertices.xy[:n] = points
        vertices.origin[:n] = np.arange(n)
        vertices.protected[:n] = False
        vertices.protected[protected_vertices] = True
        t.nodes[:nt], t.edges[:nt] = triangles, triangle_edges
        e.endpoints[:ne], e.owners[:ne] = edges, owners
        e.generation[:ne] = 0
        e.center_metric[:ne] = np.nan
        e.frozen[:ne] = False
        if {tuple(row) for row in edges[owners[:, 1] < 0].tolist()} != self.boundaries:
            raise MeshValidationError('Boundary markers do not match mesh connectivity.')
        for key in self.boundaries:
            e.frozen[self.edge_ids[key]] = True

        self.vertex_triangles = [set() for _ in range(n)]
        connectivity = triangles.tolist()
        secondary = set()
        for i, (a, b, c) in enumerate(connectivity):
            key = tuple(sorted((a, b, c)))
            if key in secondary:
                raise MeshValidationError('Duplicate source triangles.')
            secondary.add(key)
            self.vertex_triangles[a].add(i)
            self.vertex_triangles[b].add(i)
            self.vertex_triangles[c].add(i)
        del secondary, connectivity
        if isinstance(field, MetricField):
            if np.any(np.diff(field.fan_offsets) == 0):
                raise MeshValidationError('Isolated source vertex.')
            vertices.metric[:n] = field.metrics
            vertices.hint[:n] = field.fan_triangles[field.fan_offsets[:-1]]
            e.support[:ne] = owners[:, 0]
            d = points[edges[:, 1]]-points[edges[:, 0]]
            for side in (0, 1):
                xx, xy, yy = field.metrics[edges[:, side]].T
                roots = np.sqrt(xx*d[:, 0]**2 + 2*xy*d[:, 0]*d[:, 1] + yy*d[:, 1]**2)
                if side == 0:
                    first = roots
            hi, lo = np.maximum(first, roots), np.minimum(first, roots)
            ratio = lo/hi
            e.length[:ne] = (2/3)*hi*(1+ratio*ratio/(1+ratio))
        else:
            vertices.hint[:n] = -1
            vertices.metric[:n] = [field.sample(x)[0] for x in points]
            e.support[:ne] = -1
            e.length[:ne] = [field.length(points[a], points[b]) for a, b in edges.tolist()]
        area, _, quality = _triangle_properties(points[triangles], vertices.metric[triangles])
        t.area[:nt], t.quality[:nt] = area, quality
        self.original_area = float(area.sum())
        self.validate(check_fans=True)

    def validate(self, check_fans=False):
        """Check global invariants; CPU-intensive fan validation is independent."""
        e, t, v = self.edges, self.triangles, self.vertices
        edges, faces = e.ids(), t.ids()
        lengths = e.length[edges]
        if not np.all(np.isfinite(lengths) & (lengths > 0)):
            raise MeshValidationError('Invalid working edge metric length.')
        if not np.all((t.area[faces] > 0) & np.isfinite(t.quality[faces]) & (t.quality[faces] > 0)):
            raise MeshValidationError('Invalid working triangle orientation or metric quality.')
        owners = e.owners[edges]
        if (np.any(owners[:, 0] < 0)
                or not np.array_equal(owners[:, 1] < 0, e.frozen[edges])):
            raise MeshValidationError('Invalid working edge ownership or boundary connectivity.')
        if not np.all(t.active[owners[owners >= 0]]) or not np.all(v.active[t.nodes[faces]]):
            raise MeshValidationError('Inactive ownership or triangle vertex.')
        if not (np.all(v.active[self.protected])
                and np.array_equal(v.xy[self.protected], self.protected_points)):
            raise MeshValidationError('A permanent protected vertex moved or was removed.')
        if self.boundary_reference is not None:
            self._validate_boundary(edges)
        if abs(float(t.area[faces].sum())-self.original_area) > 1e-9*self.original_area:
            raise MeshValidationError('Physical domain area changed.')
        if check_fans:
            self._validate_fans(faces)

    def _match_boundary(self, points, edges, tags):
        try:
            return self.boundary_reference.match(points, edges, tags)
        except ValueError as error:
            raise MeshValidationError(str(error)) from error

    def _validate_boundary(self, edge_ids):
        e, v = self.edges, self.vertices
        marked = e.endpoints[edge_ids[e.frozen[edge_ids]]]
        keys = [tuple(edge) for edge in marked.tolist()]
        if set(keys) != self.boundary_segments.keys() or not np.all(v.protected[marked]):
            raise MeshValidationError('Invalid working boundary associations.')
        tags = [self.boundary_reference.segments[self.boundary_segments[key]][2] for key in keys]
        permanent, associations, ordered, markers = self._match_boundary(v.xy, marked, tags)
        if permanent != self.permanent_boundary or associations != self.boundary_segments:
            raise MeshValidationError('Working boundary associations changed unexpectedly.')
        self.boundary_edges, self.boundary_tags = ordered, markers
        self.boundary_dirty = False

    def _validate_fans(self, faces):
        # In a 2-manifold, a corner's oriented outgoing edge leads to the
        # next corner about its vertex. A single chain/cycle must visit every
        # incident face; edge-manifold tests alone miss disconnected fans.
        t, e = self.triangles, self.edges
        nodes = t.nodes[faces]
        outgoing = t.edges[faces][:, [2, 0, 1]]
        owners = e.owners[outgoing]
        across = np.where(owners[..., 0] == faces[:, None], owners[..., 1], owners[..., 0])
        incoming_owners = e.owners[t.edges[faces][:, [1, 2, 0]]]
        incoming_boundary = incoming_owners[..., 1] < 0
        flat_nodes = nodes.ravel()
        counts = np.bincount(flat_nodes, minlength=self.vertices.size)
        vertices = self.vertices.ids()
        if np.any(counts[vertices] == 0):
            raise MeshValidationError('Isolated working vertex.')
        starts = np.full(self.vertices.size, -1, dtype=np.int64)
        source_faces = np.repeat(faces, 3)
        starts[flat_nodes] = source_faces
        starts[nodes[incoming_boundary]] = np.broadcast_to(faces[:, None], nodes.shape)[incoming_boundary]
        successor = np.full((t.size, 3), -1, dtype=np.int64)
        successor[faces] = across
        current = starts.copy()
        remaining = vertices
        steps = 0
        while len(remaining):
            face = current[remaining]
            position = t.nodes[face] == remaining[:, None]
            if not np.all(position.any(axis=1)):
                raise MeshValidationError('Inconsistent triangle adjacency.')
            following = successor[face, position.argmax(axis=1)]
            steps += 1
            finished = (following < 0) | (following == starts[remaining])
            if np.any((counts[remaining] == steps) != finished):
                raise MeshValidationError('Non-manifold vertex fan or inconsistent triangle winding.')
            current[remaining] = following
            remaining = remaining[~finished]

    def vertex(self, i):
        v = self.vertices
        return tuple(v.xy[i].tolist()), tuple(v.metric[i].tolist()), int(v.hint[i]), int(v.origin[i])

    def length(self, edge):
        self.cache_reads += 1
        return float(self.edges.length[edge])

    def integration(self, edge):
        support = int(self.edges.support[edge])
        if support == -2:
            support = self.pieces[edge]
        return self.length(edge), support

    def save_integration(self, edge, integral):
        length, support = integral
        self.edges.length[edge] = length
        self.edges.center_metric[edge] = np.nan
        self.midpoints.pop(edge, None)
        if isinstance(support, tuple):
            self.pieces[edge] = support
            support = -2
        else:
            self.pieces.pop(edge, None)
        self.edges.support[edge] = support

    def neighbors(self, i):
        return {j for face in self.vertex_triangles[i] for j in self.triangles.nodes[face].tolist()
                if j != i}

    def owners(self, edge):
        a, b = self.edges.owners[edge].tolist()
        return (a, b) if b >= 0 else (a,)

    def set_vertex(self, i, vertex):
        self.vertices.xy[i], self.vertices.metric[i], self.vertices.hint[i], self.vertices.origin[i] = vertex

    def replace(self, old_ids, new, properties, changes, integrals, boundary_edits=None):
        """Commit verified connectivity and properties, retaining surviving edges."""
        t, e = self.triangles, self.edges
        detached = set()
        for face in old_ids:
            faces_edges = t.edges[face].tolist()
            for i in t.nodes[face].tolist():
                self.vertex_triangles[i].remove(face)
            for edge in faces_edges:
                a, b = e.owners[edge]
                e.owners[edge] = (b if a == face else a, -1)
                detached.add(edge)
            t.release(face)
        for i, vertex in changes.items():
            if i >= self.vertices.size or not self.vertices.active[i]:
                if self.vertices.allocate() != i:
                    raise RuntimeError('Inconsistent vertex slot allocation.')
                self.vertices.protected[i] = False
                if i == len(self.vertex_triangles):
                    self.vertex_triangles.append(set())
            self.set_vertex(i, vertex)
        for face_nodes, area, quality in zip(new, *properties):
            face = t.allocate()
            t.nodes[face], t.area[face], t.quality[face] = face_nodes, area, quality
            for i in face_nodes:
                self.vertex_triangles[i].add(face)
            a, b, c = face_nodes
            for side, key in enumerate((edge_key(b, c), edge_key(c, a), edge_key(a, b))):
                edge = self.edge_ids.get(key)
                if edge is None:
                    edge = e.allocate()
                    self.edge_ids[key] = edge
                    e.endpoints[edge] = key
                    e.owners[edge] = (-1, -1)
                    self.generation += 1
                    e.generation[edge] = self.generation
                    e.frozen[edge] = False
                index = int(e.owners[edge, 0] >= 0)
                e.owners[edge, index] = face
                t.edges[face, side] = edge
        for edge in detached:
            if e.owners[edge, 0] < 0:
                del self.edge_ids[tuple(e.endpoints[edge].tolist())]
                self.pieces.pop(edge, None)
                self.midpoints.pop(edge, None)
                e.release(edge)
        for key, integral in integrals.items():
            self.save_integration(self.edge_ids[key], integral)
        if boundary_edits is not None:
            self.boundary_dirty = True
            removed, added = boundary_edits
            for key in removed:
                del self.boundary_segments[key]
                self.boundaries.remove(key)
            for key, segment in added.items():
                self.boundary_segments[key] = segment
                self.boundaries.add(key)
                e.frozen[self.edge_ids[key]] = True
                self.vertices.protected[list(key)] = True

    def export(self):
        if self.boundary_dirty:
            self._validate_boundary(self.edges.ids())
        vertices = self.vertices.ids()
        ids = np.full(self.vertices.size, -1, dtype=np.int64)
        ids[vertices] = np.arange(len(vertices))
        return (self.vertices.xy[vertices], ids[self.triangles.nodes[self.triangles.ids()]],
                ids[self.boundary_edges], self.boundary_tags.copy())


class _CallbackMetric:
    """Compatibility for callers supplying their own three metric functions."""

    def __init__(self, at, length, midpoint):
        self.at, self.length, self.midpoint = at, length, midpoint

    def sample(self, point, hint=-1):
        return self.at(np.asarray(point))[[0, 0, 1], [0, 1, 1]], -1

    def segment(self, a, b, *unused):
        return self.length(np.asarray(a), np.asarray(b)), -1


class Remesher:
    """Validate, then commit, split/collapse/swap/relocation cavities."""

    def __init__(self, mesh, field, collapse_threshold, split_threshold, *, boundary_collapse=True):
        self.mesh, self.field = mesh, field
        self.collapse_threshold, self.split_threshold = collapse_threshold, split_threshold
        self.exact_field = isinstance(field, MetricField)
        self.boundary_collapse = boundary_collapse and mesh.boundary_reference is not None
        self.history = None
        self.tracker = None
        self.displacements = None
        self.fresh = set()
        self.rejection_reason = "other"

    def _reject(self, reason, result=None):
        if self.history is not None or self.tracker is not None:
            self.rejection_reason = reason
        return result

    def _edge_integral(self, key, changes):
        m = self.mesh
        a, b = key
        va = changes[a] if a in changes else m.vertex(a)
        vb = changes[b] if b in changes else m.vertex(b)
        x, ma, ha, ia = va
        y, mb, hb, ib = vb
        return self.field.segment(x, y, ma, mb, ha, hb, ia, ib)

    def _middle(self, edge, a, b):
        m = self.mesh
        if edge not in m.midpoints:
            x, ma, hint, _ = m.vertex(a)
            y, mb, _, _ = m.vertex(b)
            length, support = m.integration(edge)
            if self.exact_field:
                t, left, right = self.field.bisect(x, y, ma, mb, length, support)
                point = tuple(u+t*(v-u) for u, v in zip(x, y))
                if isinstance(support, tuple):
                    hint = next(piece[4] for piece in support if t <= piece[0])
                else:
                    hint = support
                children = (length*0.5, left), (length*0.5, right)
            else:
                point = tuple(self.field.midpoint(np.asarray(x), np.asarray(y)))
                children = None
            packed, triangle = self.field.sample(point, hint)
            m.midpoints[edge] = (point, packed, triangle, -1), children
        return m.midpoints[edge]

    def _reference(self, old_ids, guard=False):
        m = self.mesh
        ids = list(old_ids)
        t = m.triangles
        before = float(t.quality[ids].min())
        area = float(t.area[ids].sum())
        limit = None
        if guard:
            edges = t.edges[ids]
            m.cache_reads += edges.size
            limit = max(self.split_threshold, m.edges.length[edges].max())*(1+QUALITY_GAIN)
        return before, area, limit

    def _geometry_stencil(self, connectivity, changes):
        vertices = self.mesh.vertices
        return {i: (*vertices.xy[i].tolist(), *vertices.metric[i].tolist())
                for i in {i for face in connectivity for i in face} if i not in changes}

    def _candidate_geometry(self, connectivity, stencil, changes, reference, improve):
        before, area, _ = reference
        cutoff = before+QUALITY_GAIN if improve else min(LOCAL_QUALITY, before)-QUALITY_GAIN
        geometry = stencil | {i: (*point, *metric) for i, (point, metric, _, _) in changes.items()}
        areas, qualities = [], []
        # Cavities contain only a handful of faces. Scalar evaluation permits
        # early rejection without constructing temporary NumPy arrays.
        for a, b, c in connectivity:
            ax, ay, am, an, ap = geometry[a]
            bx, by, bm, bn, bp = geometry[b]
            cx, cy, cm, cn, cp = geometry[c]
            ux, uy = bx-ax, by-ay
            vx, vy = cx-bx, cy-by
            wx, wy = ax-cx, ay-cy
            signed = uy*wx-ux*wy
            u2, v2, w2 = ux*ux+uy*uy, vx*vx+vy*vy, wx*wx+wy*wy
            if signed <= GEOMETRY_RTOL*max(u2, v2, w2):
                return self._reject("geometry")
            xx, xy, yy = (am+bm+cm)/3, (an+bn+cn)/3, (ap+bp+cp)/3
            den = (xx*(ux*ux+vx*vx+wx*wx) + 2*xy*(ux*uy+vx*vy+wx*wy)
                   + yy*(uy*uy+vy*vy+wy*wy))
            determinant = xx*yy-xy*xy
            if determinant <= 0 or den <= 0:
                return self._reject("other")
            quality = QUALITY_FACTOR*signed*sqrt(determinant)/den
            if not isfinite(quality) or quality < cutoff or (improve and quality == cutoff):
                return self._reject("quality")
            areas.append(signed)
            qualities.append(quality)
        if abs(sum(areas)-area) > 1e-9*area:
            return self._reject("geometry")
        return areas, qualities

    @staticmethod
    def _cavity_edges(triangles):
        # Record both signed incidence and use count. Equal directed cavity
        # boundaries and strictly positive triangles preserve the embedding.
        edges = {}
        for a, b, c in triangles:
            for u, v in ((a, b), (b, c), (c, a)):
                key = edge_key(u, v)
                count, balance = edges.get(key, (0, 0))
                edges[key] = count+1, balance+(1 if u < v else -1)
        return edges

    def _boundary_span(self, keys, perimeter, segment, changes):
        """Check one directed, contiguous subchain of a baseline segment."""
        reference = self.mesh.boundary_reference
        intervals, directions = [], set()
        for key in keys:
            a, b = key
            s, t = (reference.parameter(segment, changes[i][0] if i in changes
                                        else self.mesh.vertices.xy[i]) for i in (a, b))
            balance = perimeter.get(key, 0)
            if s is None or t is None or s == t or abs(balance) != 1:
                return None
            intervals.append((min(s, t), max(s, t)))
            directions.add(balance if s < t else -balance)
        intervals.sort()
        if len(directions) != 1 or any(left[1] != right[0]
                                       for left, right in zip(intervals, intervals[1:])):
            return None
        return intervals[0][0], intervals[-1][1], directions.pop()

    def _candidate_topology(self, old_ids, new, changes, boundary_edits):
        m = self.mesh
        if not new or len({tuple(sorted(t)) for t in new}) != len(new):
            return None
        old_edges = self._cavity_edges(m.triangles.nodes[list(old_ids)].tolist())
        new_edges = self._cavity_edges(new)
        old_perimeter = {e: balance for e, (_, balance) in old_edges.items() if balance}
        new_perimeter = {e: balance for e, (_, balance) in new_edges.items() if balance}
        if boundary_edits is not None:
            removed, added = boundary_edits
            segment = next(iter(added.values()))
            if (any(m.boundary_segments.get(key) != segment for key in removed)
                    or any(key in m.boundary_segments for key in added)):
                return None
            old_span = self._boundary_span(removed, old_perimeter, segment, {})
            new_span = self._boundary_span(added, new_perimeter, segment, changes)
            if old_span is None or old_span != new_span:
                return None
            for key in removed:
                if key in new_edges:
                    return None
                del old_perimeter[key]
            for key in added:
                if new_edges[key][0] != 1:
                    return None
                del new_perimeter[key]
        if old_perimeter != new_perimeter:
            return None
        for e, (count, _) in new_edges.items():
            edge = m.edge_ids.get(e)
            current = len(m.owners(edge)) if edge is not None else 0
            if current - old_edges.get(e, (0, 0))[0]+count > 2:
                return None
        return new_edges

    def _candidate_integrals(self, keys, changes, limit, seeded):
        m = self.mesh
        integrals = {}
        try:
            for key in keys:
                if key in seeded:
                    integral = seeded[key]
                elif key in m.edge_ids and key[0] not in changes and key[1] not in changes:
                    continue
                else:
                    integral = self._edge_integral(key, changes)
                if not isfinite(integral[0]) or integral[0] <= 0:
                    return self._reject("other")
                if limit is not None and integral[0] > limit:
                    return self._reject("length")
                integrals[key] = integral
        except ValueError:
            return self._reject("support")
        except FloatingPointError:
            return self._reject("other")
        return integrals

    def _replace(self, old, new, changes, *, improve=False, guard=False, seeded=None, diagonal=None,
                 boundary_edits=None):
        reference = self._reference(old, guard)
        if not new:
            return self._reject("topology", False)
        stencil = self._geometry_stencil(new, changes)
        properties = self._candidate_geometry(new, stencil, changes, reference, improve)
        if properties is None:
            return False
        keys = self._candidate_topology(old, new, changes, boundary_edits)
        if keys is None:
            return self._reject("topology", False)
        integrals = self._candidate_integrals(keys, changes, reference[2], seeded or {})
        if integrals is None:
            return False
        if guard and boundary_edits is not None:
            # Reject a merge that would immediately qualify for boundary splitting.
            for key in boundary_edits[1]:
                length = integrals[key][0] if key in integrals else self.mesh.length(self.mesh.edge_ids[key])
                if length > self.split_threshold:
                    return self._reject("length", False)
        if diagonal is not None:
            old_edge, new_edge = diagonal
            old_length = self.mesh.length(old_edge)

            def violation(length):
                return max(self.collapse_threshold-length, length-self.split_threshold, 0.)

            if violation(integrals[new_edge][0]) > violation(old_length)+QUALITY_GAIN:
                return self._reject("length", False)
        self.mesh.replace(old, new, properties, changes, integrals, boundary_edits)
        return True

    def split(self, edge):
        m = self.mesh
        boundary = m.edges.frozen[edge]
        if boundary and m.boundary_reference is None:
            return self._reject("boundary")
        a, b = m.edges.endpoints[edge].tolist()
        owners = sorted(m.owners(edge))
        vertex = m.vertices.next_id()
        try:
            middle, children = self._middle(edge, a, b)
        except ValueError:
            if not boundary:
                raise
            return self._reject("support")
        new = []
        for face in owners:
            t = m.triangles.nodes[face].tolist()
            position = t.index(a)
            if t[(position+1) % 3] != b:
                t = [b, a, t[(position+1) % 3]]
            else:
                t = [a, b, t[(position+2) % 3]]
            u, v, w = t
            new.extend(((u, vertex, w), (vertex, v, w)))
        seeded = {}
        if children is not None:
            for (u, v), (length, support) in zip(((a, vertex), (vertex, b)), children):
                if u > v and isinstance(support, tuple):
                    support = self.field._reverse(support)
                seeded[edge_key(u, v)] = length, support
        edits = None
        if boundary:
            segment = m.boundary_segments[(a, b)]
            edits = ({(a, b)}, {edge_key(a, vertex): segment, edge_key(vertex, b): segment})
        return vertex if self._replace(owners, new, {vertex: middle}, seeded=seeded,
                                       boundary_edits=edits) else None

    def collapse_kind(self, edge):
        """Identify the scheduled operation from live boundary ownership."""
        m = self.mesh
        if m.edges.frozen[edge]:
            return "boundary_collapse"
        a, b = m.edges.endpoints[edge]
        return "interior_to_boundary" if m.vertices.protected[a] != m.vertices.protected[b] else "collapse"

    def _collapse_to(self, keep, remove, patch, owners, changes, boundary_edits=None):
        m = self.mesh
        new = [tuple(keep if i == remove else i for i in m.triangles.nodes[face].tolist())
               for face in sorted(patch-owners)]
        if not self._replace(sorted(patch), new, changes, guard=True, boundary_edits=boundary_edits):
            return False
        m.vertices.release(remove)
        return True

    def collapse(self, edge, fresh):
        m = self.mesh
        a, b = m.edges.endpoints[edge].tolist()
        protected_a, protected_b = m.vertices.protected[a], m.vertices.protected[b]
        boundary = m.edges.frozen[edge]
        if (protected_a or protected_b) and (not self.boundary_collapse
                                             or (protected_a and protected_b and not boundary)):
            return self._reject("boundary", False)
        if boundary and a in m.permanent_boundary and b in m.permanent_boundary:
            return self._reject("boundary", False)
        if a in fresh or b in fresh:
            return self._reject("other", False)
        owners = set(m.owners(edge))
        opposite = {i for face in owners for i in m.triangles.nodes[face].tolist()
                    if i != a and i != b}
        if m.neighbors(a) & m.neighbors(b) != opposite:
            return self._reject("topology", False)
        patch = m.vertex_triangles[a] | m.vertex_triangles[b]
        if boundary:
            segment = m.boundary_segments[(a, b)]
            self._reject("boundary")
            for keep, remove in ((a, b), (b, a)):
                if remove in m.permanent_boundary:
                    continue
                for neighbor in m.neighbors(remove) - {keep}:
                    key = edge_key(remove, neighbor)
                    if m.boundary_segments.get(key) == segment:
                        edits = ({(a, b), key}, {edge_key(keep, neighbor): segment})
                        if self._collapse_to(keep, remove, patch, owners, {}, edits):
                            return True
                        break
            return False
        if protected_a or protected_b:
            keep, remove = (a, b) if protected_a else (b, a)
            if not any(edge_key(keep, neighbor) in m.boundary_segments for neighbor in m.neighbors(keep)):
                return self._reject("boundary", False)
            return self._collapse_to(keep, remove, patch, owners, {})
        middle, _ = self._middle(edge, a, b)
        return self._collapse_to(a, b, patch, owners, {a: middle})

    def swap(self, edge):
        m = self.mesh
        if m.edges.frozen[edge]:
            return self._reject("boundary", False)
        a, b = m.edges.endpoints[edge].tolist()
        owners = sorted(m.owners(edge))
        t = m.triangles.nodes[owners[0]].tolist()
        u = m.triangles.nodes[owners[1]].tolist()
        c = next(i for i in t if i != a and i != b)
        d = next(i for i in u if i != a and i != b)
        diagonal = edge_key(c, d)
        if c == d or diagonal in m.edge_ids:
            return self._reject("topology", False)
        if t[(t.index(a)+1) % 3] != b:
            c, d = d, c
        # Positive orientation of both new triangles verifies convexity.
        new = [(c, d, b), (d, c, a)]
        return self._replace(owners, new, {}, improve=True, diagonal=(edge, diagonal))

    def _center_metric(self, edge, i, j):
        m = self.mesh
        stored = m.edges.center_metric[edge]
        if np.isnan(stored[0]):
            if self.exact_field:
                _, support = m.integration(edge)
                if isinstance(support, int):
                    stored[:] = 0.5*(m.vertices.metric[i]+m.vertices.metric[j])
                    return stored
                hint = next(piece[4] for piece in support if piece[0] >= 0.5)
            else:
                hint = -1
            stored[:] = self.field.sample(0.5*(m.vertices.xy[i]+m.vertices.xy[j]), hint)[0]
        return stored

    def relocate(self, i):
        m = self.mesh
        if m.vertices.protected[i]:
            return self._reject("boundary", False)
        neighbors = sorted(m.neighbors(i))
        keys = [edge_key(i, j) for j in neighbors]
        v, t = m.vertices, m.triangles
        x, y = v.xy[i].tolist()
        xx = xy = yy = bx = by = 0.
        for key, j in zip(keys, neighbors):
            mxx, mxy, myy = self._center_metric(m.edge_ids[key], i, j).tolist()
            u, w = v.xy[j].tolist()
            # Solve for the displacement to avoid cancellation of large offsets.
            u, w = u-x, w-y
            xx, xy, yy = xx+mxx, xy+mxy, yy+myy
            bx, by = bx+mxx*u+mxy*w, by+mxy*u+myy*w
        determinant = xx*yy-xy*xy
        dx, dy = (yy*bx-xy*by)/determinant, (xx*by-xy*bx)/determinant

        owners = sorted(m.vertex_triangles[i])
        connectivity = t.nodes[owners].tolist()
        stencil = self._geometry_stencil(connectivity, (i,))
        reference = self._reference(owners, guard=True)
        hint = int(v.hint[i])
        for k in range(6):
            step = 0.5**k
            point = (x+step*dx, y+step*dy)
            try:
                packed, triangle = self.field.sample(point, hint)
            except ValueError:
                self._reject("support")
                continue
            changes = {i: (point, packed, triangle, -1)}
            properties = self._candidate_geometry(connectivity, stencil, changes, reference, True)
            if properties is None:
                continue
            integrals = self._candidate_integrals(keys, changes, reference[2], {})
            if integrals is None:
                continue
            old_metric = None
            if self.displacements is not None and i not in self.fresh:
                old_metric = v.metric[i].tolist()
            m.set_vertex(i, changes[i])
            t.area[owners], t.quality[owners] = properties
            for key, integral in integrals.items():
                m.save_integration(m.edge_ids[key], integral)
            if old_metric is not None:
                displacement = _quadratic(old_metric, point[0]-x, point[1]-y)
                self.displacements.append(sqrt(max(displacement, 0.)))
            return True
        return False


def _relocate_boundary(r, i, marked_neighbors):
    """Equilibrate the two marked edges without changing the polygon or fan."""
    m, field = r.mesh, r.field
    if m.boundary_reference is None or i in m.permanent_boundary:
        return r._reject("boundary")
    if len(marked_neighbors) != 2:
        return r._reject("topology")
    v, t, baseline = m.vertices, m.triangles, m.boundary_reference
    left, right = marked_neighbors
    marked_keys = edge_key(left, i), edge_key(i, right)
    segment = m.boundary_segments.get(marked_keys[0])
    if segment is None or segment != m.boundary_segments.get(marked_keys[1]):
        return r._reject("boundary")
    a, b, _ = baseline.segments[segment]
    old_point = v.xy[i].tolist()
    old_t = baseline.parameter(segment, old_point)
    neighbor_t = [baseline.parameter(segment, v.xy[j]) for j in (left, right)]
    if old_t is None or any(value is None for value in neighbor_t):
        return r._reject("geometry")
    low_t, high_t = sorted(neighbor_t)
    try:
        target_t = baseline.parameter(segment, field.midpoint(v.xy[left], v.xy[right]))
    except ValueError:
        return r._reject("support")
    if target_t is None or not low_t + WALK_TOL < target_t < high_t - WALK_TOL:
        return r._reject("geometry")
    if abs(target_t-old_t) <= WALK_TOL:
        return r._reject("length")

    low, high = log(r.collapse_threshold), log(r.split_threshold)

    def imbalance_and_violations(lengths):
        first, second = map(log, lengths)
        return abs(first-second), tuple(max(low-length, length-high, 0.)
                                        for length in (first, second))

    old_balance, old_defects = imbalance_and_violations(
        [m.length(m.edge_ids[key]) for key in marked_keys])
    keys = [edge_key(i, j) for j in sorted(m.neighbors(i))]
    owners = sorted(m.vertex_triangles[i])
    connectivity = t.nodes[owners].tolist()
    stencil = r._geometry_stencil(connectivity, (i,))
    reference = r._reference(owners, guard=True)
    old_metric = v.metric[i].tolist()
    for k in range(6):
        parameter = old_t + 0.5**k * (target_t-old_t)
        point = tuple(x+parameter*(y-x) for x, y in zip(a, b))
        actual_t = baseline.parameter(segment, point)
        if actual_t is None or not low_t + WALK_TOL < actual_t < high_t - WALK_TOL:
            r._reject("geometry")
            continue
        try:
            packed, triangle = field.sample(point, int(v.hint[i]))
        except ValueError:
            r._reject("support")
            continue
        changes = {i: (point, packed, triangle, -1)}
        properties = r._candidate_geometry(connectivity, stencil, changes, reference, True)
        if properties is None:
            continue
        integrals = r._candidate_integrals(keys, changes, reference[2], {})
        if integrals is None:
            continue
        balance, defects = imbalance_and_violations([integrals[key][0] for key in marked_keys])
        if (balance + WALK_TOL >= old_balance or max(defects) > max(old_defects) + WALK_TOL
                or defects.count(0.) < old_defects.count(0.)):
            r._reject("length")
            continue
        m.set_vertex(i, changes[i])
        t.area[owners], t.quality[owners] = properties
        for key, integral in integrals.items():
            m.save_integration(m.edge_ids[key], integral)
        dx, dy = (new-old for new, old in zip(point, old_point))
        displacement = sqrt(max(_quadratic(old_metric, dx, dy), 0.))
        if r.displacements is not None and i not in r.fresh:
            r.displacements.append(displacement)
        conformity_gain = defects.count(0.) - old_defects.count(0.)
        return displacement, conformity_gain, min(properties[1])-reference[0]
    return None


class MeshAdaptation:
    """One adaptation call and its externally visible convergence diagnostics."""

    def __init__(self, mesh, remesher):
        self.mesh, self.remesher = mesh, remesher

    def statistics(self):
        m, r = self.mesh, self.remesher
        quality = m.triangles.quality[m.triangles.ids()]
        lengths = m.edges.length[m.edges.ids()]
        m.cache_reads += len(lengths)
        return (int(np.count_nonzero(lengths < r.collapse_threshold)),
                int(np.count_nonzero(lengths > r.split_threshold)),
                float(quality.min()), float(np.median(quality)),
                float(np.sqrt(np.mean((lengths-1)**2))))

    def run(self, max_iterations, diagnostics, *, history=None, started=None, convergence=None,
            interior_convergence=True, boundary_relocation=False):
        m, r = self.mesh, self.remesher
        e, v = m.edges, m.vertices
        tracker = None
        if m.boundary_reference is not None:
            from remeshing_convergence import ConvergenceTracker

            tracker = ConvergenceTracker(m, r, FINAL_QUALITY, convergence,
                                         interior_convergence=interior_convergence)
            r.tracker = tracker
        totals = dict(split_count=0, collapse_count=0, swap_count=0, relocation_count=0)
        boundary_totals = dict(boundary_split_count=0, boundary_collapse_count=0,
                               interior_to_boundary_count=0, boundary_relocation_count=0,
                               boundary_relocation_seconds=0.)
        status = 'iteration_limit'
        short, long, qmin, qmed, error = self.statistics()
        print(f'Initial: nodes={len(v)}, short={short}, long={long}, Qmedian={qmed:.4f}', flush=True)
        if tracker is not None:
            tracker.observe(0, qmin, (0, 0, 0, 0), ())
            if tracker.last["infeasible_baseline_segments"]:
                print(f'Strict convergence is infeasible on '
                      f'{tracker.last["infeasible_baseline_segments"]} baseline segments.', flush=True)
        if history is not None:
            elapsed = perf_counter()-started
            history.start(m)
            history.record(m, r, 0, elapsed, "initial")
        for iteration in range(1, max_iterations+1):
            fresh = set()
            n_split = n_collapse = n_swap = n_move = 0
            active_history = history if history is not None and history.active else None
            r.history = active_history
            r.fresh = fresh
            if active_history is not None:
                from remeshing_populations import OperationPopulations

                populations = OperationPopulations(m)
                pass_started = perf_counter()
                active_history.begin_pass()
                r.displacements = active_history.displacements
            else:
                r.displacements = [] if tracker is not None else None
            if tracker is not None:
                tracker.rejected.clear()

            ids = e.ids()
            split_mask = e.length[ids] > r.split_threshold
            if m.boundary_reference is None:
                split_mask &= ~e.frozen[ids]
            eligible = ids[split_mask]
            if active_history is not None:
                active_history.eligible["split"] = len(eligible)
                if m.boundary_reference is None:
                    active_history.blocked["split"] = int(np.count_nonzero(
                        (e.length[ids] > r.split_threshold) & e.frozen[ids]))
            eligible = eligible[np.argsort(-e.length[eligible], kind='stable')]
            for edge, generation in zip(eligible.tolist(), e.generation[eligible].tolist()):
                if e.active[edge] and e.generation[edge] == generation and e.length[edge] > r.split_threshold:
                    boundary_split = bool(e.frozen[edge])
                    population = populations.population("split", edge) if active_history is not None else None
                    vertex = r.split(edge)
                    if active_history is not None:
                        active_history.attempt("split", vertex is not None, r.rejection_reason, population)
                        if boundary_split and vertex is not None:
                            populations.split(vertex)
                        if boundary_split:
                            active_history.attempt("boundary_split", vertex is not None, r.rejection_reason)
                    if tracker is not None and vertex is None:
                        tracker.reject(edge)
                    if vertex is not None:
                        fresh.add(vertex)
                        n_split += 1
                        if boundary_split:
                            boundary_totals["boundary_split_count"] += 1

            ids = e.ids()
            # An edge ID can be reused during any topology phase. Snapshot
            # its generation as well as its slot and recheck before editing.
            protected_endpoints = v.protected[e.endpoints[ids]]
            blocked = protected_endpoints.any(axis=1)
            if r.boundary_collapse:
                blocked = protected_endpoints.all(axis=1) & ~e.frozen[ids]
            eligible = ids[~blocked]
            if active_history is not None:
                active_history.eligible["collapse"] = int(np.count_nonzero(
                    e.length[eligible] < r.collapse_threshold))
                active_history.blocked["collapse"] = int(np.count_nonzero(
                    (e.length[ids] < r.collapse_threshold) & blocked))
            eligible = eligible[np.argsort(e.length[eligible], kind='stable')]
            for edge, generation in zip(eligible.tolist(), e.generation[eligible].tolist()):
                if e.active[edge] and e.generation[edge] == generation and e.length[edge] < r.collapse_threshold:
                    kind = r.collapse_kind(edge) if r.boundary_collapse else "collapse"
                    population = populations.population("collapse", edge) if active_history is not None else None
                    endpoints = e.endpoints[edge].tolist() if active_history is not None else None
                    accepted = r.collapse(edge, fresh)
                    n_collapse += accepted
                    if active_history is not None:
                        active_history.attempt("collapse", accepted, r.rejection_reason, population)
                        if accepted:
                            populations.collapse(endpoints)
                        if kind != "collapse":
                            active_history.attempt(kind, accepted, r.rejection_reason)
                    if kind != "collapse":
                        boundary_totals[kind + "_count"] += accepted
                    if tracker is not None and not accepted:
                        tracker.reject(edge)

            ids = e.ids()
            eligible = ids[~e.frozen[ids]]
            if active_history is not None:
                active_history.eligible["swap"] = len(eligible)
                active_history.blocked["swap"] = len(ids)-len(eligible)
            a, b = e.endpoints[eligible].T
            eligible = eligible[np.lexsort((b, a))]
            for edge, generation in zip(eligible.tolist(), e.generation[eligible].tolist()):
                if e.active[edge] and e.generation[edge] == generation:
                    population = populations.population("swap", edge) if active_history is not None else None
                    accepted = r.swap(edge)
                    n_swap += accepted
                    if active_history is not None:
                        active_history.attempt("swap", accepted, r.rejection_reason, population)

            ids = v.ids()
            free = ids[~v.protected[ids]]
            if active_history is not None:
                active_history.eligible["relocation"] = len(free)
                active_history.blocked["relocation"] = len(ids)-len(free)
            for vertex in free.tolist():
                population = populations.population("relocation", vertex) if active_history is not None else None
                accepted = r.relocate(vertex)
                n_move += accepted
                if active_history is not None:
                    active_history.attempt("relocation", accepted, r.rejection_reason, population)

            if boundary_relocation and m.boundary_reference is not None:
                boundary_started = perf_counter()
                marked_neighbors = {}
                for a, b in m.boundary_segments:
                    if a not in m.permanent_boundary:
                        marked_neighbors.setdefault(a, []).append(b)
                    if b not in m.permanent_boundary:
                        marked_neighbors.setdefault(b, []).append(a)
                for vertex in sorted(marked_neighbors):
                    changes = _relocate_boundary(r, vertex, marked_neighbors[vertex])
                    accepted_boundary = changes is not None
                    n_move += accepted_boundary
                    boundary_totals["boundary_relocation_count"] += accepted_boundary
                    if active_history is not None:
                        active_history.eligible["relocation"] += 1
                        active_history.blocked["relocation"] -= 1
                        active_history.attempt("relocation", accepted_boundary, r.rejection_reason,
                                               "boundary_influenced")
                        active_history.attempt("boundary_relocation", accepted_boundary, r.rejection_reason)
                        if accepted_boundary:
                            active_history.boundary_relocation_changes.append(changes)
                boundary_seconds = perf_counter()-boundary_started
                boundary_totals["boundary_relocation_seconds"] += boundary_seconds
                if active_history is not None:
                    active_history.boundary_relocation_seconds = boundary_seconds

            m.validate()
            short, long, qmin, qmed, error = self.statistics()
            totals['split_count'] += n_split
            totals['collapse_count'] += n_collapse
            totals['swap_count'] += n_swap
            totals['relocation_count'] += n_move
            accepted = (n_split, n_collapse, n_swap, n_move)
            if tracker is not None:
                tracker.observe(iteration, qmin, accepted, r.displacements)
            print(f'Pass {iteration}: nodes={len(v)}, split={n_split}, collapse={n_collapse}, '
                  f'swap={n_swap}, move={n_move}, short={short}, long={long}, Qmin={qmin:.4f}, '
                  f'Qmedian={qmed:.4f}, edge_RMS={error:.4f}', flush=True)
            if short == 0 and long == 0 and qmin >= FINAL_QUALITY:
                status = 'strict_convergence' if convergence is not None else 'converged'
            elif tracker is not None and convergence is not None:
                status = tracker.termination() or 'iteration_limit'
            elif sum(accepted) == 0:
                status = 'stationary'
            if active_history is not None:
                pass_status = "running" if status == "iteration_limit" and iteration < max_iterations else status
                active_history.record(m, r, iteration, perf_counter()-pass_started, pass_status,
                                      accepted)
            if status != 'iteration_limit':
                break

        r.history = None
        m.validate(check_fans=True)
        points, triangles, edges, tags = m.export()
        coords = points[triangles]
        u, v, w = coords[:, 1]-coords[:, 0], coords[:, 2]-coords[:, 1], coords[:, 0]-coords[:, 2]
        physical_quality = (QUALITY_FACTOR*m.triangles.area[m.triangles.ids()]
                            / np.sum(u*u+v*v+w*w, axis=1))
        ids = e.ids()
        frozen = e.length[ids[e.frozen[ids]]] if m.boundary_reference is None else np.empty(0)
        frozen_violations = int(np.count_nonzero((frozen < r.collapse_threshold)
                                                | (frozen > r.split_threshold)))
        print(f'Physical quality: min={physical_quality.min():.6g}, '
              f'median={np.median(physical_quality):.6g}\n'
              f'Frozen boundary edges outside metric thresholds: {frozen_violations}\n'
              f'Remeshing status: {status}', flush=True)
        if diagnostics is not None:
            diagnostics.update(totals)
            diagnostics.update(
                metric_quality_min=qmin, metric_quality_median=qmed,
                physical_quality_min=float(physical_quality.min()),
                physical_quality_median=float(np.median(physical_quality)),
                metric_edge_rms=error, short_edge_count=short, long_edge_count=long,
                frozen_boundary_violations=frozen_violations,
            )
            if tracker is not None:
                diagnostics.update(tracker.last)
                diagnostics.update(boundary_totals)
        r.tracker = None
        r.displacements = None
        return points, triangles, edges, tags, status


def adapt_mesh(
    source_points,
    source_triangles,
    boundary_edges,
    boundary_tags,
    boundary_nodes,
    metric_at,
    metric_length,
    metric_midpoint,
    collapse_threshold,
    split_threshold,
    max_iterations,
    diagnostics=None,
    *,
    history=None,
    boundary_reference=None,
    boundary_collapse=True,
    convergence=None,
    interior_convergence=True,
    boundary_relocation=False
):
    """Perform the prescribed remeshing passes with fixed source metrics."""
    started = perf_counter() if history is not None else None
    field = getattr(metric_at, '__self__', None)
    if (not isinstance(field, MetricField) or metric_length != field.length
            or metric_midpoint != field.midpoint
            or not np.array_equal(source_points, field.points)
            or not np.array_equal(source_triangles, field.triangles)):
        field = _CallbackMetric(metric_at, metric_length, metric_midpoint)
    mesh = Mesh(source_points, source_triangles, boundary_edges, boundary_tags, boundary_nodes, field,
                boundary_reference=boundary_reference)
    remesher = Remesher(mesh, field, collapse_threshold, split_threshold,
                        boundary_collapse=boundary_collapse)
    adaptation = MeshAdaptation(mesh, remesher)
    if history is None and convergence is None and not boundary_relocation:
        return adaptation.run(max_iterations, diagnostics)
    return adaptation.run(max_iterations, diagnostics, history=history, started=started, convergence=convergence,
                          interior_convergence=interior_convergence, boundary_relocation=boundary_relocation)


# ============================================================
# 8. SU2 EXPORT
# ============================================================

def write_su2(
    output_path,
    points,
    triangles,
    boundary_edges,
    boundary_tags
):
    """
    Write native SU2 ASCII connectivity and marker groups
    directly.

    No Gmsh recompilation or external mesh generator is
    required.
    """

    output_path = Path(output_path)

    if output_path.suffix.lower() != '.su2':
        raise ValueError(
            'Output must have a .su2 extension.'
        )

    with output_path.open(
        'w',
        encoding='utf-8'
    ) as f:

        # ----------------------------------------------------
        # Spatial dimension and volume element connectivity
        # ----------------------------------------------------

        f.write(
            f'NDIME= 2\n'
            f'NELEM= {len(triangles)}\n'
        )

        for T, (i, j, l) in enumerate(triangles):

            f.write(
                f'5 {i} {j} {l} {T}\n'
            )

        # ----------------------------------------------------
        # Vertex coordinates
        # ----------------------------------------------------

        f.write(
            f'NPOIN= {len(points)}\n'
        )

        for i, (x, y) in enumerate(points):

            f.write(
                f'{x:.17g} {y:.17g} {i}\n'
            )

        # ----------------------------------------------------
        # Boundary marker definitions
        # ----------------------------------------------------

        tags = list(
            dict.fromkeys(boundary_tags)
        )

        f.write(
            f'NMARK= {len(tags)}\n'
        )

        for tag in tags:

            edges = boundary_edges[
                boundary_tags == tag
            ]

            f.write(
                f'MARKER_TAG= {tag}\n'
                f'MARKER_ELEMS= {len(edges)}\n'
            )

            for a, b in edges:

                f.write(
                    f'3 {a} {b}\n'
                )


# ============================================================
# 9. MAIN PROGRAM
# ============================================================

def mesh_adaptation(
    input_path,
    target_nodes,
    epsilon,
    p,
    h_min,
    h_max,
    max_aspect_ratio,
    collapse_threshold,
    split_threshold,
    max_iterations,
    output_path='adapted_mesh.su2',
    *,
    diagnostics=None,
    history_path=None,
    save_distributions=True,
    stage="standalone",
    cycle=1,
    subiteration=1,
    on_remeshing=None,
    boundary_reference=None,
    boundary_collapse=True,
    convergence=None,
    interior_convergence=True,
    boundary_relocation=False
):
    """
    Construct the optimal bounded metric and adapt the mesh.

    Parameters
    ----------
    input_path : str or Path
        NPZ file containing the original mesh and scalar field.

    target_nodes : int
        Indicative number of vertices used to calculate the
        target metric complexity.

    epsilon : float
        Strictly positive Hessian curvature floor.

    p : int
        Exponent of the Lebesgue Lp norm.

    h_min : float
        Minimum prescribed physical metric size.

    h_max : float
        Maximum prescribed physical metric size.

    max_aspect_ratio : float
        Maximum ratio between the principal metric sizes.

    collapse_threshold : float
        Metric length below which an edge can be contracted.

    split_threshold : float
        Metric length above which an edge can be subdivided.

    max_iterations : int
        Maximum number of remeshing passes.

    output_path : str or Path
        Destination SU2 mesh file.

    Returns
    -------
    status : str
        converged, stationary or iteration_limit.

    Notes
    -----
    The optional diagnostics dictionary receives already computed statistics.
    The return value and mathematical procedure are unchanged.
    """

    # --------------------------------------------------------
    # 9.1. Validate adaptation parameters
    # --------------------------------------------------------

    if (
        not isinstance(target_nodes, (int, np.integer))
        or target_nodes <= 0
        or not isinstance(p, (int, np.integer))
        or p <= 0
        or not isinstance(max_iterations, (int, np.integer))
        or max_iterations <= 0
    ):
        raise ValueError(
            'target_nodes, p and max_iterations '
            'must be positive integers.'
        )

    if not np.isfinite([
        epsilon,
        h_min,
        h_max,
        max_aspect_ratio,
        collapse_threshold,
        split_threshold
    ]).all():

        raise ValueError(
            'Non-finite adaptation parameter.'
        )

    if not (
        epsilon > 0
        and 0 < h_min <= h_max
        and max_aspect_ratio >= 1
        and 0 < collapse_threshold < 1 < split_threshold
    ):
        raise ValueError(
            'Invalid metric or remeshing parameters.'
        )

    if Path(input_path).resolve() == Path(output_path).resolve():
        raise ValueError(
            'Output would overwrite input.'
        )

    # --------------------------------------------------------
    # 9.2. Load the source mesh and scalar field
    # --------------------------------------------------------

    (
        points,
        triangles,
        scalar,
        edges,
        tags,
        protected,
        field
    ) = load_input(input_path)

    # --------------------------------------------------------
    # 9.3. Compute the source triangle geometry
    # --------------------------------------------------------

    B, areas = triangle_geometry(
        points,
        triangles
    )

    area_sums = sum(np.bincount(triangles[:, side], weights=areas, minlength=len(points))
                    for side in range(3))

    if np.any(area_sums <= 0):
        raise ValueError(
            'Isolated source vertex.'
        )

    # Lumped nodal areas:
    #
    # A_i = (1/3) * sum_{T containing i} |T|

    A = area_sums / 3.0

    # --------------------------------------------------------
    # 9.4. Double P1 Hessian reconstruction
    # --------------------------------------------------------

    H = recover_hessian(
        triangles,
        scalar,
        B,
        None,
        areas,
        area_sums
    )

    # --------------------------------------------------------
    # 9.5. Regularised curvature tensors
    # --------------------------------------------------------

    K, det_K = regularised_curvature(
        H,
        epsilon
    )

    # Release intermediate arrays that are no longer
    # required after the curvature reconstruction.

    del H, scalar, B, areas, area_sums

    # --------------------------------------------------------
    # 9.6. Analytical optimal metric
    # --------------------------------------------------------

    M_star, C_star, s_star = optimal_metric(
        A,
        K,
        det_K,
        target_nodes,
        p
    )

    del K, det_K

    C_optimal = complexity(
        A,
        M_star
    )

    # --------------------------------------------------------
    # 9.7. Metric bounding and complexity restoration
    # --------------------------------------------------------

    M_b, beta = bounded_metric(
        M_star,
        A,
        C_star,
        h_min,
        h_max,
        max_aspect_ratio
    )

    del M_star

    C_bounded = complexity(
        A,
        M_b
    )

    if diagnostics is not None:
        diagnostics.update(
            bounded_metric_complexity=C_bounded,
            complexity_relative_error=abs(C_bounded-C_star)/C_star,
        )

    # Verify that both the analytical optimal metric
    # and the bounded metric respect the target complexity.

    if (
        abs(C_optimal-C_star)/C_star > 1e-8
        or abs(C_bounded-C_star)/C_star > 1e-8
    ):
        raise RuntimeError(
            'Metric complexity verification failed.'
        )

    print(
        f'Field: {field}\n'
        f'Target complexity: {C_star:.12g}\n'
        f'Optimal complexity: {C_optimal:.12g}\n'
        f'Bounded complexity: {C_bounded:.12g}\n'
        f's_star: {s_star:.6g}, '
        f'beta: {beta:.6g}',
        flush=True
    )

    # --------------------------------------------------------
    # 9.8. Construct the immutable source metric field
    # --------------------------------------------------------

    (
        metric_at,
        metric_length,
        metric_midpoint
    ) = build_metric_field(
        points,
        triangles,
        M_b
    )

    # --------------------------------------------------------
    # 9.9. Anisotropic remeshing
    # --------------------------------------------------------

    history_options = {}
    if boundary_reference is not None:
        history_options.update(boundary_reference=boundary_reference, boundary_collapse=boundary_collapse,
                               convergence=convergence, interior_convergence=interior_convergence,
                               boundary_relocation=boundary_relocation)
    if history_path is not None:
        from remeshing_history import RemeshingHistory

        history_options["history"] = RemeshingHistory(
            history_path, Path(output_path).with_name("remeshing_distributions.json") if save_distributions else None,
            stage=stage, cycle=cycle, subiteration=subiteration, target_nodes=target_nodes,
            target_complexity=C_star, optimal_complexity=C_optimal, bounded_complexity=C_bounded,
            quality_threshold=FINAL_QUALITY, max_passes=max_iterations,
        )
    if on_remeshing is not None:
        on_remeshing()
    result = adapt_mesh(
        points,
        triangles,
        edges,
        tags,
        protected,
        metric_at,
        metric_length,
        metric_midpoint,
        collapse_threshold,
        split_threshold,
        max_iterations,
        diagnostics=diagnostics,
        **history_options
    )

    (
        new_points,
        new_triangles,
        new_edges,
        new_tags,
        status
    ) = result

    # --------------------------------------------------------
    # 9.10. Export the adapted mesh
    # --------------------------------------------------------

    write_su2(
        output_path,
        new_points,
        new_triangles,
        new_edges,
        new_tags
    )

    print(
        f'Final nodes: {len(new_points)} '
        f'(indicative target: {target_nodes})\n'
        f'Final triangles: {len(new_triangles)}\n'
        f'Output: {output_path}',
        flush=True
    )

    return status


# ============================================================
# 10. COMMAND-LINE INTERFACE
# ============================================================

def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        'input_path'
    )

    parser.add_argument(
        'target_nodes',
        type=int
    )

    parser.add_argument(
        'epsilon',
        type=float
    )

    parser.add_argument(
        'p',
        type=int
    )

    parser.add_argument(
        'h_min',
        type=float
    )

    parser.add_argument(
        'h_max',
        type=float
    )

    parser.add_argument(
        'max_aspect_ratio',
        type=float
    )

    parser.add_argument(
        'collapse_threshold',
        type=float
    )

    parser.add_argument(
        'split_threshold',
        type=float
    )

    parser.add_argument(
        'max_iterations',
        type=int
    )

    parser.add_argument(
        'output_path',
        nargs='?',
        default='adapted_mesh.su2'
    )

    parser.add_argument('--history', dest='history_path', type=Path,
                        help='Append pass diagnostics to this CSV file.')
    parser.add_argument('--baseline-mesh', type=Path,
                        help='Original polygonal SU2 mesh for adaptive boundaries across calls.')
    parser.add_argument('--interior-convergence', action=argparse.BooleanOptionalAction, default=True,
                        help='Permit pure interior convergence with baseline and practical convergence.')
    args = parser.parse_args()

    try:

        options = vars(args)
        baseline = options.pop('baseline_mesh')
        if baseline is not None:
            from boundary_reference import BoundaryReference
            from extract_solution import read_su2_mesh
            from remeshing_convergence import ConvergenceSettings

            points, _, edges, tags = read_su2_mesh(baseline)
            options['boundary_reference'] = BoundaryReference(points, edges, tags)
            options['convergence'] = ConvergenceSettings()
        mesh_adaptation(**options)

    except (
        ValueError,
        RuntimeError,
        OSError,
        KeyError,
        np.linalg.LinAlgError
    ) as error:

        parser.exit(
            1,
            f'Error: {error}\n'
        )


if __name__ == '__main__':
    main()
