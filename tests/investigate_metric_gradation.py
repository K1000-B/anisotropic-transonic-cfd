"""Summarize SPD variation on cached source and working mesh edges."""

import numpy as np


def tensor_variation(first, second):
    """Maximum absolute logarithm of the two generalized eigenvalues."""
    factor = np.linalg.cholesky(first)
    inverse = np.linalg.inv(factor)
    relative = inverse @ second @ inverse.swapaxes(-1, -2)
    return np.max(np.abs(np.log(np.linalg.eigvalsh(relative))), axis=-1)


def expanded(packed):
    return packed[..., [0, 1, 1, 2]].reshape(*packed.shape[:-1], 2, 2)


def distribution(values):
    if not len(values):
        return None
    return dict(zip(("median", "p95", "max"), map(float, np.percentile(values, (50, 95, 100)))))


def summarize(metrics, edges, lengths, groups, bounds):
    eigenvalues, vectors = np.linalg.eigh(metrics)
    endpoints = eigenvalues[edges]
    first, second = edges.T
    aspect = np.sqrt(eigenvalues[:, 1] / eigenvalues[:, 0])
    dirs = vectors[:, :, 1]
    direction_cos = np.clip(np.abs(np.einsum("ij,ij->i", dirs[first], dirs[second])), 0., 1.)
    theta = np.degrees(np.arccos(direction_cos))
    meaningful_direction = (aspect[edges] >= 2.).all(axis=1)
    variation = tensor_variation(metrics[first], metrics[second])
    rate = variation/lengths
    log_size = -.25*np.log(eigenvalues).sum(axis=1)
    h_min, h_max, ar_max = bounds
    high_bound = np.isclose(endpoints[:, :, 1], 1/h_min**2, rtol=1e-8, atol=0.).any(axis=1)
    low_bound = np.isclose(endpoints[:, :, 0], 1/h_max**2, rtol=1e-8, atol=0.).any(axis=1)
    aspect_bound = np.isclose(aspect[edges], ar_max, rtol=1e-8, atol=0.).any(axis=1)
    return {
        name: {
            "edges": int(mask.sum()),
            "metric_length": distribution(lengths[mask]),
            "spd_distance": distribution(variation[mask]),
            "spd_distance_per_metric_length": distribution(rate[mask]),
            "absolute_log_size_change": distribution(np.abs(log_size[first]-log_size[second])[mask]),
            "absolute_log_aspect_change": distribution(np.abs(np.log(aspect[first]/aspect[second]))[mask]),
            "strong_direction_count": int((mask & meaningful_direction).sum()),
            "strong_direction_change_degrees": distribution(theta[mask & meaningful_direction]),
            "small_size_bound_fraction": float(high_bound[mask].mean()) if mask.any() else None,
            "large_size_bound_fraction": float(low_bound[mask].mean()) if mask.any() else None,
            "aspect_bound_fraction": float(aspect_bound[mask].mean()) if mask.any() else None,
        }
        for name, mask in groups.items()
    }


def metric_variation_report(mesh, field, tracker, bounds):
    # The final pass already updated the edge lengths and boundary classification.
    slots = mesh.edges.ids()
    endpoints = mesh.edges.endpoints[slots]
    lengths = mesh.edges.length[slots]
    marked = mesh.edges.frozen[slots]
    boundary_vertices = np.zeros(mesh.vertices.size, dtype=bool)
    boundary_vertices[endpoints[marked]] = True
    faces = mesh.triangles.ids()
    boundary_faces = np.zeros(mesh.triangles.size, dtype=bool)
    boundary_faces[faces] = boundary_vertices[mesh.triangles.nodes[faces]].any(axis=1)
    owners = mesh.edges.owners[slots]
    influenced = (boundary_faces[owners] & (owners >= 0)).any(axis=1)
    defects = (lengths < tracker.low) | (lengths > tracker.high)
    unresolved = defects & ~tracker.exempt
    groups = {"marked_unresolved": marked & unresolved, "marked_unavoidable": marked & tracker.exempt}
    for label, mask in (("pure_interior", ~influenced), ("boundary_influenced", influenced)):
        groups[label+"_conforming"] = mask & ~defects
        groups[label+"_unresolved"] = mask & unresolved
        groups[label+"_algorithmically_blocked"] = mask & tracker.blocked
    metrics = expanded(field.metrics)
    # Each source mesh edge lies in a single affine metric segment.
    first, second = field.edges.T
    delta = field.points[second]-field.points[first]
    roots = [np.sqrt(np.einsum("ni,nij,nj->n", delta, metrics[index], delta))
             for index in (first, second)]
    hi, lo = np.maximum(*roots), np.minimum(*roots)
    ratio = lo/hi
    source_lengths = (2/3)*hi*(1+ratio*ratio/(1+ratio))
    active, inverse = np.unique(endpoints, return_inverse=True)
    return dict(
        initial=summarize(metrics, field.edges, source_lengths,
                          {"all": np.ones(len(source_lengths), dtype=bool)}, bounds),
        final=summarize(expanded(mesh.vertices.metric[active]), inverse.reshape(-1, 2), lengths, groups, bounds),
    )
