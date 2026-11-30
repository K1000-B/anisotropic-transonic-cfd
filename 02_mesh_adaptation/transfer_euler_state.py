"""Transfer steady 2D ideal-gas Euler states on the actual source triangulation."""

import csv
import math
from time import perf_counter

import numpy as np

from extract_solution import match_scalar_field, read_su2_mesh
from mesh_adaptation import BARY_TOL, MetricField, _SourceBoxes, triangle_geometry


VARIABLES = ("Density", "Momentum_x", "Momentum_y", "Energy")
HEADER = ("PointID", "x", "y", *VARIABLES)


def read_euler_state(path, points):
    """Read restart rows once and align them to the mesh by global point ID."""
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, skipinitialspace=True)
        header = [value.strip() for value in next(reader, [])]
        if any(header.count(field) != 1 for field in HEADER):
            raise ValueError(f"{path.name} is missing unique Euler restart columns.")
        columns = [header.index(field) for field in HEADER]
        ids, coordinates, states = [], [], []
        for number, row in enumerate(reader, 2):
            if not row:
                continue
            try:
                ids.append(int(row[columns[0]]))
                coordinates.append([float(row[index]) for index in columns[1:3]])
                states.append([float(row[index]) for index in columns[3:]])
            except (ValueError, IndexError) as error:
                raise ValueError(f"Invalid Euler restart record at {path.name}:{number}.") from error
    ids = np.asarray(ids, dtype=np.int64)
    states = np.asarray(states, dtype=float).reshape(-1, 4)
    # The extractor's association checks apply equally to every state component.
    match_scalar_field(points, ids, np.asarray(coordinates).reshape(-1, 2), states[:, 0])
    ordered = np.empty_like(states)
    ordered[ids] = states
    return ordered


def validate_state(state, gamma, label):
    """Return minimum density and pressure, in the solver's reference units."""
    if not math.isfinite(gamma) or gamma <= 1:
        raise ValueError("Ideal-gas gamma must be finite and greater than one.")
    density, mx, my, energy = state.T
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        pressure = (gamma - 1) * (energy - 0.5 * (mx * (mx / density) + my * (my / density)))
        temperature_ratio = pressure / density
    valid = (np.isfinite(state).all(axis=1) & (density > 0)
             & np.isfinite(pressure) & (pressure > 0)
             & np.isfinite(temperature_ratio) & (temperature_ratio > 0))
    if not valid.all():
        bad = np.flatnonzero(~valid)
        raise ValueError(f"{label} has {len(bad)} inadmissible Euler states. "
                         f"First PointIDs: {bad[:8].tolist()}.")
    return {"minimum_density": float(density.min()), "minimum_pressure": float(pressure.min())}


def interpolate_state(points, triangles, state, target, diagnostics):
    """Use source connectivity, testing candidates from the existing box index."""
    started = perf_counter()
    triangles = triangles.copy()
    basis, _ = triangle_geometry(points, triangles)
    corners = points[triangles]
    boxes = _SourceBoxes(corners)
    inverses = np.linalg.inv(basis).transpose(0, 2, 1).reshape(-1, 4)
    transforms = np.column_stack((corners[:, 0], inverses))
    source_vertices = {tuple(point): i for i, point in enumerate(points)}
    diagnostics["spatial_search_build_seconds"] = perf_counter() - started
    started = perf_counter()
    result = np.empty((len(target), len(VARIABLES)))
    unsupported = 0
    examples = []
    for index, coordinate in enumerate(target):
        point = tuple(coordinate)
        source = source_vertices.get(point)
        if source is not None:
            result[index] = state[source]
            continue
        for face in sorted(boxes.candidates(point, point).tolist()):
            weights = MetricField._weights(point, transforms[face].tolist())
            if min(weights) >= -BARY_TOL:
                weights = np.maximum(weights, 0.)
                result[index] = (weights / weights.sum()) @ state[triangles[face]]
                break
        else:
            unsupported += 1
            if len(examples) < 8:
                examples.append({"point_id": index, "coordinates": coordinate.tolist()})
    diagnostics.update(interpolation_seconds=perf_counter() - started,
                       interpolated_vertices=len(target) - unsupported,
                       unsupported_vertices=unsupported, unsupported_examples=examples)
    if unsupported:
        raise ValueError(f"{unsupported} target points outside the source mesh. First points: {examples}.")
    return result


def integral_diagnostics(points, triangles, state, target_points, target_triangles, target_state):
    """Measure signed integral differences using a cancellation-safe scale."""
    _, source_area = triangle_geometry(points, triangles.copy())
    _, target_area = triangle_geometry(target_points, target_triangles.copy())
    source = source_area @ state[triangles].mean(axis=1)
    target = target_area @ target_state[target_triangles].mean(axis=1)
    # The P1 interpolant of nodal magnitudes bounds the absolute field integral.
    scale = source_area @ np.abs(state[triangles]).mean(axis=1)
    if not np.isfinite([source, target, scale]).all():
        raise ValueError("Non-finite conservative-state integral.")
    return {
        name: {"source": float(old), "target": float(new), "absolute_error": float(abs(new - old)),
               "source_magnitude_integral": float(norm),
               "relative_error": float(abs(new - old) / norm) if norm else None}
        for name, old, new, norm in zip(VARIABLES, source, target, scale)
    }


def write_euler_restart(path, points, state):
    """Write SU2's positional ASCII columns in natural global point order."""
    temporary = path.with_suffix(".tmp")
    if path.exists():
        raise FileExistsError(path)
    created = False
    try:
        with temporary.open("x", encoding="utf-8", newline="") as stream:
            created = True
            writer = csv.writer(stream, lineterminator="\n", quoting=csv.QUOTE_NONNUMERIC)
            writer.writerow(HEADER)
            writer.writerows((index, *point, *values)
                             for index, (point, values) in enumerate(zip(points, state, strict=True)))
        temporary.rename(path)
    finally:
        if created:
            temporary.unlink(missing_ok=True)


def transfer_euler_restart(source_mesh, source_solution, target_mesh, target_restart, gamma, diagnostics):
    """Validate, transfer and write initial conditions without changing source files."""
    started = perf_counter()
    diagnostics["restart_validation"] = "failed"
    try:
        points, triangles, _, _ = read_su2_mesh(source_mesh)
        target, target_triangles, _, _ = read_su2_mesh(target_mesh)
        diagnostics.update(source_vertices=len(points), target_vertices=len(target))
        state = read_euler_state(source_solution, points)
        diagnostics["source_admissibility"] = validate_state(state, gamma, "Source restart")
        result = interpolate_state(points, triangles, state, target, diagnostics)
        diagnostics["target_admissibility"] = validate_state(result, gamma, "Transferred restart")
        diagnostics["integrals"] = integral_diagnostics(points, triangles, state, target, target_triangles, result)
        serialization = perf_counter()
        write_euler_restart(target_restart, target, result)
        diagnostics["restart_serialization_seconds"] = perf_counter() - serialization
        diagnostics["restart_validation"] = "host_validated"
    finally:
        diagnostics["transfer_seconds"] = perf_counter() - started
