"""Assess completed Euler archives without starting the solver."""

import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "03_adaptive_workflow"))
from adaptive_workflow import warm_restart_gamma
from extract_solution import read_su2_mesh
from mesh_adaptation import triangle_geometry
from transfer_euler_state import interpolate_state, read_euler_state, validate_state


def mach(state, gamma):
    density, mx, my, energy = state.T
    speed_squared = (mx/density)**2 + (my/density)**2
    pressure = (gamma-1)*(energy-.5*density*speed_squared)
    return np.sqrt(speed_squared / (gamma*pressure/density))


def differences(first, second, gamma):
    """Compare on the target and estimate interpolation sensitivity by a round trip."""
    first_points, first_faces, first_state = first
    second_points, second_faces, second_state = second
    diagnostics = {}
    projected = interpolate_state(first_points, first_faces, first_state, second_points, diagnostics)
    returned = interpolate_state(second_points, second_faces, projected, first_points, diagnostics)
    between_cycles = mach(projected, gamma)-mach(second_state, gamma)
    round_trip = mach(returned, gamma)-mach(first_state, gamma)

    def metrics(values, points, faces):
        _, area = triangle_geometry(points, faces.copy())
        return dict(nodal_rms=float(np.sqrt(np.mean(values**2))),
                    p1_squared_area_rms=float(np.sqrt(area @ (values[faces]**2).mean(axis=1) / area.sum())),
                    maximum=float(np.max(np.abs(values))))

    return dict(mach_difference=metrics(between_cycles, second_points, second_faces),
                round_trip=metrics(round_trip, first_points, first_faces))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--window", type=int, default=100)
    args = parser.parse_args()
    if args.window < 1:
        parser.error("The terminal history window must be positive.")
    gamma = warm_restart_gamma(args.run / "reference_config.cfg")
    with (args.run / "adaptation_history.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    last_in_cycle = {row["cycle"]: row for row in rows}
    before = None
    for row in last_in_cycle.values():
        directory = (args.run / row["mesh_path"]).parent
        with (directory / "history.csv").open(newline="") as stream:
            reader = csv.DictReader(stream, skipinitialspace=True)
            histories = [{key.strip(): float(value) for key, value in sample.items()}
                         for sample in reader]
        fields = ("rms[Rho]", "rms[RhoU]", "rms[RhoV]", "rms[RhoE]", "CL", "CD", "CMz")
        window = histories[-args.window:]
        record = {key: row.get(key) for key in (
            "cycle", "target_nodes", "actual_nodes", "remeshing_status", "cfd_convergence_status")}
        record.update(history_rows=len(histories), window_rows=len(window),
                      final={field: histories[-1][field] for field in fields},
                      window_range={field: max(s[field] for s in window)-min(s[field] for s in window)
                                    for field in fields})
        points, triangles, _, _ = read_su2_mesh(args.run / row["mesh_path"])
        state = read_euler_state(args.run / row["restart_path"], points)
        validate_state(state, gamma, "Archived Euler solution")
        current = points, triangles, state
        if before is not None:
            record.update(differences(before, current, gamma))
        before = current
        print(json.dumps(record), flush=True)


if __name__ == "__main__":
    main()
