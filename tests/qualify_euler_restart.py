"""Run a four-rank cold/warm comparison on a retained target mesh."""

import argparse
import csv
import json
from pathlib import Path
import resource
import shutil
import sys
from time import perf_counter

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "03_adaptive_workflow"))
from adaptive_workflow import (
    prepare_cfd_config, resolve_dependencies, verify_cfd_outputs, verify_restart_log, warm_restart_gamma,
)
from extract_solution import read_su2_mesh
from run_simulation import run_simulation
from transfer_euler_state import VARIABLES, read_euler_state, transfer_euler_restart, validate_state


def first_history_row(path):
    with path.open(newline="") as stream:
        row = next(csv.DictReader(stream, skipinitialspace=True))
        return {name.strip(): float(value) for name, value in row.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("source_mesh", type=Path)
    parser.add_argument("source_restart", type=Path)
    parser.add_argument("target_mesh", type=Path)
    parser.add_argument("output", type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--iterations", type=int)
    mode.add_argument("--transfer-only", action="store_true",
                      help="Validate and measure the host transfer without invoking SU2.")
    args = parser.parse_args()
    gamma = warm_restart_gamma(args.config)
    args.output.mkdir(parents=True)
    if args.transfer_only:
        diagnostics = {}
        transfer_euler_restart(args.source_mesh, args.source_restart, args.target_mesh,
                               args.output / "solution_flow.csv", gamma, diagnostics)
        diagnostics["peak_rss_bytes"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (
            1 if sys.platform == "darwin" else 1024)
        (args.output / "transfer.json").write_text(json.dumps(diagnostics, indent=2) + "\n")
        return
    dependencies = resolve_dependencies(args.config)
    points = read_su2_mesh(args.target_mesh)[0]
    states, results = {}, {}
    for strategy in ("warm", "cold"):
        directory = args.output / strategy
        directory.mkdir()
        mesh = directory / "mesh.su2"
        shutil.copy2(args.target_mesh, mesh)
        restart, transfer = None, {}
        if strategy == "warm":
            restart = directory / "solution_flow.csv"
            transfer_euler_restart(args.source_mesh, args.source_restart, mesh, restart, gamma, transfer)
        cfg = prepare_cfd_config(args.config, mesh, args.iterations, directory, "EULER", "Mach",
                                 dependencies, restart=restart)
        log = directory / "su2.log"
        started = perf_counter()
        run_simulation(mesh, cfg, log_path=log, n_cores=4)
        elapsed = perf_counter() - started
        solution, _, result = verify_cfd_outputs(mesh, directory, "Mach", args.iterations)
        states[strategy] = state = read_euler_state(solution, points)
        results[strategy] = dict(
            **result, first_history=first_history_row(directory / "history.csv"),
            cfd_seconds=elapsed, transfer=transfer,
            combined_seconds=elapsed + transfer.get("transfer_seconds", 0.),
            admissibility=validate_state(state, gamma, strategy),
        )
        if restart is not None:
            verify_restart_log(log, restart)
            transfer["solver_validation"] = "outputs_verified"
            initial = read_euler_state(restart, points)
            results[strategy]["initial_to_final_rms"] = dict(
                zip(VARIABLES, np.sqrt(np.mean((state - initial)**2, axis=0)).tolist()))
    difference = states["warm"] - states["cold"]
    results["final_state_rms_difference"] = dict(zip(VARIABLES, np.sqrt(np.mean(difference**2, axis=0)).tolist()))
    results["final_state_maximum_difference"] = dict(zip(VARIABLES, np.abs(difference).max(axis=0).tolist()))
    (args.output / "comparison.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
