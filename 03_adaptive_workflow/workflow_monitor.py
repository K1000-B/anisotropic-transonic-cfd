"""Read live histories or reproduce the workflow figures using Matplotlib."""

import argparse
import csv
import json
import math
import os
from pathlib import Path
import re
import sys
import time


PROJECT_ROOT = Path(__file__).resolve().parents[1]
ENVIRONMENT = PROJECT_ROOT / ".PROJECT_CFDvenv"


class GrowingCSV:
    """Read complete lines only; retry the uncommitted tail on the next poll."""

    def __init__(self):
        self.identity = None
        self.offset = 0
        self.header = []
        self.rows = []
        self.revision = 0

    def read(self, path):
        try:
            with path.open("rb") as stream:
                stat = os.fstat(stream.fileno())
                identity = stat.st_dev, stat.st_ino
                if identity != self.identity or stat.st_size < self.offset:
                    self.identity, self.offset = identity, 0
                    self.header, self.rows = [], []
                    self.revision += 1
                if stat.st_size == self.offset:
                    return self.rows
                stream.seek(self.offset)
                chunk = stream.read()
        except OSError:
            return self.rows
        end = chunk.rfind(b"\n") + 1
        self.offset += end
        for line in chunk[:end].splitlines():
            try:
                fields = next(csv.reader([line.decode("utf-8-sig")], skipinitialspace=True, strict=True))
            except (UnicodeError, csv.Error):
                continue
            if not self.header:
                self.header = [field.strip() for field in fields]
                self.keys = [key if self.header.count(key) == 1 else None for key in self.header]
            elif len(fields) == len(self.header):
                # SU2 can emit two indistinguishable Time(sec) headings.
                self.rows.append({key: value.strip() for key, value in zip(self.keys, fields) if key})
                self.revision += 1
        return self.rows


def number(value):
    try:
        result = float(value)
        return result if math.isfinite(result) else math.nan
    except (TypeError, ValueError):
        return math.nan


def token(name):
    return re.sub(r"[^a-z0-9]", "", name.casefold())


CFD_FIELDS = {
    "density": ("rms[Rho]", "RMS_DENSITY"),
    "momentum_x": ("rms[RhoU]", "RMS_MOMENTUM-X"),
    "momentum_y": ("rms[RhoV]", "RMS_MOMENTUM-Y"),
    "energy": ("rms[RhoE]", "RMS_ENERGY"),
    "lift": ("CL", "LIFT"),
    "drag": ("CD", "DRAG"),
    "moment_x": ("CMx", "MOMENT_X"),
    "moment_y": ("CMy", "MOMENT_Y"),
    "moment_z": ("CMz", "MOMENT_Z", "CM"),
    "cfl_min": ("Min CFL", "MIN_CFL"),
    "cfl_avg": ("Avg CFL", "AVG_CFL", "CFL", "CFL_NUMBER"),
    "cfl_max": ("Max CFL", "MAX_CFL"),
    "linear_residual": ("LinSolRes", "LINSOL_RESIDUAL"),
    "linear_iterations": ("Linear_Solver_Iterations", "LINSOL_ITER"),
    "iteration_time": ("ITER_TIME", "Iteration time", "Time(sec)"),
    "mean_iteration_time": ("WALL_TIME",),
    "iteration": ("Inner_Iter", "Iteration", "Iter", "Outer_Iter", "Time_Iter"),
}


def cfd_columns(header, config=""):
    available = {token(name): name for name in header if header.count(name) == 1}
    columns = {key: next((available[token(alias)] for alias in aliases if token(alias) in available), None)
               for key, aliases in CFD_FIELDS.items()}
    # SU2 8.5 prints the same heading for current and mean iteration times.
    # An explicit config field is required to identify the ambiguous heading.
    time_column = columns["iteration_time"]
    if time_column is not None and token(time_column) == "timesec":
        line = re.search(r"(?mi)^\s*HISTORY_OUTPUT\s*=([^%\r\n]*)", config)
        requested = set(re.findall(r"[A-Z_]+", line[1].upper())) if line else set()
        if "ITER_TIME" not in requested or "WALL_TIME" in requested:
            columns["iteration_time"] = None
    return columns


def read_json(path):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


class RunData:
    def __init__(self, run):
        self.run = run
        self.streams = {}
        self.snapshots = {}
        self.state = {}

    def csv(self, path):
        return self.streams.setdefault(path, GrowingCSV()).read(path)

    def snapshot(self, directory):
        path = directory / "remeshing_distributions.json"
        try:
            timestamp = path.stat().st_mtime_ns
        except OSError:
            return {}
        cached = self.snapshots.get(path)
        if cached is None or timestamp != cached[0]:
            cached = timestamp, read_json(path)
            self.snapshots[path] = cached
        return cached[1]

    def steps(self):
        return self.csv(self.run / "adaptation_history.csv")

    def remeshing(self, directory):
        history = directory.parent / "remeshing_history.csv"
        if not directory.name.startswith("subiter_") or not history.exists():
            return self.csv(directory / "remeshing_history.csv")
        subiteration = directory.name.removeprefix("subiter_")
        return [row for row in self.csv(history) if row.get("subiteration") == str(int(subiteration))]

    def cfd(self, directory):
        path = directory / "history.csv"
        rows = self.csv(path)
        try:
            config = (directory / "config.cfg").read_text(encoding="utf-8")
        except OSError:
            config = ""
        return rows, cfd_columns(self.streams[path].header, config)

    def step_directory(self, record):
        return self.run / record["mesh_path"].rsplit("/", 1)[0]

    def refresh_state(self):
        self.state = read_json(self.run / "workflow_progress.json")
        return self.state


def plot_series(axis, rows, x_key, fields, *, xlabel, ylabel, lines=()):
    for index, (key, label) in enumerate(fields):
        if key is None:
            continue
        values = [number(row.get(key)) for row in rows]
        if any(math.isfinite(value) for value in values):
            axis.plot([number(row.get(x_key)) for row in rows], values, label=label,
                      linestyle=("-", "--", "-.", ":")[index % 4],
                      marker="." if len(rows) <= 30 else None)
    for y, label in lines:
        if math.isfinite(y):
            axis.axhline(y, color="0.35", linestyle=":", linewidth=0.9, label=label)
    axis.set(xlabel=xlabel, ylabel=ylabel)
    axis.grid(alpha=0.23)
    if axis.lines:
        handles, labels = axis.get_legend_handles_labels()
        if len(labels) > 1:
            axis.legend(handles, labels, fontsize=8)
    else:
        axis.text(0.5, 0.5, "Awaiting data", transform=axis.transAxes, ha="center")


def draw_cfd(fig, data, directory):
    rows, columns = data.cfd(directory)
    fields = (
        ("RMS residual (SU2 log₁₀)", (("density", "Density"), ("momentum_x", "X momentum"),
                                    ("momentum_y", "Y momentum"), ("energy", "Energy"))),
        ("Aerodynamic coefficient", (("lift", "Lift"), ("drag", "Drag"), ("moment_x", "Moment X"),
                                     ("moment_y", "Moment Y"), ("moment_z", "Moment Z"))),
        ("CFL", (("cfl_min", "Minimum"), ("cfl_avg", "Mean"), ("cfl_max", "Maximum"))),
        ("Linear residual (SU2 log₁₀)", (("linear_residual", "Residual"),)),
        ("Linear iterations", (("linear_iterations", "Iterations"),)),
        ("Wall time per iteration (s)", (("iteration_time", "Current"),
                                         ("mean_iteration_time", "Mean"))),
    )
    for axis, (ylabel, series) in zip(fig.subplots(2, 3).flat, fields):
        plot_series(axis, rows, columns["iteration"], [(columns[key], label) for key, label in series],
                    xlabel="SU2 iteration", ylabel=ylabel)


def draw_remeshing(fig, data, directory):
    from matplotlib.ticker import MaxNLocator

    rows = data.remeshing(directory)
    threshold = number(rows[-1].get("quality_threshold")) if rows else math.nan
    panels = (
        ("Vertices", (("actual_nodes", "Actual"), ("target_nodes", "Target"))),
        ("Conforming edge fraction", (("global_conformity", "All"), ("interior_conformity", "Interior"),
                                       ("boundary_conformity", "Frozen boundary"))),
        ("Metric length error", (("global_edge_rms", "Edge RMS"), ("global_violation_rms", "Violation RMS"))),
        ("Metric mean ratio", (("metric_quality_min", "Minimum"), ("metric_quality_median", "Median"),
                               ("metric_quality_p05", "5th percentile"))),
        ("Accepted operations", (("split_accepted", "Split"), ("collapse_accepted", "Collapse"),
                                 ("swap_accepted", "Swap"), ("relocation_accepted", "Relocate"))),
        ("Topology activity", (("topology_activity", "Topology activity"),)),
        ("Metric displacement", (("displacement_rms", "RMS"), ("displacement_p95", "95th percentile"))),
        ("Frozen boundary violations", (("frozen_boundary_violations", "Violating edges"),)),
        ("Elapsed time (s)", (("pass_seconds", "Pass"), ("remeshing_seconds", "Cumulative"))),
    )
    for index, (axis, (ylabel, series)) in enumerate(zip(fig.subplots(3, 3).flat, panels)):
        plot_series(axis, rows, "pass", series, xlabel="Remeshing pass", ylabel=ylabel,
                    lines=((threshold, "Final quality threshold"),) if index == 3 else ())
        if rows:
            axis.set_xlim(-0.25, max(1, int(rows[-1]["pass"]) + 0.25))
        axis.xaxis.set_major_locator(MaxNLocator(integer=True))
        if index in (1, 3):
            axis.set_ylim(0, 1.03)


def draw_distributions(fig, data, directory):
    snapshot = data.snapshot(directory)
    rows = data.remeshing(directory)
    if snapshot and (not rows or str(snapshot["pass"]) != rows[-1]["pass"]):
        snapshot = {}
    panels = (
        ("Metric edge length", "length_bins", "edge_length"),
        ("Metric triangle mean ratio", "quality_bins", "metric_quality"),
        ("Physical triangle mean ratio", "quality_bins", "physical_quality"),
        ("Frozen boundary metric edge length", "length_bins", "boundary"),
    )
    for axis, (xlabel, bins, name) in zip(fig.subplots(2, 2).flat, panels):
        axis.set(xlabel=xlabel, ylabel="Count per bin")
        axis.grid(alpha=0.23)
        if not snapshot:
            axis.text(0.5, 0.5, "Awaiting data", transform=axis.transAxes, ha="center")
            continue
        counts = snapshot["boundary"] if name == "boundary" else {name: snapshot["distributions"][name]}
        for label, values in counts.items():
            axis.stairs(values, snapshot[bins], label=label)
        low, high, quality = snapshot["thresholds"]
        if bins == "length_bins":
            axis.set_xscale("log")
            axis.axvline(low, color="0.25", linestyle="--", label="Collapse threshold")
            axis.axvline(high, color="0.25", linestyle=":", label="Split threshold")
        elif name == "metric_quality":
            axis.axvline(quality, color="0.25", linestyle=":", label="Final quality threshold")
        if axis.get_legend_handles_labels()[0] and name != "physical_quality":
            axis.legend(fontsize=8)


def workflow_records(data):
    """Join validated solves to the final completed pass in the same subiteration."""
    records = []
    for step in data.steps():
        directory = data.step_directory(step)
        remeshing = data.remeshing(directory) if step["cycle"] != "0" else []
        final = remeshing[-1] if remeshing else {}
        fields = json.loads(step.get("final_history_values") or "{}")
        columns = cfd_columns(list(fields))
        records.append({
            **step,
            **{key: fields.get(column) for key, column in columns.items()},
            "conformity": final.get("global_conformity"),
            "boundary_conformity": final.get("boundary_conformity"),
            "passes": final.get("pass"),
            "remeshing_seconds": final.get("remeshing_seconds"),
        })
    return records


def cycle_records(records, completed_cycles):
    cycles = []
    for cycle in range(1, completed_cycles + 1):
        steps = [step for step in records if int(step["cycle"]) == cycle]
        if not steps:
            continue
        final = steps[-1]
        cycles.append({
            "cycle": cycle, "completed_solves": len(steps), "target_nodes": final["target_nodes"],
            "actual_nodes": final["actual_nodes"], "density": final["density"],
            "momentum_x": final["momentum_x"], "momentum_y": final["momentum_y"],
            "energy": final["energy"], "lift": final["lift"], "drag": final["drag"],
            "moment_x": final["moment_x"], "moment_y": final["moment_y"], "moment_z": final["moment_z"],
            "conformity": final["conformity"], "boundary_conformity": final["boundary_conformity"],
            "metric_quality_min": final["metric_quality_min"],
            "metric_quality_median": final["metric_quality_median"],
            "passes": sum(int(step["passes"]) for step in steps) if all(s["passes"] for s in steps) else None,
            "remeshing_status": final["remeshing_status"],
            "cfd_convergence_status": final["cfd_convergence_status"],
            "cfd_runtime_seconds": sum(number(step["cfd_runtime_seconds"]) for step in steps),
            "remeshing_seconds": sum(number(step["remeshing_seconds"]) for step in steps)
            if all(s["remeshing_seconds"] for s in steps) else None,
        })
    return cycles


def draw_workflow(fig, records, *, x_key="cycle"):
    panels = (
        ("Vertices", (("actual_nodes", "Actual"), ("target_nodes", "Target"))),
        ("RMS residual (SU2 log₁₀)", (("density", "Density"), ("momentum_x", "X momentum"),
                                    ("momentum_y", "Y momentum"), ("energy", "Energy"))),
        ("Aerodynamic coefficient", (("lift", "Lift"), ("drag", "Drag"), ("moment_x", "Moment X"),
                                     ("moment_y", "Moment Y"), ("moment_z", "Moment Z"))),
        ("Conforming edge fraction", (("conformity", "All"), ("boundary_conformity", "Frozen boundary"))),
        ("Metric mean ratio", (("metric_quality_min", "Minimum"), ("metric_quality_median", "Median"))),
        ("Remeshing passes", (("passes", "Passes"),)),
        ("Elapsed time (s)", (("cfd_runtime_seconds", "CFD"), ("remeshing_seconds", "Remeshing"))),
    )
    axes = list(fig.subplots(3, 3).flat)
    xlabel = "Adaptation cycle" if x_key == "cycle" else "Completed adaptation step"
    for axis, (ylabel, series) in zip(axes[:7], panels):
        plot_series(axis, records, x_key, series, xlabel=xlabel, ylabel=ylabel)
    for axis, field, title in zip(axes[7:], ("remeshing_status", "cfd_convergence_status"),
                                  ("Remeshing termination", "CFD convergence")):
        statuses = [str(row.get(field) or "unavailable") for row in records]
        names = list(dict.fromkeys(statuses))
        axis.set_title(title, loc="left", fontsize=10)
        if names:
            axis.scatter([int(row[x_key]) for row in records], [names.index(s) for s in statuses], s=14)
            axis.set_yticks(range(len(names)), [name.replace("_", " ") for name in names], fontsize=7)
            axis.set_xlabel(xlabel)
            axis.grid(axis="x", alpha=0.23)
        else:
            axis.text(0.5, 0.5, "Awaiting data", transform=axis.transAxes, ha="center")


VIEWS = ("CFD", "Remeshing", "Distributions", "Workflow")
STEP_PLOTS = (("cfd", draw_cfd), ("remeshing", draw_remeshing),
              ("distributions", draw_distributions))


def format_figure(fig, title, *, live=False):
    fig.suptitle(title, x=0.065, y=0.99, ha="left", fontsize=13, fontweight="bold")
    fig.subplots_adjust(left=0.075, right=0.98, bottom=0.085,
                        top=0.79 if live else 0.90, wspace=0.35, hspace=0.62)


def save_figure(plt, destination, title, draw):
    fig = plt.figure(figsize=(12, 8))
    try:
        draw(fig)
        format_figure(fig, title)
        for format in ("pdf", "png"):
            target = destination.with_suffix("." + format)
            temporary = target.with_suffix(f".{os.getpid()}.tmp")
            try:
                fig.savefig(temporary, format=format, dpi=200, bbox_inches="tight")
                temporary.replace(target)
            finally:
                temporary.unlink(missing_ok=True)
    finally:
        plt.close(fig)


def export_report(plt, data, scope):
    state = data.refresh_state()
    records = workflow_records(data)
    if not records and data.remeshing(data.run):
        destination = data.run / "monitoring"
        destination.mkdir(exist_ok=True)
        for name, draw in STEP_PLOTS[1:]:
            save_figure(plt, destination / name, name.title(),
                        lambda fig: draw(fig, data, data.run))
        return
    last_cycle = int(state.get("completed_cycles", 0))
    if scope not in ("all", "workflow"):
        selected = [int(scope)]
    elif scope == "all":
        selected = sorted({int(row["cycle"]) for row in records if row["cycle"] != "0"})
    else:
        selected = []

    for cycle in selected:
        destination = data.run / "monitoring" / f"cycle_{cycle:02d}"
        destination.mkdir(parents=True, exist_ok=True)
        steps = [row for row in records if int(row["cycle"]) == cycle]
        for row in steps:
            directory = data.step_directory(row)
            title = f"Cycle {cycle} · Subiteration {row['subiteration']}"
            for name, draw in STEP_PLOTS:
                if name != "cfd" and not data.remeshing(directory):
                    continue
                save_figure(plt, destination / f"{directory.name}_{name}", f"{title} · {name.title()}",
                            lambda fig: draw(fig, data, directory))
        if steps:
            save_figure(plt, destination / "completed_solves", f"Cycle {cycle} · Completed CFD solves",
                        lambda fig: draw_workflow(fig, steps, x_key="global_step"))

    if scope in ("all", "workflow"):
        destination = data.run / "monitoring" / "workflow"
        destination.mkdir(parents=True, exist_ok=True)
        for row in records:
            if row["cycle"] == "0":
                directory = data.step_directory(row)
                save_figure(plt, destination / "baseline_cfd", "Baseline · CFD convergence",
                            lambda fig: draw_cfd(fig, data, directory))
        cycles = cycle_records(records, last_cycle)
        if cycles:
            with (destination / "cycle_summary.csv").open("w", encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(cycles[0]))
                writer.writeheader()
                writer.writerows(cycles)
            save_figure(plt, destination / "cycles", "Completed adaptation cycles",
                        lambda fig: draw_workflow(fig, cycles))
        save_figure(plt, destination / "completed_solves", "Completed CFD solves",
                    lambda fig: draw_workflow(fig, records, x_key="global_step"))


def progress_text(state, step, cfd, remeshing):
    phase = state.get("phase", "awaiting workflow")
    status = state.get("status", "—")
    current_update = 0.
    if status == "running":
        try:
            os.kill(state["pid"], 0)
        except (KeyError, ProcessLookupError):
            status = "producer exited"
        except PermissionError:
            pass
        else:
            current_update = max(0., time.time() - state["updated_at"])
    cfd_seconds = state.get("cfd_seconds", 0.) + (current_update if phase == "CFD" else 0.)
    remesh_seconds = state.get("remeshing_seconds", 0.)
    if phase == "remeshing":
        remesh_seconds += number(remeshing.get("remeshing_seconds", 0.))
    elapsed = state.get("elapsed_seconds", 0.) + current_update
    nodes = remeshing.get("actual_nodes") or state.get("actual_nodes") or step.get("actual_nodes") or "—"
    target = state.get("target_nodes") or remeshing.get("target_nodes") or "—"
    stage = state.get("stage") or remeshing.get("stage") or "—"
    cycle = state.get("cycle", remeshing.get("cycle", "—"))
    subiteration = state.get("subiteration", remeshing.get("subiteration", "—"))
    return (
        f"{stage}   Cycle {cycle} / subiteration {subiteration}   {phase}   {status}\n"
        f"CFD iteration {cfd or '—'}   Remeshing pass {remeshing.get('pass', '—')}   "
        f"Vertices {nodes} / {target}   Remeshing {remeshing.get('status', '—')}   "
        f"CFD {state.get('cfd_status', '—')}\n"
        f"Elapsed {elapsed:.1f} s   CFD {cfd_seconds:.1f} s   Remeshing {remesh_seconds:.1f} s"
    )


def show_live(plt, data, interval):
    from matplotlib.widgets import Button

    fig = plt.figure(figsize=(13.5, 8))
    fig.canvas.manager.set_window_title("CFD adaptation monitor")
    view = 0 if data.refresh_state() or (data.run / "baseline").is_dir() else 1
    previous = None
    buttons = []
    status_artist = None

    def select(index):
        nonlocal view
        view = index
        refresh()

    def refresh():
        nonlocal previous, status_artist
        state = data.refresh_state()
        default_directory = "baseline" if (data.run / "baseline").is_dir() else "."
        directory = data.run / state.get("directory", default_directory)
        steps = data.steps()
        cfd_rows, cfd_keys = data.cfd(directory)
        remeshing = data.remeshing(directory)
        snap = data.snapshot(directory)
        cfd_iteration = cfd_rows[-1].get(cfd_keys["iteration"]) if cfd_rows else None
        changes = (
            data.streams[directory / "history.csv"].revision,
            len(remeshing),
            (len(remeshing), snap.get("pass")),
            (len(steps), state.get("completed_cycles")),
        )
        signature = (view, directory if view != 3 else None, changes[view])
        if signature != previous:
            previous = signature
            fig.clear()
            if view == 3:
                records = workflow_records(data)
                draw_workflow(fig, cycle_records(records, state.get("completed_cycles", 0)))
            else:
                STEP_PLOTS[view][1](fig, data, directory)
            format_figure(fig, f"{data.run.name} · {VIEWS[view]}", live=True)
            status_artist = fig.text(0.065, 0.95, "", va="top", fontsize=9)
            buttons.clear()
            for index, title in enumerate(VIEWS):
                area = fig.add_axes((0.065 + index * 0.145, 0.81, 0.135, 0.033))
                button = Button(area, title, color="#d5e5f1" if index == view else "0.94")
                button.on_clicked(lambda _, index=index: select(index))
                buttons.append(button)
        status_artist.set_text(progress_text(state, steps[-1] if steps else {}, cfd_iteration,
                                             remeshing[-1] if remeshing else {}))
        fig.canvas.draw_idle()
        return True

    refresh()
    timer = fig.canvas.new_timer(interval=round(interval * 1000))
    timer.add_callback(refresh)
    fig.canvas.mpl_connect("close_event", lambda _: timer.stop())
    timer.start()
    plt.show()


def main():
    if Path(sys.prefix).absolute() != ENVIRONMENT or Path(sys.executable).absolute().parent != ENVIRONMENT / "bin":
        raise RuntimeError("Use this checkout's .PROJECT_CFDvenv/bin/python.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="Workflow run directory or standalone diagnostic directory.")
    parser.add_argument("--export", nargs="?", const="all", metavar="CYCLE|workflow|all",
                        help="Render PDF and PNG without a graphical window.")
    parser.add_argument("--interval", type=float, default=2., help="Live refresh interval in seconds.")
    args = parser.parse_args()
    if not args.run.is_dir() or not math.isfinite(args.interval) or args.interval <= 0:
        parser.error("Supply an existing directory and a positive refresh interval.")
    if args.export not in (None, "all", "workflow") and not (
            args.export.isdecimal() and int(args.export) > 0):
        parser.error("Export scope must be a positive cycle number, workflow, or all.")

    import matplotlib

    if args.export:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "pdf.fonttype": 42, "lines.linewidth": 1.3})
    data = RunData(args.run)
    if args.export:
        export_report(plt, data, args.export)
        print(f"Convergence figures saved for {args.export}: {args.run / 'monitoring'}", flush=True)
    elif "agg" == matplotlib.get_backend().casefold() or matplotlib.get_backend().casefold() in (
            "pdf", "svg", "ps", "cairo", "template"):
        print("Live monitoring requires an interactive Matplotlib backend. Use --export for headless figures.",
              file=sys.stderr, flush=True)
        return 1
    else:
        try:
            show_live(plt, data, args.interval)
        except (ImportError, OSError, RuntimeError) as error:
            print(f"Live monitoring unavailable: {error}", file=sys.stderr, flush=True)
            return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
