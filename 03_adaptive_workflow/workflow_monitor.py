"""Read live histories or reproduce the workflow figures using Matplotlib."""

import argparse
import csv
from functools import partial
import json
import math
import os
from pathlib import Path
import re
import sys
import time

from workflow_settings import WORKFLOW_DEFAULTS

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
                # SU2 right-pads quoted column headings before the comma.
                fields = next(csv.reader([line.decode("utf-8-sig")], skipinitialspace=True))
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


def config_value(config, name):
    match = re.search(rf"(?mi)^\s*{name}\s*=([^%\r\n]*)", config)
    return match[1].strip() if match else ""


def read_config(path):
    try:
        return path.read_text(encoding="utf-8")
    except OSError:
        return ""


class ScreenTiming:
    """Incrementally average the iteration times that SU2 printed on screen."""

    def __init__(self):
        self.offset = 0
        self.indices = None
        self.count = 0
        self.total = 0.

    def read(self, path):
        try:
            with path.open("rb") as stream:
                if os.fstat(stream.fileno()).st_size < self.offset:
                    self.__init__()
                stream.seek(self.offset)
                data = stream.read()
        except OSError:
            return math.nan
        end = data.rfind(b"\n") + 1
        self.offset += end
        for line in data[:end].decode("utf-8", errors="replace").splitlines():
            if not line.startswith("|"):
                continue
            fields = [field.strip() for field in line.strip("|").split("|")]
            if "Inner_Iter" in fields:
                self.indices = (fields.index("Inner_Iter"), fields.index("Time(sec)")) \
                    if fields.count("Time(sec)") == 1 else None
            elif self.indices and max(self.indices) < len(fields):
                iteration, duration = (number(fields[i]) for i in self.indices)
                if math.isfinite(iteration) and math.isfinite(duration) and duration >= 0:
                    self.total += duration
                    self.count += 1
        return self.total / self.count if self.count else math.nan


class RunData:
    def __init__(self, run):
        self.run = run
        self.streams = {}
        self.snapshots = {}
        self.screen_timings = {}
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
        config = read_config(directory / "config.cfg")
        return rows, cfd_columns(self.streams[path].header, config)

    def average_iteration_time(self, directory, config, rows, columns):
        if not rows:
            return math.nan, False
        reported = number(rows[-1].get(columns["mean_iteration_time"]))
        if math.isfinite(reported):
            return reported, False
        if columns["iteration_time"] is not None:
            durations = [number(row.get(columns["iteration_time"])) for row in rows]
            durations = [duration for duration in durations if math.isfinite(duration)]
            if durations:
                return sum(durations) / len(durations), True
        screen_fields = set(re.findall(r"[A-Z_]+", config_value(config, "SCREEN_OUTPUT").upper()))
        if "ITER_TIME" in screen_fields and "WALL_TIME" not in screen_fields:
            timing = self.screen_timings.setdefault(directory, ScreenTiming())
            return timing.read(directory / "su2.log"), True
        return math.nan, False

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
                                       ("boundary_conformity", "Boundary"),
                                       ("pure_interior_conformity", "Pure interior"))),
        ("Metric length error", (("global_edge_rms", "Edge RMS"), ("global_violation_rms", "Global violation RMS"),
                                 ("constrained_violation_rms", "Constrained violation RMS"),
                                 ("pure_interior_violation_rms", "Pure interior violation RMS"))),
        ("Metric mean ratio", (("metric_quality_min", "Minimum"), ("metric_quality_median", "Median"),
                               ("metric_quality_p05", "5th percentile"),
                               ("pure_interior_quality_min", "Pure interior minimum"))),
        ("Accepted operations", (("split_accepted", "Split"), ("collapse_accepted", "Collapse"),
                                 ("swap_accepted", "Swap"), ("relocation_accepted", "Relocate"))),
        ("Topology activity", (("topology_activity", "Topology activity"),)),
        ("Metric displacement", (("displacement_rms", "RMS"), ("displacement_p95", "95th percentile"))),
        ("Metric violations", (("frozen_boundary_violations", "Frozen boundary"),
                               ("geometrically_unavoidable_violations", "Unavoidable"),
                               ("unresolved_violations", "Unresolved"))),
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
        ("Boundary metric edge length", "length_bins", "boundary"),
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


def draw_rejections(fig, data, directory):
    rows = data.remeshing(directory)
    reasons = ("boundary", "topology", "geometry", "quality", "length", "support", "other")
    passes = [int(row["pass"]) for row in rows]
    operations = ("split", "collapse", "swap", "relocation")
    if rows and "baseline_geometry_verified" in rows[-1]:
        operations += ("boundary_split", "boundary_collapse", "interior_to_boundary")
        axes = list(fig.subplots(3, 3).flat)
        for axis in axes[len(operations):]:
            axis.remove()
    else:
        axes = list(fig.subplots(2, 2).flat)
    for axis, operation in zip(axes, operations):
        present = [(reason, [number(row.get(f"{operation}_rejected_{reason}")) for row in rows])
                   for reason in reasons]
        present = [(key, counts) for key, counts in present if any(count > 0 for count in counts)]
        if present:
            labels, counts = zip(*present)
            axis.stackplot(passes, *counts, labels=[label.capitalize() for label in labels], alpha=.8)
            axis.legend(fontsize=8, loc="upper right", ncol=2)
        else:
            axis.text(.5, .5, "No recorded rejections", ha="center", transform=axis.transAxes)
        axis.set(title=operation.replace("_", " ").capitalize(),
                 xlabel="Remeshing pass", ylabel="Rejected attempts")
        axis.grid(alpha=.2)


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
            "constrained_conformity": final.get("constrained_conformity"),
            "global_violation_rms": final.get("global_violation_rms"),
            "constrained_violation_rms": final.get("constrained_violation_rms"),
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
            "constrained_conformity": final["constrained_conformity"],
            "global_violation_rms": final["global_violation_rms"],
            "constrained_violation_rms": final["constrained_violation_rms"],
            "geometrically_unavoidable_violations": final.get("geometrically_unavoidable_violations"),
            "unresolved_violations": final.get("unresolved_violations"),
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
        ("Conforming edge fraction", (("conformity", "All"), ("boundary_conformity", "Boundary"))),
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
              ("distributions", draw_distributions), ("rejections", draw_rejections))


def format_figure(fig, title, *, live=False):
    fig.suptitle(title, x=0.065, y=0.99, ha="left", fontsize=13, fontweight="bold")
    fig.subplots_adjust(left=0.075, right=0.98, bottom=0.085,
                        top=0.79 if live else 0.90, wspace=0.35, hspace=0.62)


def save_figure(plt, destination, title, draw, *, formats):
    fig = plt.figure(figsize=(12, 8))
    try:
        draw(fig)
        format_figure(fig, title)
        for format in (item.lower() for item in formats):
            target = destination.with_suffix("." + format)
            temporary = target.with_suffix(f".{os.getpid()}.tmp")
            try:
                fig.savefig(temporary, format=format, dpi=200, bbox_inches="tight")
                temporary.replace(target)
            finally:
                temporary.unlink(missing_ok=True)
    finally:
        plt.close(fig)


def export_report(plt, data, scope, *, formats=WORKFLOW_DEFAULTS["FIGURE_FORMATS"]):
    save = partial(save_figure, plt, formats=formats)
    state = data.refresh_state()
    records = workflow_records(data)
    if not records and data.remeshing(data.run):
        destination = data.run / "monitoring"
        destination.mkdir(exist_ok=True)
        for name, draw in STEP_PLOTS[1:]:
            if name != "distributions" or data.snapshot(data.run):
                save(destination / name, name.title(), lambda fig: draw(fig, data, data.run))
        return
    last_cycle = int(state.get("completed_cycles", 0))
    if not state:
        schedule = re.findall(r"\d+", config_value(read_config(data.run / "adaptation.cfg"), "SUBITER"))
        for index, requested in enumerate(schedule, start=1):
            if sum(int(row["cycle"]) == index for row in records) != int(requested):
                break
            last_cycle = index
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
                if ((name != "cfd" and not data.remeshing(directory))
                        or (name == "distributions" and not data.snapshot(directory))):
                    continue
                save(destination / f"{directory.name}_{name}", f"{title} · {name.title()}",
                     lambda fig: draw(fig, data, directory))
        if steps:
            save(destination / "completed_solves", f"Cycle {cycle} · Completed CFD solves",
                 lambda fig: draw_workflow(fig, steps, x_key="global_step"))

    if scope in ("all", "workflow"):
        destination = data.run / "monitoring" / "workflow"
        destination.mkdir(parents=True, exist_ok=True)
        for row in records:
            if row["cycle"] == "0":
                directory = data.step_directory(row)
                save(destination / "baseline_cfd", "Baseline · CFD convergence",
                     lambda fig: draw_cfd(fig, data, directory))
        cycles = cycle_records(records, last_cycle)
        if cycles:
            with (destination / "cycle_summary.csv").open("w", encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(cycles[0]))
                writer.writeheader()
                writer.writerows(cycles)
            save(destination / "cycles", "Completed adaptation cycles", lambda fig: draw_workflow(fig, cycles))
        save(destination / "completed_solves", "Completed CFD solves",
             lambda fig: draw_workflow(fig, records, x_key="global_step"))


LIVE_VIEWS = ("CFD", "Remeshing")
RESIDUALS = (
    ("density", "Density", "#2763a5"),
    ("momentum_x", "X momentum", "#bf5c27"),
    ("momentum_y", "Y momentum", "#287861"),
    ("energy", "Energy", "#7a5596"),
)
REMESH_STATUS = {
    "pending": "Awaiting remeshing", "initial": "Ongoing remeshing",
    "running": "Ongoing remeshing", "converged": "Strict convergence",
    "stationary": "Stationary", "iteration_limit": "Iteration limit",
    "invalid_mesh": "Invalid mesh",
    "strict_convergence": "Strict convergence", "constrained_convergence": "Constrained convergence",
    "stagnation": "Stagnation", "numerical_failure": "Numerical failure",
    "interior_convergence": "Pure interior convergence",
}
CFD_STATUS = {
    "pending": "Awaiting CFD", "running": "Solving", "checking outputs": "Checking outputs",
    "converged_by_solver_report": "Converged by SU2",
    "iteration_limit_without_confirmed_convergence": "Iteration limit",
    "unconfirmed": "Unconfirmed",
}


def display_number(value, spec="g"):
    value = number(value)
    return format(value, spec) if math.isfinite(value) else "—"


def iteration_count(value, maximum):
    value = number(value)
    return f"{int(value) + 1:,} / {display_number(maximum, ',.0f')}" if math.isfinite(value) \
        else f"— / {display_number(maximum, ',.0f')}"


def live_state(data, steps):
    state = data.refresh_state()
    if state:
        return state
    if not steps:
        return {}
    # Completed runs created before phase logging can still be replayed.
    last = steps[-1]
    schedule = re.findall(r"\d+", config_value(read_config(data.run / "adaptation.cfg"), "SUBITER"))
    total = sum(map(int, schedule))
    completed = total and number(last.get("global_step")) == total and not (data.run / "failure.txt").exists()
    return {
        "stage": last.get("solver"), "cycle": last.get("cycle"), "subiteration": last.get("subiteration"),
        "step": last.get("global_step"), "directory": last["mesh_path"].rsplit("/", 1)[0],
        "phase": "complete" if completed else "recorded",
        "status": "completed" if completed else "recorded",
        "actual_nodes": last.get("actual_nodes"), "target_nodes": last.get("target_nodes"),
        "cfd_status": last.get("cfd_convergence_status"), "remeshing_status": last.get("remeshing_status"),
        "elapsed_seconds": sum(number(step.get("total_runtime_seconds")) for step in steps),
        "cfd_seconds": sum(number(step.get("cfd_runtime_seconds")) for step in steps),
        "flow_iteration_limit": last.get("flow_iteration_limit"),
    }


class LiveDashboard:
    """Two live plot layouts and a persistent status area."""

    def __init__(self, fig, data, *, follow=WORKFLOW_DEFAULTS["MONITOR_FOLLOW_PHASE"]):
        from matplotlib.widgets import Button

        self.fig, self.data = fig, data
        self.view = None
        self.pure_mode = False
        self.follow = follow
        self.axes = []
        self.legend_keys = None
        self.changed = None
        self.schedule = {}
        self.title = fig.text(.055, .968, "", va="top", weight="bold", color="#172b3b")
        self.context = fig.text(.055, .925, "", va="top", color="#3a5265")
        self.clock = fig.text(.965, .963, "", ha="right", va="top", color="#233d50")
        self.nodes = fig.text(.965, .924, "", ha="right", va="top", color="#233d50", weight="bold")
        self.indicators = [fig.text(.055 + column * .316, .817 - row * .049, "",
                                    va="top", color="#203949", linespacing=1.05)
                           for row in range(2) for column in range(3)]
        self.warning = fig.text(.055, .702, "", va="top", color="#8a3d16", weight="bold")
        self.buttons = []
        for index, label in enumerate(LIVE_VIEWS):
            area = fig.add_axes((.055 + index * .145, .843, .133, .041))
            button = Button(area, label, color="#edf1f4", hovercolor="#d7e6f2")
            button.on_clicked(lambda _, index=index: self.select(index))
            self.buttons.append(button)
        area = fig.add_axes((.799, .843, .166, .041))
        self.follow_button = Button(area, "Follow phase", color="#e2edf4", hovercolor="#d7e6f2")
        self.follow_button.on_clicked(lambda _: self.resume_following())
        for button in (*self.buttons, self.follow_button):
            for spine in button.ax.spines.values():
                spine.set_color("#b6c6d0")
                spine.set_linewidth(.7)
        fig.canvas.mpl_connect("resize_event", self.resize)
        self.resize()

    def resize(self, _event=None):
        width = self.fig.get_figwidth()
        size = min(11, max(7, width * .85))
        self.title.set_fontsize(min(17, size + 5))
        for artist in (self.context, self.clock, self.nodes, self.warning, *self.indicators):
            artist.set_fontsize(size)
        for button in (*self.buttons, self.follow_button):
            button.label.set_fontsize(size)

    def select(self, index):
        self.follow = False
        self.set_view(index)
        self.refresh()

    def resume_following(self):
        self.follow = True
        self.last_phase = None
        self.refresh()

    def set_view(self, index, *, pure=False):
        if index == self.view and pure == self.pure_mode:
            return
        from matplotlib.ticker import MaxNLocator

        self.view = index
        self.pure_mode = pure
        self.changed = None
        self.legend_keys = None
        for axis in self.axes:
            axis.remove()
        grids = self.fig.add_gridspec(2, 2, left=.075, right=.965, top=.585, bottom=.105,
                                     wspace=.28, hspace=.35, width_ratios=(1.22, 1))
        first = self.fig.add_subplot(grids[:, 0])
        last = self.fig.add_subplot(grids[1, 1], sharex=first)
        middle = self.fig.add_subplot(grids[0, 1], sharex=first)
        self.axes = (first, middle, last)
        self.curves = {}
        self.reference = None
        self.legend = None
        self.constrained_legend = None
        for axis in self.axes:
            axis.grid(alpha=.20)
            axis.xaxis.set_major_locator(MaxNLocator(nbins=6, integer=True))
        middle.tick_params(labelbottom=False)
        for axis in (first, last):
            axis.set_xlabel("SU2 iteration" if index == 0 else "Remeshing pass")
        if index == 0:
            first.set_ylabel("Conservative residual (SU2 log₁₀)")
            middle.set_ylabel("Lift coefficient")
            last.set_ylabel("Drag coefficient")
            for key, label, color in RESIDUALS:
                self.curves[key], = first.plot([], [], label=label, color=color, linewidth=1.6)
            self.curves["lift"], = middle.plot([], [], color="#2763a5", linewidth=1.6)
            self.curves["drag"], = last.plot([], [], color="#bf5c27", linewidth=1.6)
            self.reference = first.axhline(0., linewidth=1, linestyle=":", color="#4b5f6b",
                                           label="Density threshold", visible=False)
        else:
            first.set(ylabel="Conforming edge fraction", ylim=(0, 1.035))
            middle.set(ylabel="Metric mean ratio", ylim=(0, 1))
            last.set_ylabel("Metric violation RMS")
            series = (
                (first, "interior_conformity", "Interior", "#bf5c27", "-"),
                (first, "boundary_conformity", "Boundary", "#287861", "--"),
                (middle, "metric_quality_min", "Minimum", "#2763a5", "-"),
                (middle, "metric_quality_p05", "5th percentile", "#287861", "--"),
                (middle, "metric_quality_median", "Median", "#bf5c27", "-."),
                (last, "global_violation_rms", "Global", "#7a5596", "-"),
                (last, "constrained_violation_rms", "Constrained", "#157c80", "--"),
            )
            if pure:
                series = (
                    (first, "global_conformity", "Global", "#777777", "--"),
                    (first, "pure_interior_conformity", "Pure interior", "#2763a5", "-"),
                    (middle, "pure_interior_quality_min", "Interior min", "#2763a5", "-"),
                    (middle, "pure_interior_quality_p05", "Interior p5", "#287861", "--"),
                    (middle, "pure_interior_quality_median", "Interior median", "#bf5c27", "-."),
                    (middle, "metric_quality_min", "Global min", "#777777", ":"),
                    (last, "global_violation_rms", "Global", "#7a5596", "-"),
                    (last, "pure_interior_violation_rms", "Pure interior", "#2763a5", "--"),
                )
            for axis, key, label, color, linestyle in series:
                self.curves[key], = axis.plot([], [], label=label, color=color, linestyle=linestyle,
                                              linewidth=1.6)
            first.axhline(1., linewidth=1, linestyle=":", color="#4b5f6b", label="Strict conformity")
            self.reference = middle.axhline(0., linewidth=1, linestyle=":", color="#4b5f6b",
                                            label="Final threshold", visible=False)
            first.legend(loc="lower left", bbox_to_anchor=(0, 1.015), fontsize=9, ncol=3)
            middle.legend(loc="lower left", bbox_to_anchor=(0, 1.015), fontsize=8 if pure else 9,
                          ncol=3 if pure else 2, columnspacing=.7, handlelength=1.5)
        for button_index, button in enumerate(self.buttons):
            color = "#cadfee" if button_index == index else "#edf1f4"
            button.color = color
            button.ax.set_facecolor(color)
            button.label.set_weight("bold" if button_index == index else "normal")

    def update_curves(self, rows, keys, iteration, threshold):
        points = [number(row.get(iteration)) for row in rows]
        for key, artist in self.curves.items():
            artist.set_data(points, [number(row.get(keys.get(key))) for row in rows])
        self.reference.set_visible(math.isfinite(threshold))
        self.reference.set_ydata((threshold, threshold))
        if self.view == 0:
            legend = tuple(artist for key, artist in self.curves.items()
                           if key not in ("lift", "drag") and keys.get(key))
            if self.reference.get_visible():
                legend = (*legend, self.reference)
            if legend != self.legend_keys:
                if self.legend is not None:
                    self.legend.remove()
                    self.legend = None
                if legend:
                    self.legend = self.axes[0].legend(handles=legend, loc="lower left",
                                                      bbox_to_anchor=(0, 1.015), fontsize=9, ncol=3)
                self.legend_keys = legend
            for axis in self.axes:
                axis.relim(visible_only=True)
                axis.autoscale_view()
        else:
            residual = "pure_interior_violation_rms" if self.pure_mode else "constrained_violation_rms"
            constrained = any(math.isfinite(value)
                              for value in self.curves[residual].get_ydata())
            if constrained != self.constrained_legend:
                handles = [self.curves["global_violation_rms"]]
                if constrained:
                    handles.append(self.curves[residual])
                self.axes[2].legend(handles=handles, loc="upper right", fontsize=9)
                self.constrained_legend = constrained
            if math.isfinite(threshold) and self.legend_keys is None:
                self.axes[1].legend(loc="lower left", bbox_to_anchor=(0, 1.015),
                                    fontsize=8 if self.pure_mode else 9,
                                    ncol=3 if self.pure_mode else 2, columnspacing=.7, handlelength=1.5)
                self.legend_keys = True
            self.axes[0].set_xlim(-.25, max(1., points[-1] + .25) if points else 1.)
            self.axes[2].relim(visible_only=True)
            self.axes[2].autoscale_view(scalex=False)

    def refresh(self):
        data = self.data
        steps = data.steps()
        state = live_state(data, steps)
        directory = data.run / state.get("directory", ".")
        if not self.schedule:
            config = read_config(data.run / "adaptation.cfg")
            cycles = re.findall(r"\d+", config_value(config, "SUBITER"))
            if config:
                self.schedule = dict(cycles=len(cycles), steps=sum(map(int, cycles)),
                                     passes=config_value(config, "REMESH_MAX_ITER"))
        phase = state.get("phase", "awaiting workflow")
        preferred = 1 if phase in ("extraction", "metric construction", "remeshing") else 0
        if phase == "post-processing" and state.get("cfd_status") in (None, "pending"):
            preferred = 1
        if not state and not (data.run / "baseline").is_dir():
            preferred = 1
        if self.view is None or (self.follow and phase != getattr(self, "last_phase", None)):
            self.set_view(preferred)
        self.last_phase = phase
        self.follow_button.label.set_text("Following phase" if self.follow else "Follow phase")

        remesh_rows = data.remeshing(directory)
        last_pass = remesh_rows[-1] if remesh_rows else {}
        ongoing_phase = state.get("status") == "running"
        extra = 0.
        run_status = state.get("status")
        if ongoing_phase:
            try:
                os.kill(state["pid"], 0)
            except (KeyError, ProcessLookupError):
                run_status = "producer exited"
            except PermissionError:
                pass
            if run_status == "running":
                extra = max(0., time.time() - state["updated_at"])
        active_remeshing_time = number(last_pass.get("remeshing_seconds")) if phase == "remeshing" else math.nan
        if ongoing_phase and math.isfinite(active_remeshing_time):
            extra = max(extra, active_remeshing_time)
        total = number(state.get("elapsed_seconds")) + extra
        cfd_seconds = number(state.get("cfd_seconds")) + (extra if phase == "CFD" else 0.)
        remesh_seconds = number(state.get("remeshing_seconds", last_pass.get("remeshing_seconds")))
        if math.isfinite(active_remeshing_time):
            remesh_seconds += active_remeshing_time
        stage = state.get("stage") or last_pass.get("stage") or "—"
        cycle = state.get("cycle", last_pass.get("cycle", "—"))
        total_cycles = state.get("total_cycles") or self.schedule.get("cycles") or "—"
        step = state.get("step", "—")
        total_steps = state.get("total_steps") or self.schedule.get("steps") or "—"
        phase_text = phase if phase == "CFD" else phase.capitalize()
        if not state and last_pass:
            phase_text = "Remeshing" if last_pass["status"] in ("initial", "running") else "Recorded remesh"
        if run_status in ("failed", "interrupted", "producer exited"):
            phase_text += f" · {run_status.capitalize()}"
        self.title.set_text(f"{data.run.name}  ·  {stage}")
        context = f"Cycle {cycle}/{total_cycles}    Step {step}/{total_steps}" if state else f"Cycle {cycle}"
        self.context.set_text(f"{context}    {phase_text}")
        self.clock.set_text(f"Total {display_number(total, ',.1f')} s    "
                            f"CFD {display_number(cfd_seconds, ',.1f')} s    "
                            f"Remeshing {display_number(remesh_seconds, ',.1f')} s")
        nodes = last_pass.get("actual_nodes") or state.get("actual_nodes")
        target = last_pass.get("target_nodes") or state.get("target_nodes")
        self.nodes.set_text(f"Vertices {display_number(nodes, ',.0f')} / "
                            f"{display_number(target, ',.0f')} target")

        if self.view == 0:
            rows, columns = data.cfd(directory)
            last = rows[-1] if rows else {}
            config = read_config(directory / "config.cfg")
            latest = lambda field: last.get(columns[field])
            limit = state.get("flow_iteration_limit") or config_value(config, "ITER")
            duration, sampled = data.average_iteration_time(directory, config, rows, columns)
            chosen_moment = next(((label, latest(key)) for key, label in
                                  (("moment_z", "CMz"), ("moment_y", "CMy"), ("moment_x", "CMx"))
                                  if math.isfinite(number(latest(key)))), ("Moment", None))
            cfl = display_number(latest("cfl_avg"), ".4g")
            if cfl == "—" and (latest("cfl_min") or latest("cfl_max")):
                cfl = f"{display_number(latest('cfl_min'), '.4g')}–{display_number(latest('cfl_max'), '.4g')}"
            status = CFD_STATUS.get(state.get("cfd_status"), "Awaiting CFD")
            strategy = state.get("initialization_strategy")
            if strategy in {"warm restart", "cold start"}:
                status += f" · {strategy.capitalize()}"
            if state.get("transfer_seconds") is not None:
                status += f"\nTransfer {display_number(state['transfer_seconds'], '.2f')} s"
            elif state.get("transfer_status") in {"running", "failed"}:
                status += f"\nTransfer {state['transfer_status']}"
            values = (
                f"Iterations  {iteration_count(latest('iteration'), limit)}",
                f"CFL  {cfl}",
                f"Iteration time  {display_number(duration, '.3g')} s {'(sample mean)' if sampled else '(mean)'}",
                f"Residuals  ρ {display_number(latest('density'), '.2f')}    ρu {display_number(latest('momentum_x'), '.2f')}\n"
                f"                   ρv {display_number(latest('momentum_y'), '.2f')}    ρE {display_number(latest('energy'), '.2f')}",
                f"{chosen_moment[0]}  {display_number(chosen_moment[1], '.5g')}",
                status,
            )
            self.warning.set_text("")
            threshold = number(config_value(config, "CONV_RESIDUAL_MINVAL")) \
                if "RMS_DENSITY" in config_value(config, "CONV_FIELD") else math.nan
            revision = data.streams[directory / "history.csv"].revision
            signature = (directory, revision, str(threshold))
            if signature != self.changed:
                self.update_curves(rows, columns, columns["iteration"], threshold)
        else:
            self.set_view(1, pure="pure_interior_quality_min" in last_pass)
            limit = state.get("max_passes") or last_pass.get("max_passes") or self.schedule.get("passes")
            status = state.get("remeshing_status") or last_pass.get("status")
            if status == "running" and last_pass.get("status") in (
                    "stationary", "iteration_limit", "converged", "strict_convergence",
                    "constrained_convergence", "interior_convergence", "stagnation"):
                status = last_pass["status"]
            if run_status in ("interrupted", "producer exited") and status in ("running", "initial"):
                status = run_status
            adaptive = "baseline_geometry_verified" in last_pass
            boundary_counts = (
                f"Boundary vertices  {display_number(last_pass.get('permanent_boundary_vertices'), ',.0f')} fixed"
                f" / {display_number(last_pass.get('adaptive_boundary_vertices'), ',.0f')} adaptive"
            ) if adaptive else f"Node budget  {display_number(last_pass.get('relative_node_budget_error'), '+.2%')}    " \
                f"Activity  {display_number(last_pass.get('topology_activity'), '.3f')}"
            violations = (
                f"Violations  {display_number(last_pass.get('geometrically_unavoidable_violations'), ',.0f')} unavoidable"
                f" / {display_number(last_pass.get('unresolved_violations'), ',.0f')} unresolved"
            ) if adaptive else f"Latest pass  {display_number(last_pass.get('pass_seconds'), '.2f')} s    " \
                f"Frozen violations  {display_number(last_pass.get('frozen_boundary_violations'), ',.0f')}"
            values = (
                f"Pass  {last_pass.get('pass', '—')} / {display_number(limit, '.0f')}  ·  "
                f"{REMESH_STATUS.get(status, str(status or 'Awaiting remeshing').capitalize())}",
                f"Interior  {display_number(last_pass.get('interior_conformity'), '.1%')}    "
                f"Boundary  {display_number(last_pass.get('boundary_conformity'), '.1%')}",
                f"Quality min  {display_number(last_pass.get('metric_quality_min'), '.3f')}    "
                f"median  {display_number(last_pass.get('metric_quality_median'), '.3f')}",
                boundary_counts, violations,
                f"Pass  {display_number(last_pass.get('pass_seconds'), '.2f')} s    "
                f"Remesh  {display_number(last_pass.get('remeshing_seconds'), ',.1f')} s" if adaptive else
                f"Current remesh  {display_number(last_pass.get('remeshing_seconds'), ',.1f')} s",
            )
            if self.pure_mode:
                values = (
                    values[0],
                    f"Interior quality min  {display_number(last_pass.get('pure_interior_quality_min'), '.3f')}",
                    f"Interior max violation  {display_number(last_pass.get('pure_interior_violation_max'), '.3f')}",
                    f"Global quality min  {display_number(last_pass.get('metric_quality_min'), '.3f')}",
                    f"Unresolved marked edges  {display_number(last_pass.get('unresolved_marked_boundary_violations'), ',.0f')}",
                    f"Interior assessed  {display_number(last_pass.get('pure_interior_quality_fraction'), '.1%')} triangles"
                    f" / {display_number(last_pass.get('pure_interior_edge_fraction'), '.1%')} edges",
                )
            if last_pass.get("boundary_relocation_attempted") not in (None, "", "0", 0):
                values = (*values[:-1], f"{values[-1]}\nBoundary moves  "
                          f"{last_pass['boundary_relocation_accepted']}/{last_pass['boundary_relocation_attempted']}")
            frozen = number(last_pass.get("frozen_boundary_violations"))
            warning = f"Strict convergence impossible · {int(frozen):,} frozen edges violate the length thresholds." \
                if frozen > 0 else ""
            infeasible = number(last_pass.get("infeasible_baseline_segments"))
            if infeasible > 0:
                warning = f"Strict convergence infeasible · {int(infeasible):,} baseline segments have no valid subdivision."
            if status == "invalid_mesh":
                warning = "Invalid mesh · An existing mesh validity check failed."
            elif status == "numerical_failure":
                warning = "Numerical failure · Review the run failure report."
            elif status == "interior_convergence":
                warning = "Pure interior convergence · Boundary-adjacent metric defects may remain."
            self.warning.set_text(warning)
            threshold = number(last_pass.get("quality_threshold"))
            signature = (directory, len(remesh_rows), str(threshold))
            if signature != self.changed:
                self.update_curves(remesh_rows, {key: key for key in self.curves}, "pass", threshold)
        self.changed = signature
        for artist, value in zip(self.indicators, values):
            artist.set_text(value)
        if self.fig.stale:
            self.fig.canvas.draw_idle()
        return True


def show_live(plt, data, interval, *, follow):
    plt.rcParams.update({"font.size": 11, "axes.labelsize": 11, "xtick.labelsize": 10,
                         "ytick.labelsize": 10})
    fig = plt.figure(figsize=(13.2, 7.6), facecolor="#fcfdfe")
    fig.canvas.manager.set_window_title("CFD adaptation monitor")
    dashboard = LiveDashboard(fig, data, follow=follow)
    dashboard.refresh()
    timer = fig.canvas.new_timer(interval=round(interval * 1000))
    timer.add_callback(dashboard.refresh)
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
    parser.add_argument("--interval", type=float, help="Standalone live refresh interval in seconds (default: 2).")
    parser.add_argument("--configured", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if not args.run.is_dir() or (args.interval is not None and
                                (not math.isfinite(args.interval) or args.interval <= 0)):
        parser.error("Supply an existing directory and a finite, positive refresh interval.")
    if args.export not in (None, "all", "workflow") and not (
            args.export.isdecimal() and int(args.export) > 0):
        parser.error("Export scope must be a positive cycle number, workflow, or all.")
    settings = WORKFLOW_DEFAULTS
    if args.configured:
        manifest = args.run / "run_manifest.json"
        settings = read_json(manifest).get("workflow_settings")
        if settings is None:
            parser.error(f"Missing resolved workflow settings in {manifest}.")
    interval = args.interval if args.interval is not None else settings["MONITOR_REFRESH_INTERVAL"]

    import matplotlib

    if args.export:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "pdf.fonttype": 42, "lines.linewidth": 1.3})
    data = RunData(args.run)
    if args.export:
        export_report(plt, data, args.export, formats=settings["FIGURE_FORMATS"])
        print(f"Convergence figures saved for {args.export}: {args.run / 'monitoring'}", flush=True)
    elif "agg" == matplotlib.get_backend().casefold() or matplotlib.get_backend().casefold() in (
            "pdf", "svg", "ps", "cairo", "template"):
        print("Live monitoring requires an interactive Matplotlib backend. Use --export for headless figures.",
              file=sys.stderr, flush=True)
        return 1
    else:
        try:
            show_live(plt, data, interval, follow=settings["MONITOR_FOLLOW_PHASE"])
        except (ImportError, OSError, RuntimeError) as error:
            print(f"Live monitoring unavailable: {error}", file=sys.stderr, flush=True)
            return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
