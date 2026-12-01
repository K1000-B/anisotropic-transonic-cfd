"""Parse and resolve case-owned workflow settings independently of the solver."""

import csv
import math
from pathlib import Path
import re


LEGACY_SWITCHES = (
    "WARM_RESTART", "BOUNDARY_ADAPTATION", "BOUNDARY_RELOCATION",
    "REMESH_PRACTICAL_CONVERGENCE", "REMESH_INTERIOR_CONVERGENCE",
)
WORKFLOW_DEFAULTS = {
    **dict.fromkeys(LEGACY_SWITCHES, True),
    "MONITOR": False,
    "MONITOR_REFRESH_INTERVAL": 2.,
    "MONITOR_FOLLOW_PHASE": True,
    "EXPORT_FIGURES": True,
    "EXPORT_DETAILED_FIGURES": True,
    "FIGURE_FORMATS": ("PNG", "PDF"),
    "SAVE_MESH_PLOTS": True,
    "MESH_PLOT_FOCUS_MARKER": None,
    "SAVE_PVD": True,
    "SAVE_REMESHING_HISTORY": True,
    "SAVE_DISTRIBUTIONS": True,
    "STREAM_SOLVER_LOG": True,
}
WORKFLOW_KEYS = {*WORKFLOW_DEFAULTS, "MPI_RANKS"}
REQUIRES = (
    ("BOUNDARY_RELOCATION", "BOUNDARY_ADAPTATION"),
    ("REMESH_PRACTICAL_CONVERGENCE", "BOUNDARY_ADAPTATION"),
    ("REMESH_INTERIOR_CONVERGENCE", "REMESH_PRACTICAL_CONVERGENCE"),
    ("EXPORT_DETAILED_FIGURES", "EXPORT_FIGURES"),
    ("SAVE_DISTRIBUTIONS", "SAVE_REMESHING_HISTORY"),
)


def read_assignments(config_path):
    """Read single-line SU2-style assignments, retaining the original text."""
    text = Path(config_path).read_text(encoding="utf-8-sig")
    values = {}
    for number, original in enumerate(text.splitlines(), 1):
        line = original.split("%", 1)[0].strip()
        if not line:
            continue
        key, separator, value = line.partition("=")
        key, value = key.strip(), value.strip()
        if not separator or not re.fullmatch(r"[A-Z][A-Z0-9_]*", key) or not value:
            raise ValueError(f"{config_path}:{number}: malformed assignment for {key!r}.")
        if key in values:
            raise ValueError(f"{config_path}:{number}: duplicate active parameter {key}.")
        values[key] = value
    return text, values


def value_tokens(value):
    """Split one scalar/list value, respecting quoted strings and commas."""
    if value.startswith("("):
        if not value.endswith(")"):
            raise ValueError(f"Unclosed parameter list: {value}")
        value = value[1:-1].strip()
    elif "(" in value or ")" in value:
        raise ValueError(f"Malformed parameter value: {value}")
    tokens = next(csv.reader([value], skipinitialspace=True, strict=True))
    tokens = [token.strip() for token in tokens]
    if not tokens or any(not token or "(" in token or ")" in token for token in tokens):
        raise ValueError(f"Empty or malformed parameter value: {value}")
    return tokens


def parse_boolean(value):
    if value.upper() not in ("YES", "NO"):
        raise ValueError("expected YES or NO")
    return value.upper() == "YES"


def read_workflow_options(path):
    """Parse explicitly supplied configuration options, with no implicit precedence."""
    _, raw = read_assignments(path)
    options = {}
    for key, value in raw.items():
        try:
            if key not in WORKFLOW_KEYS:
                raise ValueError("unknown workflow parameter")
            if isinstance(WORKFLOW_DEFAULTS.get(key), bool):
                options[key] = parse_boolean(value)
            elif key == "MPI_RANKS":
                if not re.fullmatch(r"[+]?\d+", value) or not 1 <= int(value) <= 2**31 - 1:
                    raise ValueError("expected an integer from 1 to 2147483647")
                options[key] = int(value)
            elif key == "MONITOR_REFRESH_INTERVAL":
                interval = float(value)
                if not math.isfinite(interval) or not .001 <= interval <= (2**31 - 1)/1000:
                    raise ValueError("expected a finite interval from 0.001 to 2147483.647 seconds")
                options[key] = interval
            elif key == "FIGURE_FORMATS":
                formats = tuple(token.upper() for token in value_tokens(value))
                if (not value.startswith("(") or len(set(formats)) != len(formats)
                        or any(item not in ("PNG", "PDF") for item in formats)):
                    raise ValueError("expected a tuple of distinct PNG and/or PDF formats")
                options[key] = formats
            elif key == "MESH_PLOT_FOCUS_MARKER":
                names = value_tokens(value)
                if value.startswith("(") or len(names) != 1:
                    raise ValueError("expected one marker name")
                options[key] = None if value.upper() == "NONE" else names[0]
        except (ValueError, csv.Error) as error:
            raise ValueError(f"{path}: {key}: {error}.") from error
    return options


def resolve_workflow_settings(path, adaptation_path, legacy, *, default_mpi_ranks, solver, monitor=None):
    """Use workflow.cfg as authority, with a separate historical invocation mode."""
    settings = {"MPI_RANKS": default_mpi_ranks, **WORKFLOW_DEFAULTS,
                "WARM_RESTART": solver == "EULER"}
    if path is None:
        settings.update(legacy)
        if monitor is not None:
            settings["MONITOR"] = monitor
        settings["WARM_RESTART"] &= solver == "EULER"
        explicit = {}
        print("Legacy invocation: add workflow.cfg as the fourth path. Move any workflow "
              "switches out of adaptation.cfg.", flush=True)
    else:
        if monitor is not None:
            raise ValueError(f"{path}: set MONITOR in workflow.cfg and remove --monitor/--no-monitor.")
        explicit = read_workflow_options(path)
        settings.update(explicit)
        if settings["WARM_RESTART"] and solver != "EULER":
            raise ValueError(f"{path}: WARM_RESTART=YES requires SOLVER=EULER in config.cfg.")
    for child, parent in REQUIRES:
        if not settings[parent]:
            if explicit.get(child):
                raise ValueError(f"{path}: {child}=YES requires {parent}=YES.")
            settings[child] = False
    if path is not None and legacy:
        for key, value in legacy.items():
            if value != explicit.get(key, settings[key]):
                raise ValueError(
                    f"{adaptation_path}: legacy {key} conflicts with {path}. "
                    "Set the intended value in workflow.cfg and remove the legacy assignment."
                )
        print(f"{adaptation_path}: remove the redundant legacy workflow switches "
              f"{', '.join(sorted(legacy))}. Settings are taken from {path}.", flush=True)
    return settings


def write_resolved_settings(path, settings):
    """Write a self-contained workflow.cfg for historical invocations."""
    with path.open("x", encoding="utf-8") as stream:
        stream.write("% Resolved workflow settings\n")
        for key, value in settings.items():
            if isinstance(value, bool):
                value = "YES" if value else "NO"
            elif isinstance(value, tuple):
                value = "(" + ", ".join(value) + ")"
            elif value is None:
                value = "NONE"
            elif isinstance(value, str):
                value = '"' + value.replace('"', '""') + '"'
            stream.write(f"{key} = {value}\n")
