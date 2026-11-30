"""Configuration, orchestration and numerical compatibility checks."""

import csv
from contextlib import ExitStack, redirect_stdout
from hashlib import sha256
import io
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from benchmark_remesher import ROOT, square

sys.path.insert(0, str(ROOT / "03_adaptive_workflow"))
import adaptive_workflow as workflow
import mesh_adaptation as remesher
import workflow_monitor as monitor
from workflow_settings import read_workflow_options, resolve_workflow_settings


CASE = next((ROOT / "04_euler_simulations").glob("*/workflow.cfg")).parent
TEMPLATE = ROOT / "03_adaptive_workflow" / "workflow.cfg"
SCHEDULE = """SUBITER = (1)
BUDGET = (100)
FLOW_ITER = (10)
SENSOR = ("Mach")
CHORD = 1.0
HMAX = 10
HMINS = (1e-4)
P_NORMS = (2.0)
ARMAXS = (100)
EPSILON = 1e-8
COLLAPSE_THRESHOLD = .707
SPLIT_THRESHOLD = 1.41
REMESH_MAX_ITER = 3
"""


class WorkflowConfigurationTests(unittest.TestCase):
    def setUp(self):
        work = self.enterContext(TemporaryDirectory())
        self.root = Path(work)
        self.path = self.root / "workflow.cfg"
        self.adaptation = self.root / "adaptation.cfg"
        self.adaptation.write_text(SCHEDULE)

    def resolve(self, path, *, legacy=None, monitor_flag=None):
        with redirect_stdout(io.StringIO()):
            return resolve_workflow_settings(path, self.adaptation, legacy or {},
                                             default_mpi_ranks=4, solver="EULER", monitor=monitor_flag)

    def test_sample_and_parser_comments_types_and_defaults(self):
        settings = self.resolve(TEMPLATE)
        self.assertEqual(settings["MPI_RANKS"], 4)
        self.assertFalse(settings["MONITOR"])
        self.assertEqual(settings["FIGURE_FORMATS"], ("PNG", "PDF"))
        self.path.write_text('MPI_RANKS = +6 % count\nMONITOR=yes\nMONITOR_REFRESH_INTERVAL=.25\n'
                             'MESH_PLOT_FOCUS_MARKER = "custom wall"\nFIGURE_FORMATS=( pdf )\n')
        settings = self.resolve(self.path)
        self.assertEqual((settings["MPI_RANKS"], settings["MONITOR_REFRESH_INTERVAL"]), (6, .25))
        self.assertTrue(settings["MONITOR"])
        self.assertEqual(settings["MESH_PLOT_FOCUS_MARKER"], "custom wall")
        self.assertEqual(settings["FIGURE_FORMATS"], ("PDF",))
        self.assertEqual(workflow.read_adaptation_config(self.adaptation)["P_NORMS"], [2])

    def test_rejects_invalid_workflow_options_with_path(self):
        cases = (
            ("NO_SUCH_OPTION", "NO_SUCH_OPTION=1"),
            ("MONITOR", "MONITOR=YES\nMONITOR=NO"),
            ("MONITOR", "MONITOR=T"),
            ("MPI_RANKS", "MPI_RANKS=0"),
            ("MPI_RANKS", "MPI_RANKS=4.0"),
            ("MONITOR_REFRESH_INTERVAL", "MONITOR_REFRESH_INTERVAL=NaN"),
            ("MONITOR_REFRESH_INTERVAL", "MONITOR_REFRESH_INTERVAL=-2"),
            ("FIGURE_FORMATS", "FIGURE_FORMATS=(SVG)"),
            ("FIGURE_FORMATS", "FIGURE_FORMATS=(PNG,png)"),
            ("FIGURE_FORMATS", "FIGURE_FORMATS=PNG"),
        )
        for key, text in cases:
            with self.subTest(text=text):
                self.path.write_text(text)
                with self.assertRaisesRegex(ValueError, f"workflow.cfg.*{key}"):
                    read_workflow_options(self.path)

    def test_feature_dependencies_resolve_defaults_and_reject_explicit_conflicts(self):
        for parent, child in (
            ("BOUNDARY_ADAPTATION", "BOUNDARY_RELOCATION"),
            ("BOUNDARY_ADAPTATION", "REMESH_PRACTICAL_CONVERGENCE"),
            ("REMESH_PRACTICAL_CONVERGENCE", "REMESH_INTERIOR_CONVERGENCE"),
            ("EXPORT_FIGURES", "EXPORT_DETAILED_FIGURES"),
            ("SAVE_REMESHING_HISTORY", "SAVE_DISTRIBUTIONS"),
        ):
            with self.subTest(child=child):
                self.path.write_text(f"{parent}=NO\n")
                self.assertFalse(self.resolve(self.path)[child])
                self.path.write_text(f"{parent}=NO\n{child}=YES\n")
                with self.assertRaisesRegex(ValueError, f"workflow.cfg.*{child}.*{parent}"):
                    self.resolve(self.path)

    def test_legacy_settings_and_conflicts(self):
        legacy = {"WARM_RESTART": False, "BOUNDARY_ADAPTATION": False}
        effective = self.resolve(None, legacy=legacy, monitor_flag=True)
        self.assertTrue(effective["MONITOR"])
        self.assertFalse(effective["WARM_RESTART"])
        self.assertFalse(effective["REMESH_PRACTICAL_CONVERGENCE"])
        self.path.write_text("WARM_RESTART=NO\nBOUNDARY_ADAPTATION=NO")
        self.assertFalse(self.resolve(self.path, legacy=legacy)["BOUNDARY_RELOCATION"])
        with self.assertRaisesRegex(ValueError, "workflow.cfg.*MONITOR"):
            self.resolve(self.path, monitor_flag=False)
        self.path.write_text("WARM_RESTART=YES")
        with self.assertRaisesRegex(ValueError, "adaptation.cfg.*WARM_RESTART.*workflow.cfg"):
            self.resolve(self.path, legacy=legacy)

    def test_files_validate_before_docker_preflight(self):
        self.path.write_text("MPI_RANKS=0")
        native = self.root / "config.cfg"
        native.write_text("SOLVER=EULER\n")
        with patch.object(workflow, "inspect_container") as docker:
            with self.assertRaisesRegex(ValueError, "workflow.cfg.*MPI_RANKS"):
                workflow.adaptive_workflow(CASE / "baseline.su2", native, self.adaptation, self.path)
            self.path.write_text("")
            native.write_text("SOLVER=EULER\nOUTPUT_FILES=(RESTART_ASCII, PARAVIEW)\nOUTPUT_WRT_FREQ=(2)")
            with self.assertRaisesRegex(ValueError, "config.cfg.*OUTPUT_WRT_FREQ"):
                workflow.adaptive_workflow(CASE / "baseline.su2", native, self.adaptation, self.path)
            native.write_text("SOLVER=EULER\n")
            self.adaptation.write_text(SCHEDULE.replace("CHORD = 1.0\n", ""))
            with self.assertRaisesRegex(ValueError, "adaptation.cfg.*CHORD"):
                workflow.adaptive_workflow(CASE / "baseline.su2", native, self.adaptation, self.path)
            docker.assert_not_called()

    def test_configured_monitor_and_standalone_replay(self):
        settings = self.resolve(TEMPLATE)
        settings.update(FIGURE_FORMATS=["PDF"], MONITOR_REFRESH_INTERVAL=.25, MONITOR_FOLLOW_PHASE=False)
        (self.root / "run_manifest.json").write_text(json.dumps({"workflow_settings": settings}))
        with (patch.object(monitor, "export_report") as export,
              patch.object(sys, "argv", ["workflow_monitor.py", str(self.root), "--configured", "--export"]),
              redirect_stdout(io.StringIO())):
            self.assertEqual(monitor.main(), 0)
            self.assertEqual(export.call_args.kwargs["formats"], ["PDF"])
        with (patch.object(monitor, "export_report") as export,
              patch.object(sys, "argv", ["workflow_monitor.py", str(self.root), "--export"]),
              redirect_stdout(io.StringIO())):
            self.assertEqual(monitor.main(), 0)
            self.assertEqual(export.call_args.kwargs["formats"], ("PNG", "PDF"))
        with (patch("matplotlib.get_backend", return_value="MacOSX"),
              patch.object(monitor, "show_live") as display,
              patch.object(sys, "argv", ["workflow_monitor.py", str(self.root), "--configured"])):
            self.assertEqual(monitor.main(), 0)
            self.assertEqual(display.call_args.args[2], .25)
            self.assertIs(display.call_args.kwargs["follow"], False)

    def run_case(self, output, path, *, real_remesh=False):
        output.mkdir()
        arrays = square(8)
        points, triangles, edges, tags = (arrays[key] for key in
                                           ("points", "triangles", "boundary_edges", "boundary_tags"))
        initial = output / "source.su2"
        remesher.write_su2(initial, points, triangles, edges, tags)

        def verified(_mesh, directory, _sensor, _iterations):
            return (directory / "restart_flow.csv", directory / "flow.vtu",
                    {"cfd_convergence_status": "test_outcome"})

        def adapted(**kwargs):
            kwargs["on_remeshing"]()
            kwargs["output_path"].write_bytes(initial.read_bytes())
            return "iteration_limit"

        def extract(_mesh, _restart, _field, destination):
            np.savez(destination, **arrays)

        def transfer(_mesh, _source, _target, restart, _gamma, diagnostics):
            restart.touch()
            diagnostics["transfer_seconds"] = 0.

        def capture_metric(points, triangles, metric):
            tensors.append(sha256(metric.tobytes()).hexdigest())
            return build_metric(points, triangles, metric)

        def trace(method, label):
            def call(instance, identifier, *args):
                result = method(instance, identifier, *args)
                decisions.append((label, identifier, result))
                return result
            return call

        tensors, decisions = [], []
        build_metric = remesher.build_metric_field
        with ExitStack() as stack:
            stack.enter_context(redirect_stdout(io.StringIO()))
            for name, kwargs in {
                    "inspect_container": {"return_value": {"State": {"Running": False}}},
                    "host_to_container_path": {},
                    "resolve_case_directory": {"return_value": output},
                    "plot_mesh": {},
                    "run_simulation": {},
                    "resolve_sensor_name": {"return_value": "Mach"},
                    "extract_solution": {"side_effect": extract},
                    "verify_cfd_outputs": {"side_effect": verified},
                    "transfer_euler_restart": {"side_effect": transfer},
                    "verify_restart_log": {},
            }.items():
                stack.enter_context(patch.object(workflow, name, **kwargs))
            stack.enter_context(patch.object(workflow.WorkflowProgress, "launch"))
            if real_remesh:
                stack.enter_context(patch.object(remesher, "build_metric_field", side_effect=capture_metric))
                for method in ("split", "collapse", "swap", "relocate"):
                    stack.enter_context(patch.object(remesher.Remesher, method,
                                                    trace(getattr(remesher.Remesher, method), method)))
                boundary_move = remesher._relocate_boundary
                def capture_boundary(instance, identifier, neighbours):
                    result = boundary_move(instance, identifier, neighbours)
                    decisions.append(("relocate_boundary", identifier, result))
                    return result
                stack.enter_context(patch.object(remesher, "_relocate_boundary", capture_boundary))
            else:
                stack.enter_context(patch.object(workflow, "mesh_adaptation", side_effect=adapted))
            run = workflow.adaptive_workflow(initial, CASE / "config.cfg", self.adaptation, path)
            return (run, workflow.run_simulation.call_args_list, workflow.WorkflowProgress.launch.call_args_list,
                    workflow.mesh_adaptation.call_args if not real_remesh else None, tensors, decisions)

    def test_execution_settings_apply_to_both_solves_and_retained_inputs(self):
        self.path.write_text("""MPI_RANKS=7
MONITOR=YES
MONITOR_REFRESH_INTERVAL=.4
MONITOR_FOLLOW_PHASE=NO
WARM_RESTART=NO
BOUNDARY_ADAPTATION=NO
STREAM_SOLVER_LOG=NO
EXPORT_DETAILED_FIGURES=NO
FIGURE_FORMATS=(PDF)
SAVE_MESH_PLOTS=NO
SAVE_PVD=NO
SAVE_REMESHING_HISTORY=NO
""")
        run, solvers, monitors, adapted, *_ = self.run_case(self.root / "configured", self.path)
        manifest = json.loads((run / "run_manifest.json").read_text())
        self.assertEqual(manifest["mpi_processes"], 7)
        self.assertEqual(manifest["workflow_settings"]["MONITOR_REFRESH_INTERVAL"], .4)
        self.assertFalse(manifest["workflow_settings"]["MONITOR_FOLLOW_PHASE"])
        self.assertEqual(manifest["workflow_settings"]["FIGURE_FORMATS"], ["PDF"])
        self.assertEqual(manifest["adapted_initialization"], "cold_start")
        self.assertEqual((run / "workflow.cfg").read_bytes(), self.path.read_bytes())
        self.assertEqual((run / "adaptation.cfg").read_bytes(), self.adaptation.read_bytes())
        self.assertEqual((run / "reference_config.cfg").read_bytes(), (CASE / "config.cfg").read_bytes())
        self.assertEqual(manifest["input_sha256"]["workflow_config"], sha256(self.path.read_bytes()).hexdigest())
        self.assertEqual([call.args for call in monitors], [("--configured",),
                                                            ("--configured", "--export", "workflow")])
        for call in solvers:
            self.assertEqual(call.kwargs["n_cores"], 7)
            self.assertFalse(call.kwargs["stream_log"])
            self.assertEqual(call.kwargs["log_path"].name, "su2.log")
            self.assertEqual(workflow.read_assignments(call.args[1])[1]["RESTART_SOL"], "NO")
        self.assertIsNone(adapted.kwargs["history_path"])
        self.assertIsNone(adapted.kwargs["boundary_reference"])
        self.assertIsNone(adapted.kwargs["convergence"])
        for key in ("boundary_relocation", "interior_convergence", "save_distributions"):
            self.assertFalse(adapted.kwargs[key])
        self.assertFalse((run / "adaptation.pvd").exists())
        self.assertTrue((run / "adaptation_history.csv").exists())

    def test_equivalent_legacy_and_workflow_files_preserve_ordered_numeric_results(self):
        self.adaptation.write_text(SCHEDULE + "BOUNDARY_RELOCATION=NO\nREMESH_INTERIOR_CONVERGENCE=NO\n")
        old, _, _, _, old_tensors, old_trace = self.run_case(self.root / "legacy", None, real_remesh=True)
        self.adaptation.write_text(SCHEDULE)
        self.path.write_text("BOUNDARY_RELOCATION=NO\nREMESH_INTERIOR_CONVERGENCE=NO\nSAVE_DISTRIBUTIONS=NO\n")
        new, _, _, _, new_tensors, new_trace = self.run_case(self.root / "modern", self.path, real_remesh=True)
        self.assertTrue(old_tensors and old_trace)
        self.assertEqual(old_tensors, new_tensors)
        self.assertEqual(old_trace, new_trace)
        adapted = Path("cycle_01/subiter_01")
        self.assertEqual((old / adapted / "mesh.su2").read_bytes(), (new / adapted / "mesh.su2").read_bytes())
        self.assertTrue((old / adapted / "remeshing_distributions.json").exists())
        self.assertFalse((new / adapted / "remeshing_distributions.json").exists())
        self.assertTrue((new / adapted.parent / "boundary_marker_history.csv").exists())
        for stage, restart in (("baseline", "NO"), (adapted, "YES")):
            first, second = (workflow.read_assignments(run / stage / "config.cfg")[1] for run in (old, new))
            self.assertEqual(first, second)
            self.assertEqual(second["RESTART_SOL"], restart)
        outcomes = []
        for run in (old, new):
            with (run / "adaptation_history.csv").open() as stream:
                outcomes.append([row["remeshing_status"] for row in csv.DictReader(stream)])
        self.assertEqual(outcomes[0], outcomes[1])

    def test_disable_all_automatic_figures(self):
        self.path.write_text("MONITOR=NO\nEXPORT_FIGURES=NO\n")
        _, _, monitors, adapted, *_ = self.run_case(self.root / "quiet", self.path)
        self.assertEqual(monitors, [])
        self.assertTrue(adapted.kwargs["boundary_relocation"])
        self.assertTrue(adapted.kwargs["interior_convergence"])
        self.assertIsNotNone(adapted.kwargs["convergence"])
        self.assertIsNotNone(adapted.kwargs["history_path"])
