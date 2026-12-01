"""Regression checks for observing a committed mesh and a growing CFD history."""

from contextlib import redirect_stderr, redirect_stdout
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from time import perf_counter
import unittest
from unittest.mock import patch

import numpy as np

from test_remesher import ROOT, domain, state
import adaptive_workflow as workflow
from mesh_adaptation import FINAL_QUALITY, MeshAdaptation
from remeshing_history import OPERATIONS, REASONS, RemeshingHistory, append_rows, edge_statistics
from workflow_monitor import (
    GrowingCSV, LiveDashboard, RunData, ScreenTiming, cfd_columns, cycle_records, workflow_records,
)


def make_history(directory):
    return RemeshingHistory(directory / "remeshing_history.csv",
                            directory / "remeshing_distributions.json", stage="Euler", cycle=1,
                            subiteration=1, target_nodes=100, target_complexity=88.,
                            optimal_complexity=88., bounded_complexity=88.,
                            quality_threshold=FINAL_QUALITY)


class RemeshingTests(unittest.TestCase):
    def test_edge_thresholds_are_inclusive(self):
        lengths = np.array([.25, .5, 1., 2., 4.])
        result = edge_statistics(lengths, .5, 2.)
        self.assertEqual((result["short_count"], result["conforming_count"], result["long_count"]),
                         (1, 3, 1))
        self.assertAlmostEqual(result["violation_max"], np.log(2))
        self.assertAlmostEqual(result["violation_rms"], np.log(2) * np.sqrt(2 / 5))
        self.assertIsNone(edge_statistics(np.array([]), .5, 2.)["conformity"])

    def test_pass_accounting_boundary_invariance_and_displacement(self):
        data = domain(5)
        _, original_mesh, original_remesher = state(data)
        with redirect_stdout(io.StringIO()):
            original = MeshAdaptation(original_mesh, original_remesher).run(5, {})
        field, mesh, remesher = state(data)
        split, relocate = remesher.split, remesher.relocate
        inserted = set()
        expected_moves = []
        expected_passes = []
        reused = set()

        def trace_split(edge):
            released = set(mesh.vertices.free)
            vertex = split(edge)
            if vertex is not None:
                inserted.add(vertex)
                if vertex in released:
                    reused.add(vertex)
            return vertex

        def trace_relocate(vertex):
            old_position = mesh.vertices.xy[vertex].copy()
            old_metric = field.at(old_position)
            accepted = relocate(vertex)
            if accepted and vertex not in inserted:
                delta = mesh.vertices.xy[vertex] - old_position
                expected_moves.append(float(np.sqrt(delta @ old_metric @ delta)))
            return accepted

        remesher.split = trace_split
        remesher.relocate = trace_relocate
        with tempfile.TemporaryDirectory() as work:
            history = make_history(Path(work))
            record = history.record

            def trace_pass(*args):
                expected_passes.append(expected_moves.copy())
                inserted.clear()
                expected_moves.clear()
                record(*args)

            history.record = trace_pass
            diagnostics = {}
            output = io.StringIO()
            with redirect_stdout(output):
                observed = MeshAdaptation(mesh, remesher).run(
                    5, diagnostics, history=history, started=perf_counter())
            rows = GrowingCSV().read(history.path)
            markers = GrowingCSV().read(history.path.with_name("boundary_marker_history.csv"))
            histogram = json.loads(history.snapshot.read_text())
        self.assertEqual(original[-1], observed[-1])
        self.assertTrue(reused, "The fixture must exercise reused vertex slots.")
        for left, right in zip(original[:-1], observed[:-1]):
            np.testing.assert_array_equal(left, right)
        self.assertEqual([int(row["pass"]) for row in rows], list(range(len(rows))))
        self.assertEqual(len(set(row["frozen_length_sha256"] for row in rows)), 1)
        violations = int(rows[0]["frozen_boundary_violations"])
        self.assertGreater(violations, 0)
        self.assertIn(f"because {violations} frozen boundary edges", output.getvalue())
        self.assertEqual(rows[-1]["status"], observed[-1])
        for row, moves in zip(rows, expected_passes):
            count = lambda key: int(row[key])
            self.assertEqual(count("global_edge_count"),
                             sum(count(f"{group}_edge_count") for group in (
                                 "boundary", "interior_two_protected", "interior_one_protected",
                                 "interior_two_free")))
            self.assertEqual(count("global_edge_count"), sum(count(f"global_{category}_count")
                             for category in ("short", "conforming", "long")))
            self.assertLessEqual(0, float(row["global_conformity"]))
            self.assertLessEqual(float(row["global_conformity"]), 1)
            self.assertGreaterEqual(float(row["global_violation_rms"]), 0)
            self.assertEqual(count("triangle_count"),
                             count("protected_quality_count") + count("interior_quality_count"))
            self.assertLessEqual(count("boundary_quality_count"), count("protected_quality_count"))
            for operation in OPERATIONS:
                self.assertEqual(count(f"{operation}_attempted"),
                                 count(f"{operation}_accepted") + count(f"{operation}_rejected"))
                self.assertEqual(count(f"{operation}_rejected"),
                                 sum(count(f"{operation}_rejected_{reason}") for reason in REASONS))
            self.assertEqual(count("relocated_prepass_vertices"), len(moves))
            self.assertAlmostEqual(float(row["relocated_fraction"]),
                                   len(moves) / (count("actual_nodes") - count("split_accepted")))
            if moves:
                self.assertAlmostEqual(float(row["displacement_rms"]), np.sqrt(np.mean(np.square(moves))))
                self.assertAlmostEqual(float(row["displacement_p95"]), np.percentile(moves, 95))
            else:
                self.assertEqual(row["displacement_rms"], "")
        for operation in OPERATIONS:
            self.assertEqual(sum(int(row[f"{operation}_accepted"]) for row in rows),
                             diagnostics[f"{operation}_count"])
        self.assertEqual({row["marker"] for row in markers}, set(data["boundary_tags"]))
        self.assertEqual(sum(histogram["distributions"]["metric_quality"]), len(observed[1]))
        self.assertEqual(sum(histogram["distributions"]["edge_length"]), int(rows[-1]["global_edge_count"]))

    def test_missing_diagnostic_directory_does_not_stop_remeshing(self):
        _, mesh, remesher = state(domain(6))
        with tempfile.TemporaryDirectory() as work, redirect_stdout(io.StringIO()) as output:
            history = make_history(Path(work) / "missing")
            status = MeshAdaptation(mesh, remesher).run(1, {}, history=history,
                                                       started=perf_counter())[-1]
        self.assertIn(status, ("converged", "stationary", "iteration_limit"))
        self.assertIn("remeshing history is unavailable", output.getvalue())


class MonitorTests(unittest.TestCase):
    def test_csv_missing_partial_and_replaced(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "history.csv"
            stream = GrowingCSV()
            self.assertEqual(stream.read(path), [])
            path.write_bytes(b'"Inner_Iter",   "rms[Rho]"   , "CL"  \r\n0,-3.1,0.2\r\n1,-4')
            self.assertEqual(stream.read(path), [{"Inner_Iter": "0", "rms[Rho]": "-3.1", "CL": "0.2"}])
            with path.open("ab") as output:
                output.write(b'.2,0.3\r\n2,-5\r\n3,-6,0.4\r\n')
            self.assertEqual([r["Inner_Iter"] for r in stream.read(path)], ["0", "1", "3"])
            replacement = path.with_suffix(".tmp")
            replacement.write_text("Iter,DRAG\n0,0.5\n")
            replacement.replace(path)
            self.assertEqual(stream.read(path), [{"Iter": "0", "DRAG": "0.5"}])

    def test_su2_optional_columns_and_timing_ambiguity(self):
        fields = ["Inner_Iter", "rms[RhoV]", "CL", "CMz", "Avg CFL", "LinSolRes", "Time(sec)"]
        columns = cfd_columns(fields, "HISTORY_OUTPUT=(ITER, ITER_TIME)")
        self.assertEqual(columns["momentum_y"], "rms[RhoV]")
        self.assertEqual(columns["iteration_time"], "Time(sec)")
        self.assertEqual(columns["cfl_avg"], "Avg CFL")
        self.assertIsNone(columns["energy"])
        self.assertIsNone(cfd_columns(fields)["iteration_time"])
        self.assertIsNone(cfd_columns(fields + ["Time(sec)"], "HISTORY_OUTPUT=(ITER_TIME)")["iteration_time"])

    def test_screen_timing_reads_complete_numeric_samples_once(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "su2.log"
            path.write_text("| Inner_Iter | Time(sec) | CL |\n| 0 | 0.4 | 0.2 |\n| 5 | 0.")
            timing = ScreenTiming()
            self.assertAlmostEqual(timing.read(path), .4)
            with path.open("a") as output:
                output.write("2 | 0.2 |\n| Summary | irrelevant | - |\n")
            self.assertAlmostEqual(timing.read(path), .3)
            self.assertAlmostEqual(timing.read(path), .3)

    def test_live_tabs_follow_phase_and_retain_manual_selection(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure

        with tempfile.TemporaryDirectory() as work:
            run = Path(work)
            status = run / "workflow_progress.json"
            status.write_text(json.dumps(dict(directory=".", phase="CFD", status="completed",
                                              initialization_strategy="warm restart",
                                              transfer_seconds=1.25)))
            fig = Figure(figsize=(13.2, 7.6))
            FigureCanvasAgg(fig)
            live = LiveDashboard(fig, RunData(run))
            live.refresh()
            self.assertEqual([button.label.get_text() for button in live.buttons], ["CFD", "Remeshing"])
            self.assertEqual(live.view, 0)
            self.assertEqual(len(live.axes), 3)
            self.assertIn("Warm restart", live.indicators[-1].get_text())
            self.assertIn("Transfer 1.25 s", live.indicators[-1].get_text())
            axes = live.axes
            live.refresh()
            self.assertIs(live.axes, axes)
            status.write_text(json.dumps(dict(directory=".", phase="remeshing", status="completed")))
            live.refresh()
            self.assertEqual(live.view, 1)
            self.assertEqual(len(live.axes), 3)
            self.assertEqual(live.axes[1].get_ylim(), (0., 1.))
            live.select(0)
            live.refresh()
            self.assertEqual(live.view, 0)
            status.write_text(json.dumps(dict(directory=".", phase="post-processing", status="completed",
                                              remeshing_status="invalid_mesh")))
            live.refresh()
            self.assertEqual(live.view, 0)
            live.resume_following()
            self.assertEqual(live.view, 1)
            self.assertIn("Invalid mesh", live.warning.get_text())

    def test_pure_interior_view_identifies_the_assessed_population(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure

        with tempfile.TemporaryDirectory() as work:
            run = Path(work)
            append_rows(run / "remeshing_history.csv", [dict(
                status="interior_convergence", **{"pass": 10}, quality_threshold=.20,
                global_conformity=.98, pure_interior_conformity=.999,
                metric_quality_min=.10, pure_interior_quality_min=.47,
                pure_interior_quality_p05=.90, pure_interior_quality_median=.98,
                global_violation_rms=.12, pure_interior_violation_rms=.002,
                pure_interior_violation_max=.16, pure_interior_quality_fraction=.97,
                pure_interior_edge_fraction=.96, unresolved_marked_boundary_violations=0,
                boundary_relocation_attempted=12, boundary_relocation_accepted=2)])
            fig = Figure(figsize=(13.2, 7.6))
            FigureCanvasAgg(fig)
            dashboard = LiveDashboard(fig, RunData(run))
            dashboard.refresh()
            self.assertEqual(len(dashboard.axes), 3)
            self.assertTrue(dashboard.pure_mode)
            self.assertIn("Boundary-adjacent metric defects may remain", dashboard.warning.get_text())
            self.assertIn("97.0%", dashboard.indicators[-1].get_text())
            self.assertIn("Boundary moves  2/12", dashboard.indicators[-1].get_text())
            self.assertEqual(dashboard.curves["pure_interior_quality_min"].get_ydata(), [.47])
            self.assertEqual(dashboard.axes[1].get_ylim(), (0., 1.))

    def test_live_clock_includes_flushed_remeshing_time_with_restricted_process_access(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure

        with tempfile.TemporaryDirectory() as work:
            run = Path(work)
            (run / "workflow_progress.json").write_text(json.dumps(dict(
                directory=".", phase="remeshing", status="running", pid=42,
                updated_at=100., elapsed_seconds=60., cfd_seconds=40., remeshing_seconds=15.)))
            append_rows(run / "remeshing_history.csv",
                        [{"pass": 2, "status": "running", "remeshing_seconds": 12.}])
            fig = Figure(figsize=(13.2, 7.6))
            FigureCanvasAgg(fig)
            live = LiveDashboard(fig, RunData(run))
            with (patch("workflow_monitor.os.kill", side_effect=PermissionError),
                  patch("workflow_monitor.time.time", return_value=110.)):
                live.refresh()
            self.assertIn("Total 72.0 s", live.clock.get_text())
            self.assertIn("Remeshing 27.0 s", live.clock.get_text())

    def test_subiterations_and_cycles_join_independent_histories(self):
        with tempfile.TemporaryDirectory() as work:
            run = Path(work)
            records = []
            for step, (cycle, subiteration) in enumerate(((1, 1), (1, 2), (2, 1)), start=1):
                parent = run / f"cycle_{cycle:02d}"
                parent.mkdir(exist_ok=True)
                directory = parent / f"subiter_{subiteration:02d}"
                directory.mkdir()
                append_rows(parent / "remeshing_history.csv",
                            [{"pass": 0, "subiteration": subiteration, "global_conformity": .4,
                              "boundary_conformity": .2, "remeshing_seconds": .01},
                             {"pass": step, "subiteration": subiteration, "global_conformity": .6,
                              "boundary_conformity": .2, "remeshing_seconds": .3}])
                records.append(dict(cycle=cycle, subiteration=subiteration, global_step=step,
                    mesh_path=str((directory / "mesh.su2").relative_to(run)),
                    final_history_values=json.dumps({"rms[Rho]": -step, "CL": 0.3}),
                    actual_nodes=12, target_nodes=15, cfd_runtime_seconds=1.,
                    metric_quality_min=.24, metric_quality_median=.92,
                    remeshing_status="iteration_limit", cfd_convergence_status="unconfirmed"))
            append_rows(run / "adaptation_history.csv", records)
            steps = workflow_records(RunData(run))
            self.assertEqual([r["passes"] for r in steps], ["1", "2", "3"])
            summary = cycle_records(steps, 1)
            self.assertEqual(len(summary), 1)
            self.assertEqual(summary[0]["passes"], 3)
            self.assertEqual(summary[0]["density"], -2)
            self.assertEqual(summary[0]["cfd_runtime_seconds"], 2.)

    def test_interruption_retains_status_in_both_launch_modes(self):
        case = next((ROOT / "04_euler_simulations").glob("NACA*"))
        for monitor in (False, True):
            with (self.subTest(monitor=monitor), tempfile.TemporaryDirectory() as work,
                  patch.object(workflow, "inspect_container", return_value={"State": {"Running": False}}),
                  patch.object(workflow, "host_to_container_path"),
                  patch.object(workflow, "resolve_case_directory", return_value=Path(work)),
                  patch.object(workflow, "plot_mesh"),
                  patch.object(workflow, "run_simulation", side_effect=KeyboardInterrupt),
                  patch.object(workflow.WorkflowProgress, "launch") as launch,
                  redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO())):
                with self.assertRaises(KeyboardInterrupt):
                    workflow.adaptive_workflow(case / "baseline.su2", case / "config.cfg",
                                               case / "adaptation.cfg", monitor=monitor)
                self.assertEqual(launch.call_count, int(monitor))
                run = Path(work) / "results" / "run_001"
                progress = json.loads((run / "workflow_progress.json").read_text())
                self.assertEqual(progress["status"], "interrupted")
                self.assertEqual(progress["phase"], "CFD")
                self.assertIn("KeyboardInterrupt", (run / "failure.txt").read_text())

    def test_workflow_requests_detailed_exports_once_at_completion(self):
        case = next((ROOT / "04_euler_simulations").glob("NACA*"))
        mesh = workflow.validate_mesh(case / "baseline.su2")

        def verified(_mesh, directory, _sensor, _iterations):
            return (directory / "restart_flow.csv", directory / "flow.vtu",
                    {"cfd_convergence_status": "converged_by_solver_report"})

        def adapted(**options):
            options["on_remeshing"]()
            return "interior_convergence"

        def transfer(_mesh, _solution, _target, restart, _gamma, diagnostics):
            restart.touch()
            diagnostics.update(transfer_seconds=0., restart_validation="host_validated")

        with (tempfile.TemporaryDirectory() as work,
              patch.object(workflow, "inspect_container", return_value={"State": {"Running": False}}),
              patch.object(workflow, "host_to_container_path"),
              patch.object(workflow, "resolve_case_directory", return_value=Path(work)),
              patch.object(workflow, "validate_mesh", return_value=mesh),
              patch.object(workflow, "plot_mesh"),
              patch.object(workflow, "run_simulation"),
              patch.object(workflow, "verify_cfd_outputs", side_effect=verified),
              patch.object(workflow, "resolve_sensor_name", return_value="Mach"),
              patch.object(workflow, "extract_solution"),
              patch.object(workflow, "mesh_adaptation", side_effect=adapted),
              patch.object(workflow, "transfer_euler_restart", side_effect=transfer) as transferred,
              patch.object(workflow, "verify_restart_log") as verified_restart,
              patch.object(workflow.WorkflowProgress, "launch") as launch,
              redirect_stdout(io.StringIO())):
            run = workflow.adaptive_workflow(case / "baseline.su2", case / "config.cfg",
                                             case / "adaptation.cfg")
            progress = json.loads((run / "workflow_progress.json").read_text())
            self.assertEqual(progress["completed_cycles"], progress["total_cycles"])
            self.assertEqual(progress["status"], "completed")
            self.assertEqual(transferred.call_count, progress["total_steps"])
            self.assertEqual(verified_restart.call_count, progress["total_steps"])
            previous_solution = run / "baseline" / "restart_flow.csv"
            for invocation in transferred.call_args_list:
                source_mesh, source_solution, target_mesh, restart, _, _ = invocation.args
                self.assertEqual(source_solution, previous_solution)
                self.assertEqual(source_mesh, previous_solution.with_name("mesh.su2"))
                self.assertEqual(restart.parent, target_mesh.parent)
                self.assertEqual(workflow.read_assignments(restart.with_name("config.cfg"))[1]["RESTART_SOL"],
                                 "YES")
                previous_solution = restart.with_name("restart_flow.csv")
            launch.assert_called_once_with("--configured", "--export", "all")

    def test_headless_exports_and_live_fallback(self):
        with tempfile.TemporaryDirectory() as work:
            directory = Path(work)
            _, mesh, remesher = state(domain(6))
            with redirect_stdout(io.StringIO()):
                MeshAdaptation(mesh, remesher).run(1, {}, history=make_history(directory),
                                                    started=perf_counter())
            command = [sys.executable, "-B", str(ROOT / "03_adaptive_workflow/workflow_monitor.py"),
                       str(directory)]
            env = dict(os.environ, MPLBACKEND="Agg", MPLCONFIGDIR=str(directory / "matplotlib"))
            live = subprocess.run(command, env=env, capture_output=True, text=True, timeout=30)
            self.assertEqual(live.returncode, 1)
            self.assertIn("requires an interactive", live.stderr)
            subprocess.run([*command, "--export"], env=env, check=True, capture_output=True, timeout=30)
            for stem in ("remeshing", "distributions", "rejections"):
                self.assertTrue((directory / "monitoring" / f"{stem}.pdf").read_bytes().startswith(b"%PDF"))
                self.assertTrue((directory / "monitoring" / f"{stem}.png").read_bytes().startswith(b"\x89PNG"))


if __name__ == "__main__":
    unittest.main()
