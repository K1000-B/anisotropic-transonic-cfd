# Mission 01 verification

## Reference and numerical comparison

The reference is `f3a5ae5` on `refactor/high-performance-anisotropic-remesher`. The commit preserves the four pre-existing local changes: the MPI runner, Euler mesh and both case configurations. The refactoring retains the numerical methods, fixed boundaries, operation decisions and stopping rules. No Git remote was updated.

The first reference run was executed before source instrumentation. It used the Mach field retained in the first adaptation of `run_003`, the existing two-pass benchmark controls and the reference module. It started from 7,129 vertices, ended at 8,327 vertices and 16,048 triangles, and reported `iteration_limit`. The run reported 551 frozen boundary violations. The host test suite's 16 existing tests passed before instrumentation.

A separate comparison exercised all 20 passes of the repository case's first-stage controls, using the Mach input emitted by the new MPI run's baseline. The retained baseline field and the new extraction yielded the same benchmark archive SHA-256, `d97b120f40aa3837dab7ef30ec40533d5638485044665f038630c0e4afd83545`. Both remeshers used 20,000 as the indicative node target, p=2, epsilon=1e-8, sizes in [0.002, 20], aspect ratio at most 20 and metric length thresholds 0.7071067812 and 1.4142135624.

| Check | Result |
| --- | --- |
| Numerical decisions | Ordered digest `dc17220e9ae4782a20004bb969f343368e2d0314c639794a253c35fd51645876` for both versions |
| Mesh and in-workflow output | Byte-identical SU2 export, SHA-256 `b48691561cd844dc6c5abb0c0dea3db4f8693f47ecaf9ee7c1fefa4aebcce229` |
| Metric field and final distributions | Byte-identical archives containing source nodal tensors and independently recomputed final lengths and qualities |
| Per-pass decisions and final status | Identical printed pass summaries and `iteration_limit` |
| Mesh size | 20,701 vertices and 40,796 triangles |
| Frozen edge lengths | All 606 frozen lengths retained bitwise in every recorded pass; 549 frozen violations in pass zero and pass 20 |
| Boundary geometry and markers | Original boundary ordering/coordinates preserved by working-mesh validation and the SU2 byte comparison; `airfoil` and `farfield` retained |

The trace includes each attempted operation in order, its operation type, edge endpoints or vertex slot, and the outcome, including the new slot ID for a successful split. The benchmark evaluated both modules in fresh processes and performed the distribution verification outside the traced remeshing timer. Those traced runs overlapped the workflow qualification and are used for numerical comparison.

## Tests and graphical qualification

The 27 host tests cover the existing reconstruction, integration, topology, geometry and SU2 round-trip checks and eleven monitoring regressions. Monitoring tests exercise inclusive length thresholds, partitioning and counts, immutable frozen lengths, rejection accounting, generic markers, per-pass displacement against an independent quadratic form, explicit slot reuse, missing diagnostic directories, growing or truncated CSV input, padded SU2 headers and optional columns, screen timing, multi-cycle joins, headless export, automatic export scheduling at completion and both launch modes in an interrupted workflow. The workflow interruption unit test injects `KeyboardInterrupt` at the solver boundary and checks the remaining progress and failure records.

A native MacOSX Matplotlib window was opened against the real run and closed approximately 6.5 s later while cycle 2/subiteration 1 was in CFD. The workflow retained the same producer PID. The solver CSV had 183 rows before opening the test window, 407 at window exit and 427 on the next check. A separate `MPLBACKEND=Agg` run exercised the no-display fallback. Headless convergence figures were rendered from recorded data in PDF and PNG.

The refined layout was replayed against the previously completed `run_003`. The CFD tab read all 3,000 rows of its final solve, preserved the four recorded residuals, and displayed CFL 500 and `CMz = 0.01993771033`. The iteration-time sample mean obtained from SU2's screen log was 0.0934 s. The remeshing tab replayed the completed 20-pass comparison, including pass zero, 98.8% interior conformity and 9.4% boundary conformity at pass 20. Both views were rendered at 13.2 × 7.6 in and 9 × 6 in and checked for overlap between status text and legends. Unit tests verify the three plot axes in each tab, manual tab selection, phase following, the fixed quality axis, and the invalid-mesh diagnostic.

The refined native window was also closed during the already-running `run_004`, cycle 3/subiteration 2. The same solver producer was present throughout. The CFD CSV grew from 1,818 rows before opening the test window to 1,889 at window exit and 1,904 on the next check. The refinement was tested on saved and already-running data without starting a new CFD calculation.

## Performance and storage

Both measurement sets used the same retained Mach input and exactly two benchmark passes, with three interleaved fresh processes per mode. The timer encompasses metric construction, remeshing and mesh export. It excludes PDF/PNG generation. The native MacOSX window ran independently for the live modes. Recorded peak RSS is process-specific. The parent and observer peaks can occur at different times. The measurements were taken while the independently authorized workflow was active, so wall-time differences include possible host contention.

| Mode | Median wall time [range], s | Median remesher peak RSS, MiB | Median observer peak RSS, MiB |
| --- | ---: | ---: | ---: |
| Baseline source, no diagnostics | 4.381 [4.181, 4.557] | 80.27 | — |
| Initial pass diagnostics, live disabled | 4.288 [4.217, 4.342] | 94.45 | — |
| Initial pass diagnostics and initial live view | 4.591 [4.274, 4.642] | 85.67 | 255.92 |
| Refined measurement set, diagnostics only | 4.236 [4.213, 4.282] | 92.02 | — |
| Refined measurement set, initial live view | 4.255 [4.239, 5.021] | 91.88 | 244.59 |
| Refined measurement set, refined live view | 4.473 [4.342, 4.649] | 85.58 | 235.05 |

The three refined live trials showed a 0.218 s higher median wall time than the initial live view in the paired measurement set. The ranges overlap. Ten cached-data canvas redraws on the same completed remeshing history measured 107.4 ms median CPU time for the initial nine-plot layout and 68.9 ms for the refined three-plot layout, a 36% reduction. The redraw comparison uses Agg and isolates the figure drawing work from native-window and workflow effects. These measurements characterize the tested workload and do not resolve a small end-to-end timing difference.

Every measured two-pass variant exported the same SU2 mesh, SHA-256 `d06207ff567dd0fe79684fbb28b1ab6dbd1371015cf448e54c151b2aa13fae30`. The two-pass CSV and histogram files used about 18 kB in both measurement sets. The first instrumentation run's 20-pass history, per-marker history and final histogram used 77,453 bytes. Export files and original CFD payloads are outside those diagnostic byte counts. No plotting dependency was installed.

## Reproduction

Check the project interpreter identity using [the environment guide](environment.md), then run:

```sh
.PROJECT_CFDvenv/bin/python -B -m unittest discover -s tests -v

work=local/mesh-adaptation-v2
case_dir=04_euler_simulations/NACA0012_Harris_M0791_AOAm014
run_dir="$case_dir/results/run_004"
input="$run_dir/cycle_01/subiter_01/adaptation_input.npz"
mkdir -p "$work"
git show f3a5ae5:02_mesh_adaptation/mesh_adaptation.py > "$work/reference.py"
.PROJECT_CFDvenv/bin/python -B tests/benchmark_remesher.py \
  "$work/reference.py" "$work/repeat-case-reference" \
  --input "$input" --case-controls "$run_dir/adaptation.cfg" --trace --distributions
.PROJECT_CFDvenv/bin/python -B tests/benchmark_remesher.py \
  02_mesh_adaptation/mesh_adaptation.py "$work/repeat-case-observed" \
  --input "$input" --case-controls "$run_dir/adaptation.cfg" --trace --distributions --history
cmp "$work/repeat-case-reference/mesh.su2" "$work/repeat-case-observed/mesh.su2"
cmp "$work/repeat-case-reference/distributions.npz" "$work/repeat-case-observed/distributions.npz"
cmp "$work/repeat-case-observed/mesh.su2" "$run_dir/cycle_01/subiter_01/mesh.su2"
```

Set the run directory to an equivalent retained run if reproducing from a new checkout. The configuration and generated inputs inside `results/` are ignored. The benchmark requires unused output directory names. The [monitoring guide](remeshing-monitoring.md) gives the solver and figure commands.

To compare the observer versions without launching a solver, copy the prior monitor to the first-level ignored `local/` directory and use the same two-pass command for each mode:

```sh
git show e036f56:03_adaptive_workflow/workflow_monitor.py > local/workflow_monitor_before_refinement.py
.PROJECT_CFDvenv/bin/python -B tests/benchmark_remesher.py \
  02_mesh_adaptation/mesh_adaptation.py "$work/repeat-diagnostics-only" --input "$input" --passes 2 --history
MPLBACKEND=MacOSX .PROJECT_CFDvenv/bin/python -B tests/benchmark_remesher.py \
  02_mesh_adaptation/mesh_adaptation.py "$work/repeat-previous-live" --input "$input" --passes 2 --history \
  --live-monitor --monitor-script local/workflow_monitor_before_refinement.py
MPLBACKEND=MacOSX .PROJECT_CFDvenv/bin/python -B tests/benchmark_remesher.py \
  02_mesh_adaptation/mesh_adaptation.py "$work/repeat-refined-live" --input "$input" --passes 2 --history \
  --live-monitor
```
