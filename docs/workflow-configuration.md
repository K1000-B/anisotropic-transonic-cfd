# Adaptive CFD configuration reference

A case has an initial triangular SU2 mesh and three independent configuration files. Use the [workflow.cfg template](../03_adaptive_workflow/workflow.cfg) for a new case. The migrated Euler case preserves its existing SU2 configuration, adaptation file, schedule and mesh. It enables the same execution features as the qualified Mission 03 defaults and retains the focused plot through its explicit marker setting. [Configuration qualification](workflow-configuration-verification.md)

## Standard launch

Verify the designated interpreter using [the environment guide](environment.md#host-python). From the checkout root:

```bash
case_dir=04_euler_simulations/NACA0012_Harris_Ma0p76_AOA2p88deg_EULER
.PROJECT_CFDvenv/bin/python -B 03_adaptive_workflow/adaptive_workflow.py \
  "$case_dir/baseline.su2" "$case_dir/config.cfg" \
  "$case_dir/adaptation.cfg" "$case_dir/workflow.cfg"
```

A launch without arguments prompts for the four paths. To open the live display automatically, set `MONITOR = YES` in the workflow file. To inspect or export an existing run, use the separate [monitor command](remeshing-monitoring.md).

Assign one `KEY = VALUE` per line. Percent signs start comments. Booleans use `YES` or `NO`, numeric lists use comma-separated parenthesised tuples, and scalar values can be strings or numbers. The parser reports the source file when an assignment is malformed, duplicated, missing, misplaced or invalid. It validates scientific controls, dependencies, feature combinations and workflow-specific SU2 settings before launching the solver. SU2 validates the native options it consumes when reading its solve-local configuration, before marching the solution.

## workflow.cfg

All entries are optional. The defaults below apply when the corresponding entry is omitted. A disabled parent resolves an omitted relocation, convergence, detailed-export or distribution switch to NO. An explicit YES for one of those switches requires its parent feature. Refresh, phase following, figure formats and plot focus are preferences that apply when their corresponding feature runs.

| Parameter | File | Type | Default | Allowed values | Dependencies | Purpose |
| --- | --- | --- | --- | --- | --- | --- |
| `MPI_RANKS` | workflow.cfg | Integer | 4 | 1–2,147,483,647, subject to the available MPI slots | Existing Docker and MPI installation | Pass this exact rank count to every solve. |
| `WARM_RESTART` | workflow.cfg | Boolean | YES for Euler, NO otherwise | YES / NO | YES requires the qualified steady perfect-gas Euler path at prescribed incidence | Transfer the previous verified state onto each adapted mesh. The initial solve remains cold. |
| `STREAM_SOLVER_LOG` | workflow.cfg | Boolean | YES | YES / NO | None | Echo the SU2 log to the terminal. Each per-solve `su2.log` is always retained and validated. |
| `BOUNDARY_ADAPTATION` | workflow.cfg | Boolean | YES | YES / NO | Original marked polygonal baseline | Enable constrained boundary operations. A NO value restores the fixed-boundary policy. |
| `BOUNDARY_RELOCATION` | workflow.cfg | Boolean | YES when eligible | YES / NO | `BOUNDARY_ADAPTATION` | Move adaptive vertices within their original baseline segments. |
| `REMESH_PRACTICAL_CONVERGENCE` | workflow.cfg | Boolean | YES when eligible | YES / NO | `BOUNDARY_ADAPTATION` | Enable the existing practical stopping and stagnation controls. |
| `REMESH_INTERIOR_CONVERGENCE` | workflow.cfg | Boolean | YES when eligible | YES / NO | `REMESH_PRACTICAL_CONVERGENCE` and `BOUNDARY_ADAPTATION` | Permit the existing pure-interior stopping result. |
| `MONITOR` | workflow.cfg | Boolean | NO | YES / NO | An interactive Matplotlib backend for live display | Start the separate live monitor. GUI availability is independent of solver execution. |
| `MONITOR_REFRESH_INTERVAL` | workflow.cfg | Float | 2.0 s | 0.001–2,147,483.647 s | `MONITOR` | Refresh period for the GUI timer, rounded to milliseconds. |
| `MONITOR_FOLLOW_PHASE` | workflow.cfg | Boolean | YES | YES / NO | `MONITOR` | Set whether the starting monitor view follows subsequent phase changes. |
| `EXPORT_FIGURES` | workflow.cfg | Boolean | YES | YES / NO | None | Request asynchronous convergence and summary reports after workflow completion. |
| `EXPORT_DETAILED_FIGURES` | workflow.cfg | Boolean | YES when eligible | YES / NO | `EXPORT_FIGURES` | Include per-cycle and per-step plots. With NO, keep the workflow summary and baseline convergence plots. |
| `FIGURE_FORMATS` | workflow.cfg | Tuple | (PNG, PDF) | PNG and/or PDF, each at most once | `EXPORT_FIGURES` | Formats for automatic convergence reports. CSV summaries are independent of image format. |
| `SAVE_MESH_PLOTS` | workflow.cfg | Boolean | YES | YES / NO | None | Write the existing per-solve `mesh.png` figures. |
| `MESH_PLOT_FOCUS_MARKER` | workflow.cfg | String | NONE | NONE or an exact marker name from the initial mesh | `SAVE_MESH_PLOTS` | Add a second plot focused on that marked boundary, using the existing chord-scaled padding. |
| `SAVE_PVD` | workflow.cfg | Boolean | YES | YES / NO | None | Write workflow and cycle PVD indexes for completed VTU outputs. |
| `SAVE_REMESHING_HISTORY` | workflow.cfg | Boolean | YES | YES / NO | None | Retain detailed pass and boundary-marker CSVs. The completed-step history remains available when disabled. |
| `SAVE_DISTRIBUTIONS` | workflow.cfg | Boolean | YES when eligible | YES / NO | `SAVE_REMESHING_HISTORY` | Retain per-step metric/quality histogram snapshots for detailed distribution figures. |

The workflow always preserves the source configurations, manifest, phase record, completed-step adaptation history, meshes, NPZ extraction inputs, SU2 solution and iteration records, VTUs and solver logs. Warm-start input and transfer reports are retained for warm solves. These outputs support numerical validation and reproducibility. Export and monitor settings control only their indicated optional products. A live monitor with pass history disabled can still read the workflow stages and CFD histories.

## adaptation.cfg

The workflow requires the scientific schedule and metric controls below. All tuples must have the same nonzero length. Numeric values must be finite. Numerical convergence tolerances keep the definitions and defaults in the existing convergence policy.

| Parameter | File | Type | Default | Allowed values | Dependencies | Purpose |
| --- | --- | --- | --- | --- | --- | --- |
| `SUBITER` | adaptation.cfg | Tuple of integers | Required | Positive integers | Other cycle tuples | Adaptations per cycle and cycle count. |
| `BUDGET` | adaptation.cfg | Tuple of integers | Required | Positive integers with feasible metric complexity | `SUBITER`, metric bounds | Indicative nodes and target complexity. |
| `FLOW_ITER` | adaptation.cfg | Tuple of integers | Required | Positive integers | `SUBITER` | Cap steady solver iterations. The first entry also applies to the cold baseline. |
| `SENSOR` | adaptation.cfg | String | Required | One unambiguous SU2 restart field name | Native `VOLUME_OUTPUT` | Select the scalar recovered from the solved field. One-item tuple syntax remains accepted. |
| `CHORD` | adaptation.cfg | Float | Required | Positive mesh-coordinate length | Metric bounds, optional focused plot | Scale the relative metric size bounds and existing plot padding. |
| `HMAX` | adaptation.cfg | Float | Required | Positive | `CHORD`, `HMINS` | Global upper relative metric size. |
| `HMINS` | adaptation.cfg | Tuple of floats | Required | Positive, at most `HMAX` | `SUBITER`, `HMAX`, `CHORD` | Lower relative metric size per cycle. |
| `P_NORMS` | adaptation.cfg | Tuple of integers | Required | Positive integer-valued numbers | `SUBITER` | Hessian-based optimal metric Lp exponents. |
| `ARMAXS` | adaptation.cfg | Tuple of floats | Required | At least one | `SUBITER` | Upper principal-size ratio per cycle. |
| `EPSILON` | adaptation.cfg | Float | Required | Positive | Sensor units | Hessian curvature regularization floor. |
| `COLLAPSE_THRESHOLD` | adaptation.cfg | Float | Required | Strictly between 0 and 1 | Metric edge lengths | Short-edge criterion. |
| `SPLIT_THRESHOLD` | adaptation.cfg | Float | Required | Strictly greater than 1 | Metric edge lengths | Long-edge criterion. |
| `REMESH_MAX_ITER` | adaptation.cfg | Integer | Required | Positive | Every adaptation | Remeshing pass limit. |
| `REMESH_CONVERGENCE_WINDOW` | adaptation.cfg | Integer | 5 | At least 2 | Practical convergence | Completed passes used to assess stability. |
| `REMESH_MIN_CONFORMITY` | adaptation.cfg | Float | 0.98 | (0, 1] | Practical convergence | Minimum accepted conforming fraction. |
| `REMESH_MAX_VIOLATION_RMS` | adaptation.cfg | Float | 0.05 | Positive, at most maximum violation | Practical convergence | RMS log violation tolerance. |
| `REMESH_MAX_VIOLATION` | adaptation.cfg | Float | 0.35 | Positive | Practical convergence | Maximum individual log violation. |
| `REMESH_MAX_TOPOLOGY_ACTIVITY` | adaptation.cfg | Float | 0.02 | Positive | Practical convergence | Maximum accepted topology operations per post-pass vertex. |
| `REMESH_MAX_DISPLACEMENT_RMS` | adaptation.cfg | Float | 0.08 | Positive | Practical convergence | Maximum RMS metric displacement per pass. |
| `REMESH_MIN_RELATIVE_IMPROVEMENT` | adaptation.cfg | Float | 0.01 | (0, 1] | Practical convergence | Fractional improvement used to assess stagnation. |

## config.cfg and native defaults

`config.cfg` follows the SU2 8.5.0 native schema and remains the authority for the solver, fluid model, boundary markers and conditions, freestream, discretisation, CFL and time stepping, linear solve, convergence, reference units and native output choices. The authoritative keyword, type, default and allowed-value catalogue is the [SU2 8.5.0 configuration template](https://github.com/su2code/SU2/blob/v8.5.0/config_template.cfg). The tracked case configuration gives its explicitly selected values.

| Native parameters used by the workflow | Input and solve-local behavior |
| --- | --- |
| `SOLVER`, `TIME_DOMAIN`, `TIME_MARCHING`, `MATH_PROBLEM`, `MESH_FORMAT`, `GRID_MOVEMENT`, `DEFORM_MESH`, `CONFIG_LIST` | Validate the supported steady, single-zone, fixed native mesh and direct solve mode. The workflow defaults an omitted `SOLVER` to Euler. |
| `FLUID_MODEL`, `GAMMA_VALUE`, `FIXED_CL_MODE` | For warm restart, check the existing perfect-gas thermodynamics and prescribed incidence. Other native physics values remain in the case configuration. |
| `MESH_FILENAME`, `ITER` | The solve-local values come from the active mesh and scientific `FLOW_ITER` schedule. |
| `RESTART_SOL`, `RESTART_ITER`, `SOLUTION_FILENAME`, `READ_BINARY_RESTART`, `WRT_RESTART_COMPACT` | Generate the existing cold or ASCII warm-start controls for each solve. The source configuration is preserved. |
| `OUTPUT_FILES`, `OUTPUT_WRT_FREQ`, `VOLUME_OUTPUT`, `HISTORY_OUTPUT` | Preserve requested native fields and outputs, with the existing mandatory ASCII restart, VTU, state/coordinate fields and iteration history. Frequencies must pair with the requested files. |
| `TABULAR_FORMAT`, `HISTORY_WRT_FREQ_INNER`, `WRT_RESTART_OVERWRITE`, `WRT_VOLUME_OVERWRITE`, `CONV_FILENAME`, `RESTART_FILENAME`, `VOLUME_FILENAME` | Preserve the workflow's CSV and final-output contract within each fresh solve directory. |
| Other native output filenames and scalar external file references | Keep secondary output names local. Copy supported input dependencies from their declared paths into retained snapshots. Reject unsupported nested configurations and file lists. |

The three input files are retained as `reference_config.cfg`, `adaptation.cfg` and `workflow.cfg` in the new run directory. Bounded execution also retains each solve's effective native `config.cfg`. The manifest hashes inputs and sources and logs the effective workflow settings, initialization strategy, MPI ranks, program versions and Git identifier when available. Existing runs keep their original files and numbering.

## Pre-refactoring inventory and migration

| Before centralisation | Existing default or behavior | Current location or consumer |
| --- | --- | --- |
| `adaptive_workflow.py` positional inputs or interactive prompts | Mesh, native SU2 config and adaptation config | Add the workflow file as the fourth path. |
| Workflow `--monitor` / `--no-monitor` | Off with no flag. Child process is independent. | `MONITOR` controls the standard invocation. |
| `run_simulation.py` `N_CORES` | Four MPI ranks across baseline and adaptations | `MPI_RANKS` passes through to both solves. The independent runner retains its own default. |
| Five feature switches in `read_adaptation_config` | Enabled when applicable | `WARM_RESTART`, `BOUNDARY_ADAPTATION`, `BOUNDARY_RELOCATION`, `REMESH_PRACTICAL_CONVERGENCE`, `REMESH_INTERIOR_CONVERGENCE` move to workflow.cfg. |
| Scientific schedule, metric and tolerances | Required schedule and metric values, optional convergence tolerances | All remain in adaptation.cfg. |
| Live monitor `--interval` and `LiveDashboard.follow` | 2 s and phase following enabled | `MONITOR_REFRESH_INTERVAL` and `MONITOR_FOLLOW_PHASE` for the workflow child. |
| `progress.launch("--export", "all")` and report renderer formats | Automatic full export, PNG and PDF | `EXPORT_FIGURES`, `EXPORT_DETAILED_FIGURES`, `FIGURE_FORMATS`. |
| Always-generated mesh PNG and marker-specific close-up | PNG, close-up for a hardcoded marker when present | `SAVE_MESH_PLOTS`, `MESH_PLOT_FOCUS_MARKER`. The migrated case supplies the marker. |
| Always-generated workflow/cycle PVD | Enabled | `SAVE_PVD`. |
| Per-pass and per-marker CSVs, histogram snapshots | Enabled | `SAVE_REMESHING_HISTORY`, `SAVE_DISTRIBUTIONS`. |
| Terminal solver output and per-solve log file | Both enabled | `STREAM_SOLVER_LOG` controls the terminal. The log file remains essential. |
| Generated run numbering, input snapshots, phase/step logs, checks and dependency copying | Automatic | Workflow integrity behavior. |
| Container, MPI launcher, activation, one OpenMP thread per rank | Existing qualified environment | Execution contract in the runner and [environment guide](environment.md). |
| Plot layout, timer conversion, phase/time bookkeeping, numerical acceptance and floating-point safeguards | Internal | Implementation details. |

The deprecated three-path invocation still resolves legacy switches from adaptation.cfg with the prior defaults and prints migration instructions. It does not discover a neighbouring workflow file. Its optional `--monitor` or `--no-monitor` still applies in legacy mode. A four-path invocation rejects either flag. When legacy switches are present alongside a new workflow file, matching values can be removed after an explicit migration notice, and conflicting values stop the run before CFD. Historical run snapshots remain readable. To move a legacy run to the new invocation, copy its retained scientific configuration and remove the switches covered by its retained resolved workflow file.

Standalone command settings remain separate. `run_simulation.py` accepts mesh/config paths, `--cores` (default four) and `--log` (optional log path). `extract_solution.py` accepts mesh, restart, field and NPZ paths. `mesh_adaptation.py` accepts numerical controls and an optional mesh output path, with `--history`, `--baseline-mesh` and `--interior-convergence` controls. `workflow_monitor.py RUN` replays the histories and still accepts `--interval` and `--export [all|workflow|CYCLE]`. Standalone exports can be regenerated independently of the original automatic export setting. [Elementary program interfaces](../02_mesh_adaptation/README.md) · [Monitoring guide](remeshing-monitoring.md)
