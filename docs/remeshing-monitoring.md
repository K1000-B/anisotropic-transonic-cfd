# Remeshing and CFD monitoring

The observer samples committed state after mesh initialization and after every completed remeshing pass. The working mesh continues to use the same immutable, continuous P1 source metric and the existing decisions and termination rules. The observer reads the edge-length, area and quality caches without updating cache contents or access counters. Accepted relocation events carry the old metric tensor. The independent Matplotlib process consumes files on the host while the existing solver runs inside Docker.

## Launch and outputs

Verify the interpreter as described in [the environment guide](environment.md). From the checkout root:

```sh
case_dir=04_euler_simulations/NACA0012_Harris_M0791_AOAm014
.PROJECT_CFDvenv/bin/python -B 03_adaptive_workflow/adaptive_workflow.py \
  "$case_dir/baseline.su2" "$case_dir/config.cfg" \
  "$case_dir/adaptation.cfg" "$case_dir/workflow.cfg"
```

Set `MONITOR = YES` in `workflow.cfg` to open a live window. `MONITOR_REFRESH_INTERVAL` and `MONITOR_FOLLOW_PHASE` set the initial refresh and phase-tracking behavior. The GUI uses an interactive Matplotlib backend and runs independently of the solver and remesher. The run always retains CFD and completed-step histories. Open the standalone monitor on a run in progress or on a retained run with:

```sh
run_dir="$case_dir/results/run_NNN"
.PROJECT_CFDvenv/bin/python -B 03_adaptive_workflow/workflow_monitor.py "$run_dir"
.PROJECT_CFDvenv/bin/python -B 03_adaptive_workflow/workflow_monitor.py "$run_dir" --export
```

Set `run_NNN` to the actual run identifier printed by the workflow. The export command uses Agg and works headlessly. An optional scope after `--export` selects a cycle number or `workflow`; the default regenerates all available reports. The live polling interval defaults to 2 s. Set a different interval on the monitor with `--interval`.

The live window has two tabs. **CFD** shows the conservative residuals on one axis and lift and drag on separate axes. **Remeshing** shows interior and frozen-boundary conformity, the metric quality distribution through three summary curves, and the logarithmic metric violation RMS. The quality axis spans zero to one. The header retains workflow and node-budget progress, and compact indicators report the latest values for the selected tab. A direct tab selection holds that view until **Follow phase** is selected. The remeshing tab distinguishes a strict result, stationarity, a pass limit, invalid mesh and ongoing work. Its warning uses the number of observed frozen violations.

Detailed figures and the workflow summary are available offline. The detailed set includes CFD/linear solver histories, distributions, accepted local operations, classified rejections, displacement, time histories and each validated solve, including the baseline. The live CFD axis uses the zero-based iteration indices in the CSV, and the iteration indicator counts performed iterations.

| Path relative to the run | Content |
| --- | --- |
| `workflow_progress.json` | Latest phase, Euler/RANS stage, cycle, subiteration, elapsed wall time, accumulated phase times and status |
| `baseline/history.csv`, `cycle_NN/subiter_NN/history.csv` | Native, separate SU2 history for each solve |
| `cycle_NN/remeshing_history.csv` | One row per committed state, starting again at pass zero for each subiteration |
| `cycle_NN/boundary_marker_history.csv` | One row per marker per committed state, with the marker names read from the mesh |
| `cycle_NN/subiter_NN/remeshing_distributions.json` | Bin boundaries and counts for the latest recorded pass in that subiteration |
| `adaptation_history.csv` | Existing completed-solve data and final CFD values |
| `monitoring/cycle_NN/` | PDF and PNG CFD, remeshing, distribution and rejection figures for each completed subiteration, plus a cycle view |
| `monitoring/workflow/` | PDFs and PNGs for baseline CFD, completed solves and cycles, with a `cycle_summary.csv` |
| `monitoring.log` | Monitor and export process output, including errors |

The workflow requests figures asynchronously at completion when `EXPORT_FIGURES = YES`. Set `EXPORT_DETAILED_FIGURES = NO` for only the baseline and workflow summary. `FIGURE_FORMATS` selects PNG, PDF or both. `SAVE_REMESHING_HISTORY` and `SAVE_DISTRIBUTIONS` control detailed pass CSVs and histogram snapshots. Manual export can request a single cycle earlier or regenerate reports from an interrupted run. Look for the success message in `monitoring.log` after the exporter finishes. The live reader skips incomplete CSV lines. Main and marker CSVs are flushed independently. [Configuration reference](workflow-configuration.md)

A standalone remesh can opt in with `--history <output-directory>/remeshing_history.csv` and put its mesh output in the same fresh directory. With this layout the monitor can watch that directory or produce standalone remeshing and distribution exports. Existing standalone calls keep their original signature and default outputs.

## Diagnostic definitions

### Edge lengths and fixed boundaries

For an edge `e`, the reported length is the existing integrated metric length `l_M` on the immutable source field. An edge is short for `l_M < l_min`, long for `l_M > l_max`, and conforming for `l_min <= l_M <= l_max`. Each fraction uses the number of edges in its own population. The overall length summary gives extrema, mean, median, population standard deviation, and the 1st, 5th, 25th, 75th, 95th and 99th percentiles. Percentiles use NumPy's linear interpolation convention.

The unit-length RMS, `sqrt(mean((l_M - 1)^2))`, measures deviation even within the admissible interval. The logarithmic violation is `v(l) = max(log(l_min / l), log(l / l_max), 0)`, using natural logarithms. Its RMS and its maximum quantify the magnitude of multiplicative violations. These two new violation statistics are dimensionless and descriptive. An empty population has zero counts and undefined fractions, extrema and RMS entries.

The four disjoint categories are marked frozen boundary edges, interior edges with two protected endpoints, interior edges with one protected endpoint, and interior edges with two free endpoints. The three interior categories also contribute to the aggregate interior population. Boundary and protected node counts are reported separately because the input can designate additional protected vertices. For each source boundary marker, the history gives the full length summary and conformity statistics. The ordered boundary-length SHA-256 hashes little-endian float64 cache values in original marker-edge order, so equal digests across passes verify exact invariance of those values.

When pass zero finds an out-of-interval marked edge, strict remeshing convergence for that source metric is mathematically impossible. Its endpoints and the source metric are fixed throughout the call. The warning reports the measured violation count. It applies to the current metric and may change at a subsequent workflow subiteration. Termination still uses the original strict length and quality test, the original zero-activity rule and the configured pass limit.

### Triangle quality

The existing metric mean ratio is `Q_M = 4 sqrt(3) A_M / sum(d_i^T M_bar d_i)`, where `M_bar` is the arithmetic mean of the three vertex tensors, `A_M = A sqrt(det(M_bar))`, and `d_i` are the triangle's physical edge vectors. The physical mean ratio uses the identity tensor. Each quality summary gives its count, extrema, mean, median, population standard deviation, 1st, 5th and 25th percentiles, and fraction below the existing final threshold. The physical fraction uses the same numeric threshold to aid comparison; strong physical stretching can be appropriate for anisotropic adaptation.

A triangle with a marked boundary edge belongs to the boundary-edge group and also to the protected-vertex group. The latter includes all triangles incident to any protected vertex. Strictly interior triangles have three free vertices. The protected-vertex and strictly interior groups partition the triangles.

Histograms store counts per bin. Edge bins are logarithmically spaced over the current range and include the configured thresholds within the plotted domain. The same bins are used for the global edge distribution and each marker in a snapshot. Quality uses linear bins. Bin limits can vary between passes; the CSV keeps the exact summary statistics for every completed pass. Only the latest histogram is retained per subiteration.

### Operation activity and vertex motion

An attempt is a call that passes the existing scheduling checks and enters a split, collapse, swap or relocation routine. `phase_start_eligible` counts candidates satisfying the basic boundary and operation-specific length filters at the start of each operation phase. Stale candidates can be invalidated or fail later length checks. Short collapse candidates are counted at the phase start even though the scheduler inspects all unprotected edges in length order. `boundary_excluded` counts frozen long split edges, protected short collapse edges, frozen swap edges and protected relocation vertices at the corresponding phase start. Such filtered candidates are outside the attempted-operation denominator. The acceptance rate divides accepted operations by attempts, with a blank for zero attempts.

Each rejected attempt receives one category. A relocation is one attempt even when backtracking tests several trial points. Its rejection category records the final failed trial. Geometry covers orientation and cavity-area checks; quality covers the existing quality criterion. Length covers guards on changed lengths and diagonal violation. Support covers failed source sampling or segment coverage, and other includes safeguards such as fresh-vertex collapse protection and unusable metric evaluations. The observer never retries an operation.

Topological activity is `(splits + collapses + swaps) / N_after`, where `N_after` is the active population at the end of the pass. It can exceed one. Relative node change is `(N_after - N_before) / N_before`, with a blank at pass zero.

For each accepted explicit relocation of a surviving prepass vertex, the amplitude is `sqrt(delta_x^T M(x_old) delta_x)`. The position and tensor are those immediately before that operation, including any earlier accepted collapse that moved the surviving vertex. Collapse midpoint motions alone contribute no sample. Vertices inserted during the pass are excluded even when their reused slot has an old ID or they undergo an accepted explicit relocation in that pass. The accepted relocation count still includes those explicit operations. RMS, mean, maximum and 95th percentile summarize the eligible amplitudes. The relocated fraction uses the surviving prepass population `N_after - splits`. Pass zero has no motion samples.

### Complexity, budgets and time

The target complexity is `C_star = sqrt(3)/2 * N_target`. The analytical optimal and bounded discrete complexities are evaluated with the existing lumped quadrature on the source metric support. Relative complexity error is `abs(C_bounded - C_star) / C_star`. Signed relative node budget error is `(N_actual - N_target) / N_target`. These quantities record source metric normalization and the resulting mesh budget separately. Remeshing conformity is assessed on the working mesh.

Pass zero times working-mesh initialization and its existing initial checks. Later pass times encompass the numerical pass, attempt bookkeeping and existing validation and summaries up to the observer write. Cumulative pass time sums these measurements and excludes the history snapshots and the final validation and export. The live workflow additionally reports wall-clock time spent inside the remeshing phase, including its diagnostic I/O and final mesh export. CFD wall time includes Docker/MPI launch and output streaming. Completed cycle totals sum its subiterations; baseline CFD stays a separate solve.

### CFD and cycle summaries

The monitor discovers fields from the actual header and allows the SU2 CSV display names or equivalent identifiers. The conservative and linear residuals are plotted at their recorded base-10 log values. The live timing indicator uses the recorded running mean when identifiable, or averages identifiable per-iteration time samples. For the supplied case, the CSV lacks timing and the monitor reads the retained SU2 screen log. The statistic is labeled as a sample mean because the screen output is sparse. Timing fields with ambiguous duplicate headings stay unavailable. The original configuration and history groups are preserved. [SU2 8.5.0 compressible output](https://github.com/su2code/SU2/blob/v8.5.0/SU2_CFD/src/output/CFlowCompOutput.cpp), [SU2 8.5.0 common history fields](https://github.com/su2code/SU2/blob/v8.5.0/SU2_CFD/src/output/COutput.cpp).

A completed cycle summary uses the final validated solve for CFD and mesh outputs, the last remeshing call for termination and conformity, and the sum of its subiterations for pass count and timings. Per-solve records preserve intermediate termination statuses. Physical validation, iterative CFD convergence, strict remeshing convergence and spatial discretization convergence remain separate assessments. See the [verification report](monitoring-verification.md) for the measured evidence.
