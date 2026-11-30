# Second refactoring, Mission 03 verification

The Mission 02 bis reference is `49c2085` on `refactor/mesh-adaptation-v2`. The initial worktree was clean and its 56 host tests passed. The implementation covers host Euler transfer, workflow configuration, segment-constrained boundary motion, persistent diagnostics and a separate metric-variation investigation. The user subsequently authorized four-rank SU2 runs for final runtime qualification and confirmed that the earlier debugging restriction was session-specific. All qualification outputs use fresh ignored directories.

## Host Euler transfer

The analytical cases verify constant and affine preservation to an absolute tolerance of 4 × 10⁻¹⁵, exact source vertex recovery, source-edge evaluation, the original non-affine diagonal, equal counts on different meshes, a marked hole, exterior-point rejection, pressure and density checks, P1 integral diagnostics, zero normalization scale and ASCII field order. Mocked workflow tests verify that the baseline stays cold and each adapted solve receives a restart from the preceding verified mesh and solution pair.

The retained `run_007` configuration matches the tracked physical configuration byte for byte. It uses steady Euler, ideal-gas gamma 1.4, Mach 0.76, incidence 2.88°, CFL 10 and four MPI ranks. All three retained CFD solves were iteration-limited at 600 iterations. The host transfer reuses their results.

| Source → target nodes | Unsupported | Target min density / pressure | Relative integral errors, density / x-momentum / y-momentum / energy | Search / interpolation / serialization / total (s) | Peak process RSS (MiB) |
| --- | ---: | --- | --- | --- | ---: |
| 7,129 → 7,129, same mesh | 0 | 0.59412 / 0.48381 | 0 / 0 / 0 / 0 | 0.019 / 0.007 / 0.041 / 0.163 | 51.16 |
| 7,129 → 20,599 | 0 | 0.59412 / 0.48381 | 1.92e-9 / 1.66e-7 / 1.43e-6 / 1.58e-8 | 0.019 / 0.638 / 0.116 / 0.930 | 65.38 |
| 20,599 → 34,837 | 0 | 0.56246 / 0.44767 | 2.32e-9 / 4.37e-8 / 1.84e-6 / 1.25e-8 | 0.058 / 1.195 / 0.197 / 1.797 | 87.33 |

Absolute integral changes on the two adapted meshes were `(3.51e-6, 2.72e-4, 1.14e-4, 8.36e-5)` and `(4.24e-6, 7.16e-5, 1.46e-4, 6.62e-5)` respectively in the solver's reference units integrated over the computational coordinates. The transfer is a positive nodal P1 interpolation. The measured integral discrepancy depends on the field and remesh. Timing includes reading and validation and was measured once per pair in fresh host processes.

## Native ASCII restart on the same and adapted meshes

The tests ran the installed SU2 8.5.0 Harrier executable in `su2-docker` with four MPI ranks and one OpenMP thread per rank. The warm logs contain `Read flow solution from: solution_flow.`, and the performance summaries confirm four cores. Each solver reported success and generated a validated restart, VTU and iteration history. Each pair used one inner iteration to expose the effect of the initialization.

| Test | Source → target nodes | Warm output versus injected state, nodal RMS (density / x-momentum / y-momentum / energy) | Warm versus cold output, nodal RMS | First CL, warm / cold |
| --- | --- | --- | --- | --- |
| A, same mesh | 7,129 → 7,129 | 0.002069 / 0.002053 / 0.002228 / 0.006572 | 0.177110 / 0.106221 / 0.107570 / 0.466959 | 0.531454 / 0.284152 |
| B, adapted mesh | 7,129 → 20,599 | 0.001324 / 0.001672 / 0.001802 / 0.004349 | 0.100557 / 0.068771 / 0.077748 / 0.264636 | 0.532922 / 0.284367 |

Test A recovered the source conservative arrays exactly after serialization and rereading. Test B covered all target points. In both tests the injected restart contained the exact target coordinates in sequential global ID order. SU2's warm output retained that order, and the largest coordinate discrepancy was 5.33 × 10⁻¹⁵. Reconstructing pressure and Mach from the four conservative components reproduced each SU2 output column to within 1.34 × 10⁻¹⁵. The minimum density and pressure after the test B warm iteration were 0.59435 and 0.48406 in solver reference units. Both histories reported zero nonphysical points. The proximity to the injected state and the differences from the cold output provide numerical evidence of restart consumption.

## Controlled cold and warm comparison on one adapted mesh

Test C reused the byte-identical 20,599-node target mesh from test B. The retained solve configurations differ only in `RESTART_SOL`. Both used the same 600-iteration cap, CFL 10, four ranks, and the configured MUSCL ramp from inner iterations 100 to 500. SU2 logs report the same convergence threshold of −8 for all four listed log₁₀ RMS residuals and the same convergence-monitoring start at iteration 500. Both solves reached the cap.

| Start | Inner iteration | Log₁₀ RMS (density / x-momentum / y-momentum / energy) | CL / CD / CMz |
| --- | ---: | --- | --- |
| Cold | 0 | −4.036 / −4.187 / −4.599 / −3.445 | 0.284367 / 0.125545 / 0.078704 |
| Warm | 0 | −4.560 / −4.470 / −4.435 / −3.970 | 0.532922 / 0.032184 / 0.013373 |
| Cold | 99 | −4.536 / −4.670 / −4.721 / −4.038 | 0.244380 / 0.038983 / 0.038422 |
| Warm | 99 | −5.650 / −5.633 / −5.998 / −5.205 | 0.564062 / 0.041613 / 0.027798 |
| Cold | 299 | −5.216 / −5.308 / −5.376 / −4.731 | 0.510207 / 0.030747 / 0.012886 |
| Warm | 299 | −6.139 / −6.076 / −6.466 / −5.705 | 0.565793 / 0.036738 / 0.022346 |
| Cold | 599 | −5.808 / −5.719 / −5.858 / −5.237 | 0.546737 / 0.027897 / 0.010502 |
| Warm | 599 | −5.896 / −5.861 / −5.884 / −5.304 | 0.575192 / 0.029897 / 0.017249 |

Across the last 100 iterations, the warm CL, CD and CMz ranges were 0.002311, 0.000159 and 0.000456. The corresponding cold ranges were 0.003062, 0.000306 and 0.004719. The final warm minus cold coefficients were +0.028455, +0.002000 and +0.006747. The nodal RMS differences in the final conservative states were 0.02578, 0.002675, 0.001963 and 0.06719 respectively. The maximum absolute component differences were 0.41950, 0.06039, 0.04078 and 1.10371. The residuals and the differing final states limit this comparison to the prescribed iteration budget.

| Start | Host transfer (s) | Of which serialization (s) | CFD runner elapsed (s) | Transfer + CFD runner elapsed (s) |
| --- | ---: | ---: | ---: | ---: |
| Cold | 0 | 0 | 20.242 | 20.242 |
| Warm | 1.323 | 0.335 | 22.345 | 23.668 |

The CFD runner timing includes Docker lifecycle overhead. SU2 itself reported 16.37 s cold and 18.27 s warm. These are single-run timings on an emulated container. The measured warm case cost more at the shared iteration cap. Neither run established an iteration count or elapsed time to convergence.

## Two-cycle warm workflow

Test D completed in the Euler case's `results/run_010`. The bounded schedule reused the retained 600-iteration limits and 20,000- and 35,000-node budgets, with warm restart and boundary relocation enabled. All three SU2 logs report successful execution on four ranks, and all three solves reached the iteration limit. The logs identify freestream initialization for the baseline and the transferred `solution_flow` file for both adapted solves.

| Stage | Nodes | Remeshing outcome | Host transfer (s) | Serialization (s) | CFD runner (s) | Output min density / pressure | Final CL / CD / CMz |
| --- | ---: | --- | ---: | ---: | ---: | --- | --- |
| Baseline cold | 7,129 | Baseline | 0 | 0 | 12.388 | 0.59412 / 0.48381 | 0.531784 / 0.030780 / 0.013357 |
| Cycle 1 warm | 20,622 | Interior convergence, pass 10 | 0.974 | 0.125 | 21.226 | 0.55670 / 0.43977 | 0.575430 / 0.029965 / 0.017118 |
| Cycle 2 warm | 34,814 | Stagnation, pass 16 | 1.938 | 0.206 | 30.893 | 0.55467 / 0.43873 | 0.584979 / 0.031630 / 0.020931 |

Total workflow elapsed time was 240.257 s, including 64.507 s in CFD runners and 150.155 s in the remeshing phases. Both transfers covered every target vertex. An independent audit matched each recorded source mesh and restart path to the preceding completed solve. It also matched each adaptation input archive's coordinates, triangles, boundary connectivity, markers and extracted Mach to that predecessor. Target restart IDs and coordinates agreed exactly with their target meshes. All three solver outputs were admissible and all histories recorded zero nonphysical points. The first remesh had zero unresolved marked edges. The second had one and retained the stagnation outcome.

Independent SU2 mesh rereads recovered all 606 permanent vertices, both marked components (`airfoil` and `farfield`), the original Euler characteristic and zero measured relative area change. Both remesher histories start at pass zero. The progress record closes with two completed cycles. The automatic headless exporter generated 27 report files, and replay of the two dashboard tabs against the actual run checked the three-plot layouts, warm-start label, transfer timing and remeshing population. Artifacts are in the run's `monitoring/` directory and `runs/mission-03-runtime/`.

No runtime compatibility correction was required for tests A through D. The measured residuals and mesh outcomes do not establish iterative convergence of the CFD or spatial convergence of the adapted sequence.

## Remeshing and baseline geometry

The first two archived `run_007` adaptation inputs, the matched `run_004` first Mach input and a perturbed 24 × 24 square were evaluated with identical source controls. The fixed comparison capped both options at 20 passes using the original stopping policy. The automatic comparison enabled the existing practical and interior stopping policies. The second cycle with both new features disabled matches `49c2085` at pass 20 and at its automatic stop, including source metric bytes, ordered operation decisions, existing non-timing history entries and exported SU2 bytes. The exported mesh SHA-256 values for the 20-pass pair and the source metric were `ba567ba8de959d3e2a6418d8c38502649e24d13605f0e788db714b1b49f0f4cb` and `e3d13c6a30caab3eadb824ca40424e703e62abaf8060e46dac2b163c6d90a47b`. The two values refer to the mesh and tensor respectively.

| Input and relocation | Global / pure interior / boundary-influenced / marked conformity | Global / pure violation RMS | Global / pure max violation | Marked unavoidable / unresolved |
| --- | --- | --- | --- | ---: |
| Matched Mach, both | 98.475% / 99.899% / 62.479% / 38.808% | 0.11852 / 0.00203 | 2.46046 / 0.16430 | 462 / 0 |
| Retained cycle 1, both | 98.454% / 99.872% / 62.704% / 38.697% | 0.11937 / 0.00262 | 2.61257 / 0.25518 | 461 / 0 |
| Retained cycle 2, disabled | 99.128% / 99.750% / 77.353% / 53.909% | 0.03198 / 0.00387 | 1.57366 / 0.33947 | 387 / 8 |
| Retained cycle 2, enabled | 99.139% / 99.760% / 77.423% / 54.503% | 0.03185 / 0.00355 | 1.57366 / 0.33947 | 387 / 2 |
| Square, both | 99.126% / 99.825% / 96.491% / 90.164% | 0.01983 / 0.00223 | 0.56029 / 0.08101 | 12 / 0 |

| Input and relocation | Pure / boundary-adjacent quality min | Global quality p5 / median | Nodes / budget error | Accepted splits / collapses / swaps / moves |
| --- | --- | --- | --- | --- |
| Matched Mach, both | 0.47503 / 0.10620 | 0.89380 / 0.97695 | 20,761 / +3.805% | 21,125 / 7,493 / 12,486 / 140,580 |
| Retained cycle 1, both | 0.53586 / 0.14355 | 0.89233 / 0.97720 | 20,599 / +2.995% | 21,028 / 7,558 / 12,424 / 144,144 |
| Retained cycle 2, disabled | 0.33272 / 0.10172 | 0.86720 / 0.96844 | 34,824 / −0.503% | 24,524 / 10,299 / 14,385 / 205,998 |
| Retained cycle 2, enabled | 0.33272 / 0.10172 | 0.86786 / 0.96852 | 34,809 / −0.546% | 24,526 / 10,316 / 14,394 / 207,239 |
| Square, both | 0.74410 / 0.55644 | 0.86561 / 0.96730 | 766 / +15.710% | 752 / 562 / 241 / 4,592 |

| Input | Reference automatic status | With relocation | Enabled boundary moves, fixed / automatic |
| --- | --- | --- | ---: |
| Matched Mach | Interior convergence, pass 10 | Interior convergence, pass 10 | 0 / 0 |
| Retained cycle 1 | Interior convergence, pass 10 | Interior convergence, pass 10 | 0 / 0 |
| Retained cycle 2 | Stagnation, pass 14 | Stagnation, pass 14 | 551 / 546 |
| Square | Constrained convergence, pass 8 | Constrained convergence, pass 8 | 0 / 0 |

All eight original second-cycle marked violations were short edges on feasible segments, each with a recorded collapse length rejection. The two remaining segments are baseline IDs 582 and 589. At pass 20 their short edges measure 0.62018 and 0.62110 against a collapse threshold of 0.70711. Collapse still fails the length safeguard. The last relocation attempt at the adaptive endpoint reports length for segment 582 and cavity quality for 589. These are algorithmically blocked violations. The automatic runs retain the same two defects and therefore cannot declare interior convergence. All tested Euler relocation exports retain the 606 permanent boundary vertices, both marker labels, both components and the Euler characteristic of zero. Independent SU2 rereads give zero measured relative area change. A separate polygon-with-hole test accepts motion while preserving its arbitrary markers, permanent vertices and both components.

| Fixed workload | Reference / relocation wall time (s) | Reference / relocation peak RSS (MiB) | Direct boundary-relocation phase (s) |
| --- | --- | --- | ---: |
| Retained cycle 1 | 65.506 / 63.669 | 140.12 / 143.23 | 0.200 |
| Retained cycle 2 | 127.040 / 125.029 | 247.91 / 266.69 | 1.019 |
| Square | 2.678 / 2.674 | 53.91 / 53.22 | 0.055 |

The timed pairs include tracing and diagnostics. Some jobs overlapped on the same host. Whole-call differences mix system variation and different operation sequences. The fresh disabled cycle-2 repeat took 124.346 s and peaked at 267.62 MiB. The direct phase timer measures scheduling and candidate work and was 0.81% of the enabled cycle-2 fixed run. The automatic cycle-2 runs took 100.324 s and 98.010 s, respectively. No CFD or coupled-workflow speedup was measured. [Metric variation and decision](metric-gradation-investigation.md)

## Retained Euler behavior across budgets

The separate archived `run_008` was executed from `49c2085` using cold starts and the same physical conditions. Its adaptation history and solver histories provide a reference for later comparisons. The audit reports the last solve at each target budget. Residuals are SU2's stored log₁₀ RMS, and the final window is 100 inner iterations. Each of the sampled solves reached the iteration cap.

| Target / actual nodes | Remesh / CFD iterations | Final density / energy residual | Final CL / CD / CMz | CL range in last 100 iterations |
| --- | --- | --- | --- | ---: |
| Baseline / 7,129 | Baseline / 1,500 | −7.652 / −7.205 | 0.60671 / 0.035961 / 0.03172 | 0.000505 |
| 20,000 / 21,222 | Stagnation / 1,500 | −6.209 / −5.706 | 0.60443 / 0.032368 / 0.02629 | 0.000668 |
| 35,000 / 36,746 | Stagnation / 2,000 | −6.343 / −5.870 | 0.58965 / 0.032219 / 0.02158 | 0.000359 |
| 50,000 / 53,927 | Stagnation / 3,000 | −5.573 / −4.982 | 0.64388 / 0.035535 / 0.03664 | 0.000040 |

The audit transfers the preceding field onto the next mesh as conservative variables and reconstructs Mach. Area-weighted RMS differences from P1 integration of the nodal squared differences are 0.00290, 0.000980 and 0.00168. Forward/backward interpolation gives RMS sensitivities of 0.000095, 0.000116 and 0.000703 on the preceding meshes. The latter measures transfer sensitivity and is not an interpolation error bound. The aerodynamic coefficients still change between budgets, and the lack of iterative convergence prevents a spatial convergence conclusion. No physical validation was performed.

## Reproduction

Run from the repository root with the [verified project interpreter](environment.md#host-python). Choose a fresh ignored output directory for each repetition.

```bash
py=.PROJECT_CFDvenv/bin/python
case_dir=04_euler_simulations/NACA0012_Harris_M0791_AOAm014
kept="$case_dir/results/run_007"
work=local/mission-03-repeat
mkdir -p "$work/reference"
for mod in mesh_adaptation boundary_reference remeshing_convergence remeshing_history remeshing_populations; do
  git show "49c2085:02_mesh_adaptation/$mod.py" > "$work/reference/$mod.py"
done

"$py" -B -m unittest discover -s tests -v
for policy in original interior; do
  for variant in reference disabled relocation; do
    module=02_mesh_adaptation/mesh_adaptation.py
    extra=()
    [ "$variant" != reference ] || module="$work/reference/mesh_adaptation.py"
    [ "$variant" != relocation ] || extra=(--boundary-relocation)
    "$py" -B tests/benchmark_interior_convergence.py "$module" "$work/$policy-$variant" \
      --cycle 2 --input "$kept/cycle_02/subiter_01/adaptation_input.npz" \
      --baseline "$case_dir/baseline.su2" --config "$kept/adaptation.cfg" \
      --passes 20 --policy "$policy" --trace --inspect-boundary "${extra[@]}"
  done
  "$py" -B tests/report_interior_convergence.py "$work/$policy-disabled" \
    "$work/$policy-relocation" --reference "$work/$policy-reference"
done

"$py" -B tests/benchmark_interior_convergence.py 02_mesh_adaptation/mesh_adaptation.py \
  "$work/gradation" --cycle 2 --input "$kept/cycle_02/subiter_01/adaptation_input.npz" \
  --baseline "$case_dir/baseline.su2" --config "$kept/adaptation.cfg" \
  --gradation-diagnostics
"$py" -B tests/audit_euler_archive.py "$case_dir/results/run_008"
```

For retained cycle 1, change `--cycle 2` to `--cycle 1` and use `cycle_01/subiter_01/adaptation_input.npz`. For the matched case, use that NPZ path within `run_004` and the tracked `adaptation.cfg`. For the square, replace the input, baseline, configuration and cycle arguments with `--square 24`.

Run the host-only transfer using the same qualification driver. Swap the last mesh argument to `"$kept/baseline/mesh.su2"` for the identity case. To reproduce the second transfer, use the first adapted mesh and restart as source and `cycle_02/subiter_01/mesh.su2` as target.

```bash
"$py" -B tests/qualify_euler_restart.py "$kept/reference_config.cfg" \
  "$kept/baseline/mesh.su2" "$kept/baseline/restart_flow.csv" \
  "$kept/cycle_01/subiter_01/mesh.su2" "$work/host-transfer" --transfer-only
```

The native qualification at the Mission 03 reference `b2d2eac` used the commands below in order. The test D command shows the historical workflow interface. See the [current four-path invocation](workflow-configuration.md#standard-launch) for new runs. Choose a fresh value of `runtime` to repeat the tests. Each solver writes into its own directory under the existing bind mount. Tests A and B use one warm and one cold iteration, and test C uses 600 of each. The comparison retains full histories, state differences, timings and convergence statuses.

```bash
runtime=runs/mission-03-runtime
"$py" -B tests/qualify_euler_restart.py "$kept/reference_config.cfg" \
  "$kept/baseline/mesh.su2" "$kept/baseline/restart_flow.csv" \
  "$kept/baseline/mesh.su2" "$runtime/test-a" --iterations 1
"$py" -B tests/qualify_euler_restart.py "$kept/reference_config.cfg" \
  "$kept/baseline/mesh.su2" "$kept/baseline/restart_flow.csv" \
  "$kept/cycle_01/subiter_01/mesh.su2" "$runtime/test-b" --iterations 1
"$py" -B tests/qualify_euler_restart.py "$kept/reference_config.cfg" \
  "$kept/baseline/mesh.su2" "$kept/baseline/restart_flow.csv" \
  "$kept/cycle_01/subiter_01/mesh.su2" "$runtime/test-c" --iterations 600

(
  set -o noclobber
  cat "$kept/adaptation.cfg"
  printf '\nWARM_RESTART = YES\nBOUNDARY_RELOCATION = YES\n'
) > "$runtime/bounded.cfg"
mkdir -p "$runtime/matplotlib"
(
  set -o noclobber
  MPLCONFIGDIR="$runtime/matplotlib" MPLBACKEND=Agg \
    "$py" -B 03_adaptive_workflow/adaptive_workflow.py --no-monitor \
    "$case_dir/baseline.su2" "$case_dir/config.cfg" "$runtime/bounded.cfg" \
    > "$runtime/test-d.log" 2>&1
)
```

Test D uses two cycles of one adaptation and caps the three solves at 600 iterations. The workflow prints its new run directory. To audit the recorded geometry and inspect the automatically generated figures, substitute that directory below.

```bash
run="$case_dir/results/run_010"
"$py" -B tests/audit_boundary_workflow.py "$run"
find "$run/monitoring" -type f
```

Convergence speedup requires converged comparable histories and includes time spent transferring the solution.

## Final host verification

Tests A through D and the independent workflow audit are complete. The isolated native evidence is under `runs/mission-03-runtime/test-{a,b,c}/`. Test D is under the Euler case's `results/run_010/`, and `runs/mission-03-runtime/workflow-audit.json` records the detailed cross-checks.

The final host run passed all 69 tests in 27.012 s with CPython 3.14.7 and Matplotlib's Agg backend. The log is retained at `runs/mission-03-runtime/final-host-tests.log`. The run used the following commands from the repository root.

```bash
py=.PROJECT_CFDvenv/bin/python
"$py" -B -c 'from pathlib import Path; import sys; p=Path(".PROJECT_CFDvenv").absolute(); assert Path(sys.prefix)==p and Path(sys.executable).parent==p/"bin"; print(sys.executable)' &&
MPLBACKEND=Agg MPLCONFIGDIR="$PWD/runs/mission-03-runtime/matplotlib" \
  "$py" -B -m unittest discover -s tests -v
```

The second refactoring's bounded qualification is complete. Production convergence and physical validation remain separate questions.
