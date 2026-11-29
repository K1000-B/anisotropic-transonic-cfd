# Mission 02 bis verification

## Reference and diagnostic experiment

The repository was clean at Mission 02 commit `a51f57d` on `refactor/mesh-adaptation-v2`. All 41 existing tests passed before changes. The first experiment added population observations while retaining the Mission 02 stopping policy, numerical operations and 20-pass cap. The retained first Mach input from `run_004`, baseline mesh, case controls and target of 20,000 nodes reproduce the matched V2.2 comparison.

The reference and diagnosed runs had identical input hashes, source tensor hashes, ordered numerical decision digests, SU2 bytes and every pre-existing non-timing CSV value. The reference tensor digest was `52d589a76acbd65428b8ceafa8699660373e34c14927e5e213aecb9bfd3bc1ee`. Their exported mesh SHA-256 was `29ae229f64000f5b872980201de3e91af595ec5b983d53f66505a46f9d08c36d`. The run ended with 20,761 nodes, a +3.805% budget discrepancy and `iteration_limit`.

| Population at pass 20 | Pure interior | Boundary-influenced |
| --- | ---: | ---: |
| Edge count | 59,188 | 2,340 |
| Edge population fraction | 96.197% | 3.803% |
| Raw edge conformity | 99.899% | 62.479% |
| Short / long edges | 60 / 0 | 878 / 0 |
| Logarithmic violation RMS | 0.002026 | 0.607663 |
| Maximum log violation | 0.16430 | 2.46046 |
| Unresolved violations | 60 | 416 |
| Algorithmically blocked violations | 57 | 416 |
| Other unresolved violations | 3 | 0 |
| Share of all unresolved violations | 12.605% | 87.395% |
| Triangle population fraction | 97.130% | 2.870% |
| Triangle count | 39,597 | 1,170 |
| Minimum metric quality | 0.47503 | 0.10620 |
| Fifth-percentile metric quality | 0.90633 | 0.30621 |
| Median metric quality | 0.97752 | 0.87134 |
| Below-0.20 triangle count | 0 | 13 |
| Below-0.20 fraction within the population | 0% | 1.111% |
| Share of below-0.20 triangles | 0% | 100% |

The complete mesh contains 61,528 edges, 40,767 triangles, 938 short edges and zero long edges. All 462 geometrically unavoidable edge violations were in the boundary-influenced population. The global raw conformity was 98.475%, global violation RMS 0.11852, metric quality p5 0.89380 and median 0.97695. Its 13 below-target triangles represent 0.03189% of the complete population. The worst edge and worst triangle belonged to the boundary-influenced population. Its maximum unresolved log violation was 1.64090, as recorded by Mission 02's constrained maximum. The separate raw maximum of 2.46046 includes the mandatory short marked segments. All non-exempt marked edges conformed.

The defects are predominantly associated with boundary-adjacent topology, but 60 interior defects remain. Their magnitudes and the interior quality meet the existing tolerances. At the same pass, the global minimum quality and constrained maximum still fail the earlier success criterion. The new policy therefore uses the precisely defined interior population and explicitly reports the remaining boundary-associated defects. The analysis does not certify all such defects as geometrically unavoidable.

The rejection counts below aggregate attempted cavities across passes 1–20. The cavity population is measured immediately before each attempted operation, so its classification can differ from an entity's final population.

| Population / operation | Boundary | Topology | Geometry | Quality | Length | Source support | Other |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Pure interior split | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Pure interior collapse | 0 | 6 | 24 | 21 | 2,618 | 0 | 4,349 |
| Pure interior swap | 0 | 39 | 17,772 | 1,089,661 | 577 | 0 | 0 |
| Pure interior relocation | 0 | 0 | 0 | 228,198 | 3,600 | 0 | 0 |
| Boundary-influenced split | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Boundary-influenced collapse | 9,240 | 0 | 6,987 | 94 | 1,105 | 0 | 183 |
| Boundary-influenced swap | 0 | 0 | 7,804 | 23,478 | 269 | 0 | 0 |
| Boundary-influenced relocation | 0 | 0 | 0 | 6,295 | 343 | 0 | 0 |

A rejected quality-improving swap or relocation is an ordinary local algorithm decision. The counts do not measure the number of invalid committed cells. The source metric field and integration method were preserved, and no new source metric queries are needed for the population reductions.

## Stopping experiment

For the matched Mach input, the original policy reaches 20 passes. Mission 02 practical convergence reports stagnation at pass 15. The new policy reaches `interior_convergence` at pass 10, with 20,791 nodes and a +3.955% budget discrepancy. It evaluates 39,657 pure interior triangles out of 40,827, with conformity 99.884%, RMS violation 0.002012, maximum violation 0.16430 and quality minimum 0.47503. All five completed passes in the observation window satisfy the existing motion, activity, quality and defect limits, including zero unresolved marked boundary violations. At this earlier stop, 69 pure interior and 416 boundary-influenced unresolved violations remain. These counts remain in the CSV.

The strict, constrained and stagnation definitions retain their Mission 02 meanings. The additional success status describes the evaluated topological population, which is explicitly displayed as a fraction of the mesh. It makes no claim about iterative CFD convergence, spatial error or physical validation.

## Multi-input comparison

Both retained Mission 02 qualification inputs were replayed independently with their original cycle controls and fixed baseline. The synthetic case is a perturbed 24 × 24 grid on a square, with a smooth analytical scalar sensor and a marker named `polygon`. It exercises the same metric construction and remeshing entry point.

| Input, 20 passes | Global / pure / influenced conformity | Global / pure RMS | Global / pure maximum | Nodes / budget error |
| --- | ---: | ---: | ---: | ---: |
| Matched Mach | 98.475% / 99.899% / 62.479% | 0.11852 / 0.00203 | 2.46046 / 0.16430 | 20,761 / +3.805% |
| Qualification cycle 1 | 98.454% / 99.872% / 62.704% | 0.11937 / 0.00262 | 2.61257 / 0.25518 | 20,599 / +2.995% |
| Qualification cycle 2 | 99.128% / 99.750% / 77.353% | 0.03198 / 0.00387 | 1.57366 / 0.33947 | 34,824 / -0.503% |
| Square, 24 × 24 | 99.126% / 99.825% / 96.491% | 0.01983 / 0.00223 | 0.56029 / 0.08101 | 766 / +15.710% |

| Input, 20 passes | Global / pure quality minimum | Influenced quality min / p5 / median | Pure unresolved / influenced unresolved | Excluded edges / triangles | Unresolved marked edges |
| --- | ---: | ---: | ---: | ---: | ---: |
| Matched Mach | 0.10620 / 0.47503 | 0.10620 / 0.30621 / 0.87134 | 60 / 416 | 3.803% / 2.870% | 0 |
| Qualification cycle 1 | 0.14355 / 0.53586 | 0.14355 / 0.32705 / 0.86391 | 75 / 408 | 3.817% / 2.880% | 0 |
| Qualification cycle 2 | 0.10172 / 0.33272 | 0.10172 / 0.47995 / 0.89566 | 252 / 265 | 2.779% / 2.096% | 8 |
| Square, 24 × 24 | 0.55644 / 0.74410 | 0.55644 / 0.82479 / 0.95983 | 3 / 4 | 20.985% / 16.193% | 0 |

| Input | V2.2 | V2.3 | V2.4 | V2.4 nodes / budget error |
| --- | --- | --- | --- | ---: |
| Matched Mach | iteration_limit, 20 passes | stagnation, 15 passes | interior_convergence, 10 passes | 20,791 / +3.955% |
| Qualification cycle 1 | iteration_limit, 20 passes | stagnation, 16 passes | interior_convergence, 10 passes | 20,622 / +3.110% |
| Qualification cycle 2 | iteration_limit, 20 passes | stagnation, 14 passes | stagnation, 14 passes | 34,837 / -0.466% |
| Square, 24 × 24 | iteration_limit, 20 passes | constrained_convergence, 8 passes | constrained_convergence, 8 passes | 766 / +15.710% |

All four fixed-pass revision pairs matched the source tensors, ordered decision trace, coordinates, connectivity and marker representation. Every previous non-timing diagnostic matched. The pass-specific decision hashes also verified the automatic run prefixes for both qualification cycles and the polygon.

The second qualification input retained eight unresolved marked edges from pass 3 onward. At pass 20, its pure interior quality minimum was 0.33272 and its maximum violation 0.33947. These satisfy the interior metric thresholds, but the marked-edge requirement prevents an interior success status. The earlier global policy and the new policy both stopped by stagnation at pass 14. This preserves the boundary feasibility classification even when the pure interior is satisfactory.

At pass 20, all below-target triangles remained boundary-adjacent for the retained Mach cases: 13 for the matched case, ten for qualification cycle 1, and two for qualification cycle 2. No below-target triangle was found in either population for the synthetic square. The square reaches the earlier constrained success condition and retains that higher-priority status with the new option enabled.

| Input, 20 passes | Pure quality p5 | Pure quality median | Below-target triangles, pure / influenced |
| --- | ---: | ---: | ---: |
| Matched Mach | 0.90633 | 0.97752 | 0 / 13 |
| Qualification cycle 1 | 0.90773 | 0.97782 | 0 / 10 |
| Qualification cycle 2 | 0.87492 | 0.96901 | 0 / 2 |
| Square | 0.88141 | 0.96849 | 0 / 0 |

## Performance

All fixed-pass benchmarks include metric construction, the existing numerical checks, diagnostics and mesh export. The full 20-pass pairs used the ordered trace in both revisions. Three additional interleaved two-pass pairs on the matched Mach input disabled tracing and live rendering. Each benchmark uses a fresh process. The observer's cavity attribution and pass reductions are included in these measurements. CPU affinity and host background work were uncontrolled.

| Revision, two passes | Median wall time [range], s | Median peak RSS, MiB | Pass CSV bytes |
| --- | ---: | ---: | ---: |
| Mission 02 | 6.682 [6.635, 6.759] | 107.58 | 13,821 |
| Mission 02 bis | 7.172 [7.103, 7.187] | 111.14 | 21,695 |

The untraced median increased by 0.490 s (7.33%). The extra CSV columns preserve population and rejection detail. The observer performs connectivity reductions and local cavity classification, with no added metric integrations.

| Input, 20 traced passes | Mission 02 wall time, s | With population diagnostics, s | Added time |
| --- | ---: | ---: | ---: |
| Matched Mach | 56.508 | 64.425 | +14.01% |
| Qualification cycle 1 | 56.939 | 64.945 | +14.06% |
| Qualification cycle 2 | 113.899 | 129.775 | +13.94% |
| Square | 2.368 | 2.574 | +8.72% |

| Input | V2.3 wall time, s | V2.4 wall time, s |
| --- | ---: | ---: |
| Matched Mach | 45.646 | 38.952 |
| Qualification cycle 1 | 48.350 | 35.735 |
| Qualification cycle 2 | 89.410 | 97.202 |
| Square | 1.308 | 1.436 |

The automatic timing comparison includes different pass counts. The second-cycle and square automatic runs overlapped the separate exported-prefix checks, so their wall times are descriptive execution records. The full-pass regression and untraced pairs quantify the added observation work. Earlier termination reduces work on the two successful interior cases, while the boundary-blocked case retains its earlier stopping point.

To repeat the short timing assessment, use the same benchmark commands without `--trace`, add `--passes 2`, and alternate revisions in fresh output directories. Both revisions in every timing pair exported the same numerical mesh. The reductions remain approximately linear in the active edge and triangle populations. Cavity attribution costs scale with the local operation stencil.

## Regression checks and limitations

All 56 host tests pass. Population masks are rebuilt after topology edits and include arbitrary marker names, multiple boundary components, inserted boundary vertices and reused slots. Tests cover empty interiors and the case of a pure interior triangle with no pure interior edge. A valid polygonal mesh with poor boundary-adjacent quality demonstrates an interior success outcome. Tests also retain failure for an unresolved interior magnitude, an unresolved marked edge, excessive global activity or movement, an insufficient observation window, and final mesh validity errors.

A structural source regression compares the Mission 02 definitions of the Hessian and metric routines, exact source metric, working mesh, remesher operations and SU2 writer. Those definitions are unchanged. A subprocess regression on a deterministic square checks the earlier policy with interior convergence disabled, including input and source tensor identity, the ordered decision trace, all earlier non-timing statistics and byte-identical SU2 export. The live and workflow tests cover the additional status and preserve historical CSV reading.

The measured evidence concerns remeshing of retained solution fields. The multi-cycle inputs are re-used from the completed Mission 02 Euler qualification. Interior convergence is distinct from CFD iterative convergence, spatial discretization convergence and physical validation. The evaluated interior fraction can change between passes and cycles. The boundary-associated population is precisely the one-ring vertex-incidence definition in the request. It is never enlarged to obtain a favorable result.

## Reproduction

After the interpreter check in [environment.md](environment.md), prepare the immutable Mission 02 modules from Git and run the matched case:

```sh
work=local/mission-02-bis
case_dir=04_euler_simulations/NACA0012_Harris_M0791_AOAm014
mkdir -p "$work/reference"
for module in mesh_adaptation remeshing_convergence remeshing_history boundary_reference; do
  git show a51f57d:02_mesh_adaptation/$module.py > "$work/reference/$module.py"
done

.PROJECT_CFDvenv/bin/python -B -m unittest discover -s tests -v
.PROJECT_CFDvenv/bin/python -B tests/benchmark_interior_convergence.py \
  "$work/reference/mesh_adaptation.py" "$work/repeat-reference" \
  --input "$case_dir/results/run_004/cycle_01/subiter_01/adaptation_input.npz" \
  --baseline "$case_dir/baseline.su2" --config "$case_dir/adaptation.cfg" --trace
.PROJECT_CFDvenv/bin/python -B tests/benchmark_interior_convergence.py \
  02_mesh_adaptation/mesh_adaptation.py "$work/repeat-original" \
  --input "$case_dir/results/run_004/cycle_01/subiter_01/adaptation_input.npz" \
  --baseline "$case_dir/baseline.su2" --config "$case_dir/adaptation.cfg" --trace
.PROJECT_CFDvenv/bin/python -B tests/report_interior_convergence.py \
  "$work/repeat-original" --reference "$work/repeat-reference"
```

The default policy is original and the cap is 20 passes. Repeat the selected module with `--policy practical` to enable the Mission 02 policy, or use the current module with `--policy interior` for the additional stopping condition. Choose fresh output directory names. The driver records pass-prefix decision hashes, input and tensor hashes, mesh hashes, runtime, peak RSS, and all diagnostic CSV rows.

For the multi-cycle inputs, substitute `run_007/cycle_01/subiter_01/adaptation_input.npz` or `run_007/cycle_02/subiter_01/adaptation_input.npz`, use `--config "$case_dir/results/run_007/adaptation.cfg"` and set `--cycle 1` or `--cycle 2`. Evaluate both revisions at the same cap before comparing their stopping policies. For the square benchmark, replace `--input`, `--baseline` and `--config` with `--square 24`. The polygon uses its generated input boundary as the permanent reference.

To verify an earlier stopped output against Mission 02, run the reference module with `--passes N` for its reported pass number, and compare `mesh.su2` with `cmp`. The reference full-run `pass_decisions_sha256[N]` must also equal the stopped run's final `decisions_sha256`. This verifies that termination retains the same numerical prefix. Benchmark artifacts remain under ignored `local/`; the original Euler solution archives remain in their ignored run directories.
