# Project status and decisions

Last updated: 2026-12-08.

## Solution-driven Euler-to-RANS remesher

[rans_remesher.m](../05_rans_simulations/RANS_Mesher/rans_remesher.m) is the standalone MATLAB script that uses the Euler flow field to size the boundary layer and refine the wall around detected shocks. Run `rans_remesher` in a working directory containing the script, `mesh_euler.su2`, `flow.csv` and `rans_mesh.cfg`. The script writes `mesh_rans.su2` there and opens six docked MATLAB figures when `PLOT_MESH = YES`. Qualification uses working copies under the ignored case results directory.

The supplied CSV coordinates exactly match the Euler coordinates rounded to single precision. The old nearest-neighbor match exceeded its absolute tolerance at 69 points, with a maximum discrepancy of `3.60445e-6`. Matching the stored precision recovered all 51,413 point pairs without changing mesh coordinates. The display failure came from MATLAB interpreting `Selected` as a legend property. The transition uses the exposed cavity edges directly as constrained Delaunay boundaries, and cavity extraction keeps collinear wake edges in its polygon. The SU2, CSV and CFG inputs were preserved byte for byte.

MATLAB R2026a Update 3 completed `RANS_Mesher/results/run_005` with 67,717 points, 65,519 triangles and 34,649 quadrilaterals. An independent read of the exported SU2 mesh recovered the exact coordinates and ordered connectivity of 64,133 retained Euler triangles and the original farfield marker. The audit checked positive cell areas, convex quadrilaterals, opposite incidence at every internal edge and the two simple marker loops. The cell areas recovered the domain area within `5.09e-11`. The 56 normal layers, 40 fan sectors, 1,985 wake cells, 1,346 transition triangles and six saved figures were verified. The local run retains the source and input snapshots, hashes, MATLAB audit and final outputs. The evidence is geometric and applies to the supplied case. RANS solver qualification remains pending.

The display follow-up keeps the six figures in a shared tabbed container. Each of the five mesh views draws its visible edges into one 1,200-by-480 indexed image. The five images hold 2,880,000 bytes of indexed data in total, and zoom detail is limited by that resolution. The shock overlay and boundary-layer curves remain native MATLAB lines. MATLAB rendered and captured each figure individually in `RANS_Mesher/results/run_008`. A second run with normal visibility rendered each plot with all six tabs open and exited successfully. Both runs reproduced the previously qualified SU2 file byte for byte.

The mesh views now rasterize at twice the display resolution and average each 2-by-2 pixel block on the CPU. The displayed images keep their 1,200-by-480 indexed format. The views use chord-normalized axes and the final hybrid plot includes a key for the four mesh regions. MATLAB rendered and saved all six figures with their tabs open in `RANS_Mesher/results/run_010`. The five indexed images still total 2,880,000 bytes, and the exported SU2 file matched the qualified mesh byte for byte.

## Standalone RANS mesher

The standalone MATLAB mesher uses an elliptical cavity and derives tangential spacing from the Euler wall edges. On the local Euler mesh, the 38- and 70-layer conversions each preserved all original wall nodes and all triangles outside their prescribed cavities. [Settings, geometry checks and reproduction](../05_rans_simulations/README.md#standalone-euler-to-rans-mesher)

The 38-layer case now uses more advancing fronts and conforming wall-normal edge refinement in the remaining gap. The audited internal 90th-percentile height ratio fell from 4.11 to 1.68, with the original first-triangle heights and exterior mesh preserved. [Normal transition verification](../05_rans_simulations/README.md#normal-transition-verification)

## Main integration

The `refactor/mesh-adaptation-v2` implementation and current Euler case were merged into `main` with a merge commit. The merge preserves the workflow implementation, case inputs and per-case `results/run_NNN/` convention.

All 78 host tests passed in the designated project environment. The four-path CLI accepted the tracked Euler mesh and configuration files through a simulated Docker preflight. The automated suite exercised cold and warm workflow paths with a simulated solver. Native SU2 execution was not repeated for this merge. [Earlier native qualification](workflow-configuration-verification.md)

## OVH compute branch

The active development case is `04_euler_simulations/NACA0012_Harris_Ma0p76_AOA2p88deg_EULER`. Its three configuration files and initial triangular mesh record the supplied inputs. The earlier case is reproducible from Git history.

The closed trailing-edge coefficient is a development input. A local headless Gmsh trial emitted degenerate cap warnings and produced no surface elements. The previous finite-thickness geometry regenerated the checked-in Euler mesh byte for byte and is the geometry selected for the compute branch. The standalone MATLAB hybrid RANS mesher and its parameter file are development sources. Its sample input and generated hybrid output are kept locally, and a complete RANS case for the triangular adaptive workflow remains unavailable.

The deployment target is the `ovh-compute` branch. It uses Ubuntu host Python with NumPy, the existing writable Docker bind mount and the existing SU2/OpenMPI container. The Euler case sets eight MPI ranks in its workflow configuration and disables GUI and figure exports by default. Matplotlib is optional for headless figures. Gmsh is optional for mesh regeneration. Server permissions, image behavior and end-to-end execution require OVH verification.

## Final configuration refactoring

The standard Euler workflow now takes the mesh and the three case files `config.cfg`, `adaptation.cfg` and `workflow.cfg`. The existing Euler case keeps its physical configuration, scientific schedule and mesh. The run snapshots all three files and records the resolved execution settings. The previous three-path command remains available during migration. [Inventory, parameter reference and launch command](workflow-configuration.md)

The final host suite passed 78 tests. The legacy/new regression matched the source tensors, operation trace, termination, SU2 mesh and effective solve configs. The retained second-cycle benchmark also matched the numerical reference `b2d2eac`. The bounded four-rank Euler run `run_011` verified cold baseline startup, native warm restart, preserved boundary geometry and the configured headless PNG summary. Both solves reached their 100-iteration caps. [Verification and reproduction](workflow-configuration-verification.md)

## Second refactoring, Mission 03

The branch includes steady Euler warm-start transfer, optional relocation of adaptive marked vertices along their original segments and compact monitoring indicators. The final host rerun passed all 69 tests. Mission 02 bis remains reproducible at `49c2085`. The disabled-feature regression matches its ordered numerical decisions, source metric and SU2 output bytes on the second retained cycle.

With relocation enabled, the second retained cycle retains two of the eight formerly unresolved marked-edge defects and still stops by stagnation at pass 14. The first retained cycle and matched Mach input retain interior convergence at pass 10. The original polygonal geometry and marker components are preserved. The metric-variation investigation retained the bounded optimal metric unchanged. [Numerical verification and reproduction](mission-03-verification.md) · [Metric variation](metric-gradation-investigation.md)

The second refactoring's bounded qualification is complete. Native tests A through D used SU2 8.5.0 on four MPI ranks and verified restart consumption on the original and adapted meshes. Both matched 600-iteration cases reached the limit. The two-cycle workflow in `run_010` completed with one cold and two warm solves. The independent audit confirmed the predecessor mesh and solution associations, admissibility, permanent boundary geometry and monitoring outputs. No runtime code correction was required. [Verification report and reproduction commands](mission-03-verification.md) · [Transfer and SU2 contract](euler-warm-restart.md)

## Second refactoring, Mission 02 bis

The branch adds connectivity-defined pure interior and boundary-influenced populations, per-pass diagnostics and the optional interior stopping criterion. Mission 02 remains reproducible at `a51f57d`. The numerical mesh operations and source metric routines retain their Mission 02 definitions. All 56 host tests pass, including fixed-policy trace and SU2-byte regressions and historical monitoring checks.

The matched 20-pass case places 416 of its 476 unresolved defects and all 13 below-target triangles in the boundary-influenced population. The new policy reaches interior convergence at pass 10 on that input and on the first retained `run_007` input. The second retained input keeps stagnation at pass 14 because eight marked-edge defects remain unresolved. The deterministic square retains its earlier constrained convergence outcome at pass 8. All automatically stopped outputs match the Mission 02 numerical prefix. The assessment reuses stored CFD fields and establishes numerical remeshing behavior. [Definitions and configuration](interior-convergence.md). [Scientific verification and measured cost](interior-verification.md).

## Second refactoring, Mission 02

The original polygonal boundary and its minimum segmentation are now retained across adaptive workflow cycles. Boundary refinement, adaptive boundary vertex removal and interior-to-boundary collapse were verified. Existing fixed-boundary behavior remains available. Practical convergence and stagnation are distinct from strict convergence, and the live system continues to use two tabs with three plots each.

On the matched retained Mach input, the 20-pass adaptive comparison increased raw boundary conformity from 9.41% to 38.81%. The practical criterion stopped at pass 15 with a stagnation outcome and retained 462 unavoidable boundary violations and 477 unresolved violations. In `run_007`, three Euler solves completed on four MPI ranks over the baseline and two adapted meshes. All 606 permanent boundary vertices, both components and both markers were recovered, with zero measured relative area change. The second adaptation performed 11 boundary collapses after reimport. Both remeshes reported stagnation, and all three CFD solves reached the 600-iteration qualification limit. [Verification and performance](boundary-verification.md). [Geometry, criteria and configuration](boundary-adaptation.md).

## Second refactoring, Mission 01

Mission 01 added per-pass and per-marker convergence diagnostics, an independent two-tab live monitor, and offline figure regeneration. Its completed code is preserved at `9a30685`. The pre-existing MPI runner and case inputs are preserved on `refactor/high-performance-anisotropic-remesher` at `f3a5ae5`. Detailed figures are generated at workflow completion or on explicit request.

The 27 host tests pass. The full first 20-pass remesh from the unmodified Euler input produced the same ordered operation trace, metric arrays, SU2 mesh and termination status with and without the observer. The archived completed workflow `run_003` supplied the CFD replay. Real SU2 8.5.0 execution with four MPI ranks and live histories was exercised separately in `run_004`. The refinement used those saved data and the already-running calculation. The [verification report](monitoring-verification.md) records the run evidence, PNG/PDF exports and measured cost. [Monitoring guide](remeshing-monitoring.md).

## High-performance remesher branch

The local `refactor/high-performance-anisotropic-remesher` branch implements and verifies the requested redesign. The pre-rewrite geometry, controls and source were recorded in `9cb7da17ca68d4e5de14d77ab58c0a7d9499958a` on `main` before branching. The redesign retains the triangular fixed-source P1 formulation and the workflow's public contracts. All input markers now receive immutable boundary protection. The previous baseline reference artifacts were moved byte-for-byte to `01_baseline_mesh/reference_old/` in the reference commit.

Sixteen host tests pass. The retained Euler Mach workload and the largest paired synthetic workload exceeded 10×, and a larger synthetic run completed within the memory budget. Host extraction, remeshing, SU2-format export and reread were verified. Native SU2 integration remains pending because automatic review blocked the proposed bounded solver execution under the earlier SU2 launch restriction. [Benchmark methods, measurements and verification limits](remesher-benchmark.md) own the evidence.

The branch stays local under the mission's Git instructions. A case input mesh change that appeared after branching was preserved outside the implementation commits.

## State before the remesher rewrite

Initialization, historical runtime qualification and baseline generation are complete. The user selected NACA 0012. Its stage contains native reusable geometry, a parametric triangular C-layout, a specialized verifier and a reviewed reference snapshot (7154 nodes, 13702 triangles). Gmsh coherence, quantitative geometry/topology/quality checks, native SU2 export comparison and visual inspection passed; default MSH regeneration was byte-identical. These previously established results are preserved. Details and limitations are owned by `01_baseline_mesh/README.md`.

Three elementary Python programs are present in stage 02 (`1fa3b8b`). That commit removed the LaTeX files previously added by `e30df92`; their historical state is preserved without restoration. Mission 03 implements `03_adaptive_workflow/adaptive_workflow.py`, minimal diagnostics/runner compatibility changes, per-case results ignore rules and consistent documentation. Its review was static only: no Python interpreter/import/compilation, test, fixture, Docker/SU2 command, mesh/plot/result generation or installation was performed during that mission. Subsequent user-run baseline evidence is described below; complete workflow and physical validation remain pending.

| Component | Status |
| --- | --- |
| Baseline mesh generation | Previously generated and geometrically verified; evidence retained |
| Existing extraction implementation | Present; source unchanged in Mission 03 |
| Existing mesh adaptation implementation | Targeted roundoff regression repaired; seven analytical tests pass; complete verification pending |
| Existing Docker CFD runner | Present; minimal launch/log/mount/interruption compatibility changes |
| Automated adaptive workflow | Subsequent local history records eight adapted solves; interrupted at cycle 3/subiteration 3; convergence not established |
| Repository documentation | Updated for actual interfaces and architecture |
| Static source code review | Completed for implementation and current metric-coverage changes |
| Workflow runtime testing | Partial host and user-run evidence; full completion not established |
| Docker integration testing | Not performed in Mission 03; historical diagnostics below remain valid within their original scope |
| CFD integration testing | User baseline/adapted solve outputs observed; complete qualification pending |
| Numerical validation of the complete workflow | Pending |
| Performance assessment | Pending |
| Hybrid RANS mesh adaptation | Not implemented in this mission |
| Experimental validation | No approved dataset or validation result |

### Subsequent user baseline and log-screening correction

On 2026-11-28 the user supplied a real baseline execution log. Read-only inspection of the retained local `run_001/baseline/` confirmed the same log and the presence of its mesh, plot, local configuration, ASCII restart, VTU and numerical history. SU2 8.5.0 reported its density-residual criterion satisfied at zero-based iteration 129 (130 iterations); the final history records `rms[Rho] = -8.005902785` against the configured -8 threshold. The log shows container start, solver success and container stop. This is evidence for that execution path and that stopping criterion, not physical validation or proof that every required quantity is sufficiently converged.

The workflow then rejected the baseline because its broad non-finite log regex matched the ordinary freestream sentence "No restart solution, use the values at infinity (freestream)." This was the only matching log line found by text inspection. Source screening now requires an explicit failure diagnostic or a delimited numerical token, with the offending log line/number included on failure. Existing finite-value checks of numerical history/restart arrays are retained.

The correction received static source/diff review only; the agent executed no Python, test, Docker/SU2 command or CFD rerun. The repaired parser and subsequent extraction/adaptation loop still require runtime confirmation. Original `run_001` artifacts and its failure report were not modified. Automatic resume is not implemented; a future full invocation reserves the next run and repeats the baseline.

### User rerun: source-domain edge coverage failure

A subsequent user-supplied log passed baseline output screening and extracted Mach successfully into the seven-array NPZ. The first cycle/subiteration then constructed its metric, reported initial remeshing statistics and stopped with `ValueError: Edge leaves the source domain.` No completed remeshing pass or adapted CFD solve was reported.

Static inspection locates this exception in `build_metric_field`'s `edge_pieces`: the source-triangle intervals leave a gap larger than `BARY_TOL` along an evaluated segment. The message records neither endpoints nor boundary tag, so the failing edge and the underlying geometric/search/tolerance cause are unresolved. It cannot currently be attributed to the outlet. The case assigns the marker named `outlet` to `MARKER_FAR`; its name does not prescribe a pressure-outlet condition. The earlier `SURFACE_PRESSURE_DROP` warning did not prevent the baseline solve from finishing.

Diagnosis requires the failing segment coordinates, operation and boundary marker, together with the coverage gap and tolerance. No boundary-policy or numerical-algorithm change, Python execution, Docker/SU2 command or simulation was made during this read-only source diagnosis; only this status record was updated.

### Source-domain robustness repair (pending runtime confirmation)

The user subsequently requested a repair. Source inspection identified two numerical consistency issues and an acceptance gap: midpoint evaluation used a different segment orientation from length evaluation; a segment contained in one source triangle was unnecessarily subjected to general interval clipping; and split/swap candidates could be committed without checking complete new-edge metric coverage. The earlier log does not identify which of these triggered its specific failure.

The repair shares canonical segment ordering, directly integrates the affine metric when one source triangle contains both endpoints, and validates coverage of every changed candidate edge before committing local edits. It keeps `BARY_TOL`, pointwise barycentric cleanup, multi-triangle integration, metric-size/anisotropy bounds, all physical/adaptation inputs and boundary policy. Uncovered proposed edges are rejected locally, while failures on actual working edges still stop explicitly with operation, vertex IDs/tag, endpoints and gap diagnostics.

Static source/diff review checked array dimensions, affine-integration equivalence, direction symmetry, all local-operation call paths and error handling. No Python interpreter, import, compilation, test, numerical diagnostic, remeshing/CFD execution or Docker command was run for this repair. No output was generated or altered, and pre-existing local edits were preserved. Resolution of the reported run, computational overhead and complete workflow convergence remain unverified pending the user's next execution.

Public repository: [K1000-B/anisotropic-transonic-cfd](https://github.com/K1000-B/anisotropic-transonic-cfd). `main` is the primary integration branch; development used `codex/02-mesh-adaptation` and its HTTPS origin upstream. Git history records commits/publication; check the actual current branch and synchronization each session rather than treating this document as a live monitor.

### Authorized runtime diagnosis, then stopped by the user

The user authorized tests and initially CFD, then prohibited SU2 launches and finally requested that work stop. No SU2 solve was launched in this debugging session. The existing container was inspected only; its stopped state and image identity were read without starting or modifying it.

Host diagnostics in the designated environment reproduced the reported segment failure on retained `run_002` data with an identity metric. Its first endpoint is exactly original vertex 2155, but one incident source triangle evaluates a barycentric weight as `-2.220446049250313e-16`. Point containment accepted this roundoff while strict-zero interval clipping manufactured the reported `2.2723788527511536e-10` parameter gap. The repair consistently uses `w >= -BARY_TOL` for both operations, retains normalized nonnegative interpolation weights, filters search candidates by conservatively padded boxes, and rejects unsupported proposed swap diagonals locally.

Seven analytical standard-library unittest regressions passed. The actual reported segment then matched its Euclidean length exactly under an identity metric and its midpoint bisected that length within tolerance. A comparison on 100 sampled source edges agreed before/after the search filter and with Euclidean references. These checks do not establish full adaptation or CFD correctness.

At the stop, ignored `run_003` held a slower trial intentionally interrupted during pass 2 after pass 1, with its executed source snapshot. `run_004` held unchanged baseline artifacts copied from `run_002`, source/input hashes, a local qualification driver, search-comparison data and the remeshing log. It used the original first-cycle controls and completed six passes without the reported coverage error, then was interrupted during pass 7 at the user's stop request. Final mesh export and independent exported-mesh verification were not reached in that trial. No completed adaptation or CFD validation was claimed. Edits were left uncommitted at that stop; the user subsequently authorized their publication. Those two debug directories were not present at the 2026-11-29 publication review, so this paragraph records historical evidence rather than guaranteeing current retention of those artifacts.

### Publication and main integration request, 2026-11-29

The user requested that the repository changes be committed and merged into `main`. This authorizes Git publication, not restarting remeshing or SU2. The seven existing analytical tests were rerun in the verified project environment and passed; no remesher, Docker command or SU2 execution was started during publication preparation.

The current exploratory Euler inputs are included without retuning. Their `baseline.su2` is byte-identical to the former stage-01 reference, and its move is documented in the baseline/case READMEs. The case now specifies `REMESH_MAX_ITER=2`, preserving the user's current setting rather than the value 10 retained in the interrupted debugging trials. The coauthored Word report remains local at the user's explicit request, with a repository-local Git exclusion; its contents are not published. Environment files, local archives and generated results remain excluded.

Read-only inspection of the current local `run_002` history found baseline plus eight recorded adaptations through cycle 3/subiteration 2; its failure report records `KeyboardInterrupt` at cycle 3/subiteration 3. Later recorded CFD solves reached their iteration limits without confirmed convergence. These files show further user execution beyond the earlier diagnosis, not complete workflow verification, spatial convergence or physical validation. They remain ignored and are not part of the source publication.

## Organization decisions

| Decision | Rationale |
| --- | --- |
| Root instructions plus focused `docs/` files | Durable session entry; separate ownership of rules, science, environment and progress |
| Seven numbered scientific-stage directories with local READMEs | Make the requested scientific sequence explicit without fake programs or data |
| Preserve the three elementary stage-02 programs and one procedural stage-03 orchestrator | Mission 03 explicitly supersedes the earlier proposed `src/` relocation; direct function imports without duplicated algorithms/classes |
| Existing designated host venv; no new dependency installation | Respect the supplied environment; record its inventory without inventing project requirements |
| Non-interactive Docker exec with explicit wrapper activation | Avoid terminal interaction and distinguish executable availability from Python initialization |
| Ignored local path settings and external-document mapping | Keep private host paths and protected originals out of public content |
| Per-case adaptive `results/run_NNN/`; root baseline runs/report outputs retained | Separate Euler/RANS calculations and source inputs; reviewed references remain trackable without blanket format ignores |
| `main`, atomic Conventional Commits and ordinary pushes | Simple workflow; branches/review when useful; no history rewriting |
| No custom skill, CI, automation or license grant | No present need for extra infrastructure; ownership and licensing still require review |

The proposed license for original code remains [MIT](https://choosealicense.com/licenses/mit/), pending explicit approval and ownership/coauthor checks. No license has been applied. Documentation/data or third-party code may require separate terms.

## Completed work and evidence

- Initial foundations were committed and published as `f6f651b` and `5b76b97`; public visibility was verified, including without authentication.
- Inspected the user-designated host Python; checked interpreter identity, package inventory, dependency metadata and imports. No package was added. Details and limitations are in `environment.md` and its linked inventory.
- Inspected Docker image/digest, architecture, mounts, resources and permissions. Started the existing container after explicit user confirmation resolved an automatic approval rejection. It was left running at that assessment; Mission 03 did not check its current state. Its image, configuration and installed software were not changed.
- Verified SU2 8.5.0 help, non-interactive activation, low-level wrapper import, two-rank MPI collectives and shared project read/write access. Diagnostic markers were removed. No solver driver or CFD case was run.
- Qualified Gmsh CLI and ParaView application executables. Both bundled Python tools imported `paraview.simple`; rendering and scientific I/O were not tested.
- Preserved existing editor settings and host venv through explicit ignore rules. Added local machine notes/tool paths outside publication, and numbered-stage READMEs defining responsibilities and inputs/outputs.
- Checked all 15 public candidate files for local links, final newlines, whitespace, unexpectedly large content and selected private-path/credential patterns; no issue was found. Verified ignore rules and absence of already-tracked environment/local files. These bounded checks are not a comprehensive security audit.
- Mission 03 source review covers direct imports/signatures, parameter parsing/propagation, sequential prompts, solver/case routing, fresh initialisation, latest mesh/solution propagation, final solve, protected-boundary compatibility, plots, CSV/PVD, snapshots, errors and interruption handling. Upstream SU2 8.5.0 template/output/driver source was inspected for execution/output conventions. Installed-build behavior remains pending; the [workflow guide](../03_adaptive_workflow/README.md) owns the detailed contracts and limitations.

## Open limitations and decisions

- AMD64 SU2 runs under emulation on ARM64. Docker has 4 CPUs and about 4.80 GiB RAM; performance/scaling is unmeasured. Resource changes need approval and evidence.
- Low-level `pysu2` imports, but high-level `SU2` import fails due to absent internal NumPy. Use direct executable orchestration initially; request a container change only if a real use requires the high-level tools.
- Historical environment diagnostics alone do not establish CFD numerical correctness or complete format compatibility. Subsequent local case records demonstrate solver/extraction execution paths, while complete workflow qualification, exact solver build provenance and numerical adequacy remain unresolved. Host Python 3.14 compatibility of future dependencies remains to be checked.
- Existing algorithm and historical theory are already in Git; their full provenance/redistribution and licensing review remains outstanding. Mission 03 publishes new orchestration/documentation and minimal compatibility edits, not new external scientific resources. License approval remains outstanding; no license was applied.
- NACA 0012 is selected; its original finite trailing-edge geometry is implemented. Experimental specimen compatibility, domain independence, flow conditions, CFD numerical settings and compute budget remain unresolved. Euler exterior-mesh reuse for RANS remains a strategy to verify.

## Next actions

1. Retain the Mission 01 CFD and mesh histories with their run manifests. Review scientific convergence and numerical adequacy separately.
2. Assess solution and adaptation convergence, generic sensor output groups and interruption cleanup in the corresponding qualification sessions.
3. Complete provenance/rights and license arbitration before applying a license. The high-level container Python package is not needed by the implemented executable runner; no repair is currently authorized.
4. Check baseline geometry against candidate transonic experiments before selecting operating conditions; plan solution verification and uncertainty assessment separately. Hybrid RANS construction/adaptation and experimental validation remain later scientific phases.
