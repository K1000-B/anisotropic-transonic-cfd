# Polygonal boundary adaptation and convergence

## Geometry and local operations

The baseline SU2 mesh defines the boundary reference for the entire run. The workflow retains its original bytes in `baseline/mesh.su2` and constructs one reference from its directed marked segments. Each adaptation builds a new immutable P1 metric from its current source mesh and field. A remeshing call changes its working mesh while using that source metric for edge integration, metric midpoints and quality.

Baseline endpoints are matched by their exact coordinate pairs after SU2 renumbering. The writer uses 17 significant digits, which round-trip the stored double-precision coordinates. A linear-time traversal from the two permanent endpoints of each segment reconstructs its strictly ordered, single-marker subdivision. All current edges must be consumed exactly once. Every permanent endpoint must remain present; boundary vertices must have degree two. Along each segment, the dominant-coordinate parameter must increase strictly. The transverse coordinate is checked to floating-point roundoff using the original endpoints. These checks verify coverage, ordering, marker junctions and the absence of new gaps or overlapping subsegments. The initial polygon is assumed to be a valid embedded domain. Existing signed triangle and vertex-fan checks validate the working mesh, and the workflow repeats the reference check on the exported SU2 mesh before each CFD solve.

A boundary split uses the existing exact metric midpoint and child integration support. Both children inherit the original segment and marker. A boundary collapse removes an adaptive vertex and keeps one existing endpoint. Its directed cavity change must replace a contiguous subchain of one original segment with the same geometric span and orientation. An edge that would immediately qualify for splitting rejects the merge. The original fresh-vertex safeguard prevents a split from being undone in the same pass. An interior-to-boundary collapse can remove an interior vertex towards an existing boundary vertex; it keeps the survivor coordinates and the entire marked boundary. The existing topological link check, local quality and geometry guards and source metric support checks still apply. Boundary relocation and swaps of marked edges remain disabled.

The reference check uses connectivity and coordinates. No baseline bit mask is embedded in transient vertex IDs. A later SU2 import reconstructs which vertices are permanent, so a vertex inserted on the boundary remains removable in later calls. An original collinear junction vertex remains permanent even when its adjacent segments share a marker.

## Convergence and reported categories

Strict convergence retains the original all-edge length interval and minimum metric mean-ratio threshold of 0.20. The boundary length of an original segment is summed with compensated summation from the exact cached source integrations of its subdivisions at pass zero. For total length `L`, the isolated segment admits equal metric-length subdivisions if an integer `n >= 1` satisfies `L / l_max <= n <= L / l_min`. A narrow numerical bracket around the computed length makes near-threshold cases indeterminate rather than certifying geometric infeasibility. This test addresses subdivision feasibility alone.

The pass report distinguishes these disjoint categories:

- **Conforming.** All edges in the inclusive interval.
- **Geometrically unavoidable.** A currently violating edge that alone represents a baseline segment with proven subdivision infeasibility. A subdivided infeasible segment is counted as infeasible at segment level; its violating children remain unresolved. At least one defect must remain on that segment, but the proof does not identify every child as necessary.
- **Algorithmically blocked.** An unresolved violation with a rejected split or collapse on the same surviving edge generation and unchanged length during the current pass, or a short edge excluded by direct collapse protection. This describes the current strategy and observed pass.
- **Correctable boundary subdivision.** An unresolved, unblocked boundary violation on a segment certified feasible in isolation. Surrounding triangular mesh feasibility and a sequence of acceptable local operations remain unproved.
- **Unclassified.** Other unresolved violations, including interior violations with no established correction and boundary cases with indeterminate subdivision feasibility.

The constrained violation RMS applies the original logarithmic violation function to all edges except those in the proven unavoidable edge category. Its denominator includes conforming edges in that population. Empty populations report undefined conformity, RMS and maximum. Global RMS, the excluded count and the excluded RMS and maximum remain available. A necessary boundary violation and a failure to correct the surrounding mesh can occur in the same pass.

Practical convergence requires all configured conformity, residual, maximum violation, topology activity and movement limits and the original quality minimum throughout the observation window. Metric movement is the RMS of accepted relocations of surviving prepass vertices, using the pre-relocation metric. The activity denominator is the post-pass node count. Neither status uses the target-node discrepancy as evidence of convergence. The stagnation check requires the same motion and activity limits and tracks the best fractional improvement from the first pass of the window in the unresolved edge fraction, RMS, maximum and quality deficit. Any sufficiently improving indicator postpones stagnation. The maximum pass count remains the execution limit.

In the new workflow, outcomes are `strict_convergence`, `constrained_convergence`, `stagnation` and `iteration_limit`. Invalid geometry and numerical failure propagate as errors, with separate workflow status. Legacy observation-only or fixed-boundary calls can still emit `converged` and `stationary`. A valid stagnated or iteration-limited mesh can proceed to a cold-start CFD solve. Its termination status remains in the run history.

Mission 02 bis adds optional `interior_convergence` after strict and constrained success and before stagnation. It applies the same practical thresholds to a connectivity-defined pure interior population and requires zero unresolved marked boundary violations. [Interior populations and configuration](interior-convergence.md).

## Configuration

The original case controls remain valid. Optional fields in the adaptation configuration use these defaults.

| Parameter | Default | Meaning |
| --- | ---: | --- |
| `BOUNDARY_ADAPTATION` | `YES` | Enable baseline-constrained boundary splitting, collapsing and interior-to-boundary collapses |
| `REMESH_PRACTICAL_CONVERGENCE` | `YES` | Enable practical convergence and stagnation when boundary adaptation is enabled |
| `REMESH_CONVERGENCE_WINDOW` | 5 | Number of completed passes used for stability |
| `REMESH_MIN_CONFORMITY` | 0.98 | Minimum fraction of conforming edges in the non-exempt population |
| `REMESH_MAX_VIOLATION_RMS` | 0.05 | Maximum RMS log violation in the non-exempt population |
| `REMESH_MAX_VIOLATION` | 0.35 | Maximum individual log violation in the non-exempt population |
| `REMESH_MAX_TOPOLOGY_ACTIVITY` | 0.02 | Maximum accepted topology operations per post-pass vertex |
| `REMESH_MAX_DISPLACEMENT_RMS` | 0.08 | Maximum RMS metric displacement per pass |
| `REMESH_MIN_RELATIVE_IMPROVEMENT` | 0.01 | Minimum fractional improvement considered significant for stagnation |

The limits are provisional controls for this remesher. The Mission 01 histories motivate their scale; the verification report gives observational support and limitations. `BOUNDARY_ADAPTATION=NO` restores the fixed-boundary workflow and its legacy stopping policy. For an elementary CLI call, use `--baseline-mesh <original.su2>` to enable adaptive boundaries and practical convergence. Pass the same original mesh in every subsequent call. Existing elementary calls without this option retain their legacy behavior.

The two live tabs and their three plots remain. The remeshing residual panel distinguishes global and constrained RMS. The pass CSV retains per-marker results, geometry checks, counts and rejections for each boundary operation, and the termination reason. The saved statistics document numerical adaptation. CFD iterative convergence and physical validation require separate assessment.

## Adaptive boundary vertex relocation

The adaptive workflow defaults to `BOUNDARY_RELOCATION=YES` when boundary adaptation is active. A retained adaptive vertex can move only along the original marked baseline segment between its two current marked neighbours. Permanent baseline vertices and marker junctions remain fixed. Elementary calls preserve their previous behaviour unless explicitly passed `boundary_relocation=True` with a baseline reference.

After the interior relocation phase, adaptive marked vertices are visited in working ID order. The exact metric midpoint between the neighbours supplies the candidate. A six-step halving search in the baseline segment parameter tries the full motion and its reductions. Each candidate preserves strict segment ordering with the existing floating-point separation tolerance, uses the existing source support and cavity orientation/area checks, and must improve the cavity minimum metric quality by the existing relocation gain. The existing incident-edge upper guard applies. Both the maximum adjacent marked-edge log violation and the number of violating adjacent marked edges must be nonincreasing. The absolute log-length difference of the two marked edges must strictly decrease.

Per-pass counts and rejection reasons are recorded under `boundary_relocation_*`. The displacement RMS includes all accepted boundary moves, including vertices inserted during the current pass. The existing global RMS continues to include only survivors present before the pass. The signed conformity gain counts newly conforming marked edges across accepted cavities. The mean cavity-quality gain averages each accepted operation's minimum-quality improvement. These immediate local effects can differ from the final mesh change after later operations. Relocations contribute to the total relocation count and leave the topological-activity definition unchanged.
