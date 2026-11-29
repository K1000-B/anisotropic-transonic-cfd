# Topological interior convergence

The boundary of each committed working mesh is identified from its marked one-sided edge connectivity. Both permanent and adaptive boundary vertices contribute. Additional user-protected interior vertices retain their operation protection but have no effect on these populations.

A boundary-adjacent triangle contains at least one marked boundary vertex. Every other triangle is pure interior. An edge is boundary-influenced if any of its incident triangles is boundary-adjacent. All remaining edges are pure interior. In particular, two free endpoints do not suffice to identify a pure interior edge. These partitions are disjoint and exhaustive and are rebuilt from active connectivity after each pass. No coordinate, marker name or distance enters the classification.

## Stopping conditions

The optional `REMESH_INTERIOR_CONVERGENCE = YES` adaptation parameter defaults to `YES`. It operates when both `BOUNDARY_ADAPTATION` and `REMESH_PRACTICAL_CONVERGENCE` are enabled. Setting it to `NO` recovers the Mission 02 termination policy. Setting either of the two existing controls to `NO` also disables the additional stopping condition. All thresholds use the existing practical convergence settings.

For each of five completed passes, pure interior edges must have conformity at least 0.98, logarithmic violation RMS at most 0.05, and maximum logarithmic violation at most 0.35. Pure interior triangles must have metric mean ratio at least 0.20. The original global topology activity and RMS metric displacement must remain at most 0.02 and 0.08. Both pure populations must be nonempty throughout the window. No unresolved marked edge violation may remain on any of these passes.

Global validity and polygon preservation are required for every returned mesh. The final fan check runs before export and return, including when a convergence condition has been met. The new condition reuses the existing cached metric values and geometry checks. The quality target of 0.20 applies to interior optimality. Boundary-adjacent triangles continue to receive all existing hard validity and local operation checks.

Successful stopping has priority in the order strict convergence, constrained convergence, interior convergence. The existing stagnation test follows those successful outcomes, and the pass cap remains the execution limit. Invalid meshes and numerical errors propagate through the existing error handling. The mathematical meanings of the earlier outcomes and the stagnation window are preserved.

`interior_convergence` reports successful adaptation of the evaluated interior population. Boundary-adjacent triangles and boundary-influenced non-marked edges can retain metric defects. This association does not prove those defects are geometrically unavoidable. The existing baseline-segment feasibility test continues to govern geometric exemptions, and the raw global indicators remain visible and recorded.

The elementary Python interfaces accept `interior_convergence=False` to recover the earlier practical policy. The elementary CLI exposes `--no-interior-convergence`. Interior stopping requires the original baseline reference and practical convergence settings. Existing calls without a baseline continue to use the fixed-boundary legacy policy.

## Recorded populations

The new field prefixes are `all_`, `pure_interior_` and `boundary_influenced_`. Edge summaries contain active population size and fraction, raw conformity, short and long counts, logarithmic violation RMS and maximum, unavoidable and blocked counts, other unresolved counts, and each population's share of the unresolved violations. Triangle summaries contain size and fraction, minimum, fifth percentile and median metric quality, below-target count and fraction, and share of all below-target triangles. The `boundary_influenced_quality_*` fields describe boundary-adjacent triangles.

`unresolved_marked_boundary_violations` reports the marked edges remaining outside the threshold interval after the existing proven geometric exemptions. The interior population contains no marked edge and receives no geometric exemptions. Undefined statistics for an empty population are blank, and its counts and fractions are zero. An undefined share also stays blank when the full population contains no defect. The worst-entity flags include ties, so both populations can contain a global worst value.

The earlier `interior_conformity` field still describes all non-marked edges. Its meaning differs from `pure_interior_conformity`, which uses incident-triangle classification. Earlier protected-vertex quality summaries are also retained. The additional fields appear in each pass CSV and each final workflow adaptation record. Historical files remain readable with their original fields.

Rejection summaries use the prefixes `pure_interior_<operation>_` and `boundary_influenced_<operation>_`. Each attempted split or swap is classified by its incident pre-operation triangles, a collapse by its full pre-operation endpoint cavity, and a relocation by its incident fan. A mixed cavity is boundary-influenced. These attempt populations are exhaustive and disjoint for each operation. The observer updates its marked vertex membership after successful boundary edits and after removal of reused slots. The reasons retain the existing single-category rejection rules. A rejected attempt is a record of the current algorithm's decision, and does not certify permanent impossibility. Counts describing discarded scheduler candidates remain in their earlier fields outside the attempted-operation denominator.

## Monitoring and reproduction

The live view retains two tabs and three plots. New histories show global and pure interior conformity, interior quality minimum/p5/median together with the global minimum, and global and pure interior logarithmic violation RMS. Indicators show the evaluated fraction, interior minimum quality and maximum violation, global minimum quality and unresolved marked edge count. The success message explicitly identifies the possible remaining boundary-adjacent metric defects. Historical histories use their original view.

From the repository root, verify the project interpreter as documented in [environment.md](environment.md), then run the tests and the existing workflow entry point:

```sh
.PROJECT_CFDvenv/bin/python -B -m unittest discover -s tests -v

case_dir=04_euler_simulations/NACA0012_Harris_M0791_AOAm014
.PROJECT_CFDvenv/bin/python -B 03_adaptive_workflow/adaptive_workflow.py --monitor \
  "$case_dir/baseline.su2" "$case_dir/config.cfg" "$case_dir/adaptation.cfg"
```

The [verification report](interior-verification.md) supplies the fixed-input benchmark commands, measured exclusions, stopping outcomes and performance.
