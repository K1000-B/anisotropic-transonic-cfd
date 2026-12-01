# Scientific framework

## Objective and scope

Evaluate an existing anisotropic triangular mesh adaptation algorithm for transonic airfoil CFD, especially efficient capture of strong gradients and shocks. Investigate how viscous effects and boundary-layer discretization affect shock predictions, accuracy and computational cost.

The existing implementation is present in `02_mesh_adaptation/`. LaTeX theory was added in commit `e30df92` and removed from the working tree by `1fa3b8b`; it remains in Git history and is not restored or changed here. Numerical correctness remains to be verified; source inspection establishes the operations described below, not successful runtime behavior. Mission 03 adds orchestration without modifying the theoretical optimization problem.

Quadrilateral or hybrid support in the adaptation algorithm is outside the main scope. The unavailable instructor-provided SU2 adaptation procedure will not be used as a comparator.

## Existing implementation and orchestration

The scalar sensor is generic. Mach is the current configuration example. Extraction aligns nodal values using restart point IDs and requires coordinate agreement with the current mesh. The optional steady Euler warm start transfers the four conservative components on the actual source triangulation, with a separate audit of physical admissibility and domain integrals. [Euler warm restart](euler-warm-restart.md)

The existing differential reconstruction applies a P1 element-gradient solve and area-weighted nodal recovery, then differentiates and recovers the two gradient components again. It symmetrises the recovered Hessian. Its curvature tensor replaces Hessian eigenvalues by their absolute values bounded below by positive epsilon. Epsilon has scalar-Hessian units and is not a chord-relative length.

The analytical Lp formulation constructs the optimal metric using lumped nodal areas and the prescribed target complexity. Spectral bounds impose minimum/maximum metric sizes and maximum principal size ratio; a scalar scaling with bounding restores complexity. The source implementation owns these formulas. The workflow supplies `HMINS[c] * CHORD` and `HMAX * CHORD`, integer-valued positive p, unchanged epsilon and dimensionless edge thresholds. It reuses the existing complexity-feasibility logic before CFD.

`BUDGET[c]` is an indicative vertex budget converted to `C_star = sqrt(3)/2 * BUDGET[c]`. The final vertex count is not imposed exactly, and the target is not adjusted from its discrepancy. The prescribed metric's restored complexity does not establish the remesher's geometric conformity or convergence.

During one remeshing operation, the continuous P1 metric on the source mesh remains fixed. The existing splits, collapses, swaps and relocations use that field; `REMESH_MAX_ITER` limits their internal passes. Every workflow subiteration extracts the latest solved scalar and recomputes the metric, followed by a new CFD solve on the adapted mesh. `SUBITER` counts these complete steps within a cycle; cycle parameters remain fixed while mesh and solution evolve.

Source-domain robustness safeguards use triangle convexity to integrate an edge contained in one source triangle directly, with the same barycentric tolerance/roundoff cleanup as metric point evaluation. Other edges retain triangle-interval integration; both point and interval containment consistently use `w >= -BARY_TOL`, with nonnegative normalized endpoint weights. Length and midpoint evaluations share a canonical segment ordering, and every changed candidate edge is checked for source-metric coverage before a local edit is committed. These are implementation safeguards, not a changed Hessian/metric optimization or permission to extrapolate across a genuine domain gap. Analytical regressions verify integration and coverage behavior; complete adaptation and physical adequacy require separate evidence.

The second refactoring preserves every original baseline segment, endpoint and marker while allowing refinement and coarsening of the intervening subdivision. Fixed boundary behavior remains available for historical comparison. Strict convergence still requires all edges to satisfy their thresholds and the minimum metric triangle quality. Practical convergence uses a separately identified population, after excluding defects proven unavoidable for the baseline subdivision. Stagnation and pass-limit outcomes remain distinct, and a valid mesh can proceed with those statuses recorded. [Boundary invariants and convergence definitions](boundary-adaptation.md).

The optional interior outcome applies the practical thresholds to triangles without a marked boundary vertex and to edges incident exclusively to those triangles. It additionally requires zero unresolved marked boundary violations and the existing global movement, topology activity and validity checks. Boundary-influenced defects remain in the global diagnostics and retain their earlier feasibility classifications. [Definition and verification](interior-convergence.md).

The baseline solve uses fresh reference-flow initialization. Adapted Euler solves support the previous state transferred to the new mesh. Physical and numerical CFD choices come from the user reference configuration. Solver-reported iterative convergence, remeshing convergence, cycle stabilization, spatial convergence and model validation require distinct evidence.

## Roadmap

1. **Theoretical framework.** Explain the mathematical and numerical foundations actually used by the existing algorithm, including assumptions and limitations.
2. **Numerical implementation.** The elementary implementation and orchestration are present; inspect/document them and verify in a separate authorized testing phase. Develop meaningful tests and make improvements only when justified; preserve original work and provenance.
3. **Euler verification study.** Select an airfoil and primarily one Mach number consistent with available experimental evidence. Justify physical conditions, geometry, initial mesh and numerical settings. Assess iterative convergence, successive solve/adapt cycles and mesh convergence. Quantify shock capture, accuracy and cost against appropriate non-adapted or conventionally refined meshes and controlled tests.
4. **Euler-to-RANS transition.** Initially construct a quadrilateral boundary-layer region and use the Euler-adapted triangular mesh as a starting point for the exterior. Verify geometric conformity, element quality and the transition. Justify the turbulence model, wall treatment, target and achieved wall resolution, numerical settings and iterative convergence. Establish adequacy for viscous effects and shock–boundary-layer interaction. Propose targeted mesh-sensitivity checks when needed rather than automatically repeating the entire Euler study.
5. **Experimental comparison.** Identify primary references and accessible datasets. Check comparability of physical conditions and definitions; compare RANS predictions quantitatively and discuss experimental, numerical and modelling uncertainties. Record data and redistribution provenance.
6. **Optional investigation.** Compare Euler on adapted triangles, RANS on a hybrid mesh, and potentially RANS on adapted triangles. A less restrictive near-wall resolution is admissible only if compatible with the actual model and wall treatment, with limitations documented. Separate physical-model effects from discretization effects as far as possible.
7. **Conclusions.** Assess adaptation efficiency and criteria, shock accuracy, viscous and boundary-layer effects, accuracy/cost tradeoffs, limitations and justified improvements.

## Evidence and verification principles

- **Code verification:** test mathematical operations and implementation against exact or controlled cases where available. Establish tests from the actual algorithm after import.
- **Solution verification:** estimate discretization and iterative errors for the computed quantities of interest. Separate iterative convergence from mesh convergence.
- **Adaptation convergence:** stabilization of mesh/cycle indicators is a separate stopping concept. It establishes neither sufficient convergence of each CFD solve nor spatial discretization convergence. Define and assess all three independently.
- **Model validation:** compare physical predictions with suitable experimental evidence, accounting for differences and uncertainty. Euler results are not a viscous experimental validation by default.
- Quantify shock location, strength and numerical thickness with explicit extraction definitions; pressure distributions, lift, drag, boundary-layer characteristics, shock–boundary-layer interaction, mesh complexity and computational cost may also be relevant.
- Specify dimensional or nondimensional conventions and normalization before comparisons. Distinguish pressure and viscous drag contributions where relevant.
- Compare adaptation strategies at meaningful accuracy/cost levels; include adaptation overhead in cost accounting. A finer-looking mesh or sharper-looking plot does not establish improved accuracy.
- Do not assume smooth-solution error orders or uncritically apply extrapolation-based uncertainty estimates to shock-dominated, anisotropically adapted mesh sequences. Assess whether the chosen convergence method is applicable.
- An Euler-adapted mesh may miss shifted shocks, wall gradients or other viscous features. Hybrid conformity and exterior adequacy must both be demonstrated.
- Track residuals together with quantities of interest; stopping criteria and acceptable sensitivities remain to be defined and justified.

## Unresolved scientific inputs

The user selected NACA 0012 on 2026-11-27. The baseline uses its original finite-thickness trailing edge; the meshing stage documents the exact definition and initial domain/sizing choices. These do not establish domain independence or agreement with an experimental specimen. A user-supplied exploratory Euler case now specifies Mach 0.791, incidence -0.14 degrees, estimated pressure/temperature reference scales, Roe/Venkatakrishnan discretization and a Mach-based adaptation schedule. Versioning these inputs preserves the user's setup without establishing their adequacy, calibration or experimental comparability. Turbulence model, wall treatment, wall-resolution target, study-level convergence criteria, uncertainty methodology and production compute budget remain unresolved. No experimental dataset has been imported or approved for redistribution. Substantial scientific decisions still require evidence and user arbitration.
