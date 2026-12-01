# RANS simulations

Own viscous/turbulent case definitions, model/wall-treatment choices, boundary-layer and hybrid-mesh specifications, wall-resolution assessment and quantitative scientific analysis. No RANS calculation, hybrid mesh or boundary-layer adaptation was validated or executed during Mission 03.

The shared [adaptive workflow](../03_adaptive_workflow/README.md) routes `SOLVER=RANS` here, using the same case/run convention as Euler:

```text
case_name/
├── baseline.su2
├── config.cfg
├── adaptation.cfg
└── results/
    ├── run_001/
    └── run_002/
```

At future execution, each new run preserves reference/adaptation configurations, dependencies and a manifest, then stores a baseline solve and `cycle_NN/subiter_NN/` results. Each solve retains its mesh, plot, local CFD configuration, solver log, ASCII restart, VTU and convergence history. The global `adaptation.pvd`, cycle-specific `cycle_NN.pvd` and `adaptation_history.csv` record completed steps. Numerical results are ignored under per-case `results/`; case inputs are not automatically excluded from publication review. No example case was created.

The current remesher supports **two-dimensional triangular meshes only**. A RANS destination does not establish compatibility with hybrid meshes containing quadrilateral boundary-layer elements. Such meshes are rejected, never silently triangulated. Hybrid RANS boundary-layer mesh adaptation is not implemented in this mission and belongs to a later project phase.

The longer-term strategy is a justified turbulence model/wall treatment and, initially, an Euler-adapted triangular exterior adjoining a quadrilateral boundary-layer region. Native Gmsh should construct that region where feasible. Verify geometric conformity, transition quality, displaced shocks, viscous gradients and exterior adequacy; reuse is provisional. A purely triangular RANS comparison remains optional and scientifically undecided.

Future evidence must include achieved wall resolution, iterative convergence, targeted mesh sensitivity, aerodynamic quantities and shock–boundary-layer analysis. Reuse authoritative geometry, orchestration and post-processing; separate model effects, numerical uncertainty and experimental validation. The presence of routing code makes no numerical or physical adequacy claim.

## Standalone Euler-to-RANS mesher

[generate_rans_mesh.m](RANS_Mesher/generate_rans_mesh.m) and [boundary_layer.cfg](RANS_Mesher/boundary_layer.cfg) run in base MATLAB independently of the adaptive workflow. The input is a single-zone triangular SU2 mesh with a closed `airfoil` marker. All lengths are in input mesh units.

The original Euler wall edges determine the local tangential spacing. Every original `airfoil` node remains at its exact coordinates, including collinear subdivisions. Geometric shock refinement can add nodes inside an original edge, with the local Euler edge length used as the buffer around each shock footprint. The normal layer heights still follow the boundary-layer settings. Older configurations containing `WALL_SIZE` produce a warning and use the mesh-derived spacing.

The triangular transition advances from the last quadrilateral layer toward the local Euler size. `TRANSITION_GROWTH_RATIO` bounds the proposed change in normal step between advancing fronts and limits how quickly that step varies along each front. When tangential redistribution fails, a valid strip with matching tangential nodes can continue the normal progression. In the remaining gap, the target scale grows as `h_N + (r - 1) max(0, d - delta_BL)`, where `h_N` is the last quadrilateral height and `d` is the distance to the wall. Up to five conforming passes split internal edges whose wall-normal projection exceeds 1.8 times that target. The two stitch boundaries and the triangles touching the Euler-side boundary are locked for these passes. The growth ratio is a target for the generated fronts. Connectivity and the fixed interface can still produce larger cell-to-cell ratios.

MATLAB R2026a Update 3 verified exact wall anchor preservation for a synthetic unevenly subdivided octagon. With shock refinement disabled, the 24 source wall edges were reproduced exactly. Adding an obsolete `WALL_SIZE` setting yielded a byte-identical mesh. Two runs with geometric shock refinement on the local NACA0012 Euler mesh retained all 1,536 wall nodes and subdivided the following source edges:

| Layers | First height | Cavity scales | Split wall edges | Added wall nodes | Retained Euler triangles |
| ---: | ---: | --- | ---: | ---: | ---: |
| 38 | 8.48e-6 | 1.5, 2 | 103 | 729 | 56,985 |
| 70 | 1e-5 | 1.5, 3 | 104 | 1,254 | 51,609 |

Both runs used a growth ratio of `1.1`. Independent SU2 rereads verified that the new wall edges partition the original segments and that the exterior triangles keep their ordered connectivity and coordinates. The median wall-edge length ratio relative to its source segment was 1 in both runs. The minima within refined segments were 0.00431 and 0.00293, respectively.

`CAVITY_SCALE_X` and `CAVITY_SCALE_Y` multiply the half-spans of the wall's bounding box in its principal-axis frame to set the semi-axes of a centered ellipse. Its perimeter is sampled with 512 segments. This keeps the prescribed longitudinal and transverse extents and gives a rounded margin around the sharp ends of the profile. The discrete interface lies inside this perimeter because triangles that touch or cross it are kept. Both limits must strictly enclose the outer boundary-layer front. The program checks the limits before allocating the layer cells and reports crossed limits and the largest measured vertex overruns. A failed check leaves any existing output intact.

### Fixed-cavity verification

MATLAB R2026a Update 3 exported a hybrid mesh from the local NACA0012 Euler mesh (102,860 triangles) with 70 layers, `BL_FIRST_HEIGHT = 1e-5`, `BL_GROWTH_RATIO = 1.1` and a nominal thickness of `0.078874696`. With scales `1.5` and `3`, the ellipse has semi-axes of approximately `0.75` and `0.18002`. The original elliptical-cavity run (`16b55c3`, with prescribed wall spacing) produced 151,810 quadrangles and retained 51,609 original triangles. An independent reread matched the geometry and ordered connectivity of all triangles intersecting or outside the prescribed perimeter, and recovered the original wall polygon and farfield marker. The first triangle strip achieved the target height, with a median triangle-to-quad area ratio of 0.50. Constrained triangulation filled the remaining gap.

The former scaled-profile cavity (`050cfeb`) rejected that 70-layer schedule. The last front overran the requested polygon by up to `0.0150665` and the discrete interface by up to `0.0194794`. The elliptical perimeter removes 1,906 triangles from the former exterior and restores 1,151 others to it, for a net decrease of 755 retained triangles. The thinner schedules below fit the former perimeter:

| Layers | Growth ratio | Layer thickness | Quads | Retained Euler triangles |
| ---: | ---: | ---: | ---: | ---: |
| 70 | 1.073 | 0.018858818 | 151,810 | 52,364 |
| 55 | 1.1 | 0.018805914 | 119,275 | 52,364 |

Synthetic octagonal tests on the elliptical cavity covered a valid annulus, failure at the discrete interface alone and failure at both limits. No viscous solve or physical validation was performed.

To run the 70-layer schedule with mesh-derived wall spacing, copy the configuration and set `BL_N_LAYERS = 70`, `CAVITY_SCALE_X = 1.5`, `CAVITY_SCALE_Y = 3` and `PLOT_MESH = NO`. Keep `BL_FIRST_HEIGHT = 1e-5`, `BL_GROWTH_RATIO = 1.1` and `BL_THICKNESS = AUTO`. From the repository root in MATLAB:

```matlab
addpath(fullfile('05_rans_simulations', 'RANS_Mesher'));
generate_rans_mesh(fullfile('05_rans_simulations', 'RANS_Mesher', 'mesh.su2'), ...
    trialConfig, trialOutput);
```

Set `trialConfig` and `trialOutput` to the input configuration copy and fresh output path under the case's ignored `results/run_NNN/`. The NACA0012 source mesh used here is local and is excluded from publication.

### Normal transition verification

The local 38-layer case used `TRANSITION_GROWTH_RATIO = 1.1` and cavity scales 1.5 and 2. MATLAB advanced 31 triangular fronts, compared with two in the previous version. The final stitch was replayed on these saved fronts with the Euler-side triangle protection enabled. An independent SU2 reread confirmed identical geometry and connectivity for 87,570 quadrangles and 56,985 exterior triangles, together with identical markers and 2,305 unchanged first-triangle heights.

The audit projects each triangle onto the local wall normal at its centroid and compares the larger to the smaller span across shared edges within 30 degrees of the local tangent. The internal 90th-percentile height ratio fell from 4.11 to 1.68, and the share above 2 fell from 23.1% to 7.2%. At the fixed Euler interface, the 90th percentile stayed at 2.29. The generated mesh grew from 186,561 to 286,291 elements. The full 70-layer path also passed the MATLAB geometry and topology checks. It retained one advancing front in its tighter residual gap and used the local stitch refinement.
