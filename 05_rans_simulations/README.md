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

[generate_rans_mesh.m](RANS_Mesher/generate_rans_mesh.m) and [boundary_layer.cfg](RANS_Mesher/boundary_layer.cfg) run in base MATLAB independently of the adaptive workflow. The input is a single-zone triangular SU2 mesh with a closed `airfoil` marker. The program rebuilds the wall from its polygon, retaining every change in direction and redistributing nodes on the straight segments. All lengths are in input mesh units.

`CAVITY_SCALE_X` and `CAVITY_SCALE_Y` scale the wall polygon along and across its principal axis. They produce a perimeter whose wall clearance varies around the profile. The discrete interface lies inside this perimeter because triangles that touch or cross it are kept. Both limits must strictly enclose the outer boundary-layer front. The program checks the limits before allocating the layer cells and reports crossed limits and the largest measured vertex overruns. A failed check leaves any existing output intact.

### Fixed-cavity verification

MATLAB R2026a Update 3 reproduced the rejection on the local NACA0012 Euler mesh (102,860 triangles). With a first height of `1e-5`, 70 layers and growth of `1.1`, the total thickness is `0.078874696`. At cavity scales `1.5` and `3`, 186 of 2,169 outer-front vertices exceeded the requested polygon by up to `0.0150665`, and 328 exceeded the discrete interface by up to `0.0194794`. A pre-existing test output remained byte-identical.

Both alternatives below used the same first height, cavity scales and wall settings, with plotting disabled in local configuration copies.

| Layers | Growth ratio | Layer thickness | Quads | Retained Euler triangles |
| ---: | ---: | ---: | ---: | ---: |
| 70 | 1.073 | 0.018858818 | 151,810 | 52,364 |
| 55 | 1.1 | 0.018805914 | 119,275 | 52,364 |

Both exports passed the geometric and topological checks. An independent SU2 reread recovered the exact ordered exterior triangles and their coordinates, as well as the same farfield marker and polygonal wall in both variants. The first triangle strip achieved the requested height and its median triangle-to-quad area ratio was approximately 0.50. Both variants used two advancing fronts followed by constrained triangulation. Synthetic octagonal cases covered a valid annulus, failure at the discrete interface alone and failure at both limits. No viscous solve or physical validation was performed.

To reproduce either variant, copy the configuration, apply the chosen layer settings and set `CAVITY_SCALE_X = 1.5`, `CAVITY_SCALE_Y = 3` and `WALL_SIZE = 0.002`. Keep `BL_FIRST_HEIGHT = 1e-5` and `BL_THICKNESS = AUTO`. From the repository root in MATLAB:

```matlab
addpath(fullfile('05_rans_simulations', 'RANS_Mesher'));
generate_rans_mesh(fullfile('05_rans_simulations', 'RANS_Mesher', 'mesh.su2'), ...
    trialConfig, trialOutput);
```

Set `trialConfig` and `trialOutput` to the input configuration copy and fresh output path under the case's ignored `results/run_NNN/`. The NACA0012 source mesh used here is local and is excluded from publication.
