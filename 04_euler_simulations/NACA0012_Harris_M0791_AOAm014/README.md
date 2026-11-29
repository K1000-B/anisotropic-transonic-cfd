# Exploratory NACA 0012 Euler case

This directory versions the user's existing inputs without retuning their physical or numerical parameters. It is a debugging and exploration setup; benchmark comparability, iterative convergence, mesh convergence and physical validation are not established by its publication.

| File | Purpose and provenance |
| --- | --- |
| `baseline.su2` | Original native Gmsh SU2 export moved unchanged from `01_baseline_mesh/reference/`; 7154 vertices and 13702 triangles |
| `config.cfg` | User-supplied steady Euler setup: Mach 0.791, incidence -0.14 degrees, unit computational chord, both outer markers assigned to `MARKER_FAR` |
| `adaptation.cfg` | User-supplied Mach-sensor schedule; indicative budgets 10000, 50000, 70000 and 90000 vertices, three adaptations per cycle |
| `results/` | Ignored generated computations and diagnostics; excluded from publication |

The baseline SHA-256 is `0f165ea5c452c48fa1200d8fcc347de79f579eb17d7a714934baa4e5c3d1f58e`, identical to the reviewed snapshot in [baseline qualification](../../01_baseline_mesh/README.md). Geometry uses the original finite-thickness trailing edge; compatibility with an experimental specimen remains to be checked.

The configuration comments attribute the test point to C. D. Harris, NASA TM-81927 (1981), Fig. 40(l), p. 135; the [NASA catalogue record](https://ntrs.nasa.gov/citations/19810014503) is supplied as a reference link. This user-provided figure/condition attribution was not independently revalidated during the Git publication task. No experimental dataset, paper or third-party coordinate file is redistributed here.

Freestream pressure 25200 Pa and temperature 281.3 K are explicitly estimated reference scales, not measured values for that point. The experimental Reynolds number and physical chord mentioned in comments do not impose viscous similarity on this unit-chord Euler model. Turbulence, transition and tunnel-wall effects are not modelled.

The current adaptation file specifies `REMESH_MAX_ITER=2`; the earlier interrupted debugging trials used a retained setting of 10. This is an existing user edit, not a newly calibrated recommendation. CFD uses the existing CFL 100 and maximum 3000 iterations; output/configuration preparation follows the [shared workflow guide](../../03_adaptive_workflow/README.md). An iteration limit is not a convergence certificate. Authoritative execution evidence and limitations belong to [project status](../../docs/project-status.md).
