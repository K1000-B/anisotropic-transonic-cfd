# Exploratory NACA 0012 Euler case

This directory versions the user's existing inputs without retuning their physical or numerical parameters. It is a debugging and exploration setup; benchmark comparability, iterative convergence, mesh convergence and physical validation are not established by its publication.

| File | Purpose and provenance |
| --- | --- |
| `baseline.su2` | Current native SU2 baseline with 7,129 vertices and 13,652 triangles |
| `config.cfg` | Current steady Euler setup with Mach 0.76, incidence 2.88 degrees, CFL 10 and `farfield` assigned to `MARKER_FAR` |
| `adaptation.cfg` | Mach-sensor schedule with budgets of 20,000, 35,000 and 50,000 vertices, 2, 2 and 3 adaptations per cycle, and 20 remeshing passes per adaptation |
| `workflow.cfg` | Four MPI ranks, Euler warm restart, boundary features and headless execution with optional figures disabled |
| `results/` | Ignored generated computations and diagnostics; excluded from publication |

The current baseline SHA-256 is `5230af3ca43f77bfbe85401a61372863adc32a259c7ce1b5806524a983ac4765`. It matches the tracked stage-01 SU2 mesh byte for byte. The original 7,154-node reviewed snapshot is recorded in the [baseline qualification](../../01_baseline_mesh/README.md). The previous case layout is available in Git history under the Mach 0.791 and incidence −0.14 degree label.

The configuration comments attribute the test point to C. D. Harris, NASA TM-81927 (1981), Fig. 40(l), p. 135; the [NASA catalogue record](https://ntrs.nasa.gov/citations/19810014503) is supplied as a reference link. This user-provided figure/condition attribution was not independently revalidated during the Git publication task. No experimental dataset, paper or third-party coordinate file is redistributed here.

Freestream pressure 25200 Pa and temperature 281.3 K are explicitly estimated reference scales, not measured values for that point. The experimental Reynolds number and physical chord mentioned in comments do not impose viscous similarity on this unit-chord Euler model. Turbulence, transition and tunnel-wall effects are not modelled.

The workflow uses cycle caps of 1,500, 2,000 and 3,000 CFD iterations from `FLOW_ITER`. These settings remain as supplied. The [standard invocation and configuration reference](../../docs/workflow-configuration.md) describe execution. [Project status](../../docs/project-status.md) records the verified outcomes and limitations.
