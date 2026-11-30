# Anisotropic Mesh Adaptation for Transonic Airfoil CFD

Scientific project investigating Hessian-based anisotropic triangular mesh adaptation for transonic airfoil shock capture, followed by an assessment of viscous effects and boundary-layer resolution.

**Status:** a native parametric NACA 0012 baseline mesh was generated and geometrically verified (7154 nodes, 13702 triangles). Three elementary Python programs, an automated orchestrator, seven analytical metric regressions and an [exploratory Euler case](04_euler_simulations/NACA0012_Harris_Ma0p76_AOA2p88deg_EULER/README.md) are present. Log-screening and metric-coverage fixes have targeted test evidence. Complete workflow verification, numerical uncertainty assessment and experimental validation remain pending. See [project status](docs/project-status.md) for the evidence boundaries.

## Scientific approach

The sequence is theoretical analysis and code verification, Euler solution/adaptation and spatial-sensitivity studies, transition to RANS with justified wall resolution, and quantitative comparison with experimental literature. The existing adaptation method supports 2D triangles only. Hybrid/quadrilateral boundary-layer mesh adaptation is a later phase; a RANS output route does not establish support for it. Reuse of an Euler-adapted exterior remains a strategy requiring verification. Comparison with the unavailable instructor SU2 procedure is excluded; verification is independent.

## Repository structure

| Directory | Responsibility and current contents |
| --- | --- |
| [00_resources](00_resources/README.md) | Reference metadata, original notes and publication-rights tracking |
| [01_baseline_mesh](01_baseline_mesh/README.md) | Reusable native Gmsh geometry, specialized verifier and reviewed baseline snapshot |
| [02_mesh_adaptation](02_mesh_adaptation/README.md) | Authoritative extraction, triangular adaptation and Docker CFD runner programs; method documentation |
| [03_adaptive_workflow](03_adaptive_workflow/README.md) | One procedural `adaptive_workflow.py` and its user guide |
| [04_euler_simulations](04_euler_simulations/README.md) | Euler case inputs and ignored per-case `results/run_NNN/` |
| [05_rans_simulations](05_rans_simulations/README.md) | RANS case inputs and the equivalent ignored results organization |
| [06_experimental_validation](06_experimental_validation/README.md) | Experimental comparison, provenance and uncertainty; no dataset/result yet |
| `docs/` | Durable scientific, environment, workflow and status documentation |
| `tests/` | Self-contained analytical regressions for metric integration and source-domain coverage |
| `local/` | Ignored machine settings and preserved historical local archives |
| `runs/`, `outputs/` | Ignored baseline/other generated artifacts and derived report outputs |

The four-program architecture is `adaptive_workflow.py` calling `run_simulation.py`, `extract_solution.py` and `mesh_adaptation.py` directly. Host Python performs orchestration, extraction, adaptation, plotting and CSV/PVD management. Only SU2 CFD resolution runs inside the existing Docker container. The elementary sources remain in stage 02; they are not duplicated between cases or moved to a new package.

Each case contains `baseline.su2`, `config.cfg`, `adaptation.cfg` and `workflow.cfg`. These configurations own the native SU2 settings, scientific adaptation controls, and execution options respectively. Each run snapshots those inputs, then writes its own mesh, restart, VTU, history and provenance files under the case's `results/run_NNN/`.

## Run the adaptive workflow

Use the existing `.PROJECT_CFDvenv` and verify interpreter identity according to [environment.md](docs/environment.md). From the checkout root:

```bash
case_dir=04_euler_simulations/NACA0012_Harris_Ma0p76_AOA2p88deg_EULER
.PROJECT_CFDvenv/bin/python -B 03_adaptive_workflow/adaptive_workflow.py \
  "$case_dir/baseline.su2" "$case_dir/config.cfg" \
  "$case_dir/adaptation.cfg" "$case_dir/workflow.cfg"
```

Set `MONITOR`, `MPI_RANKS`, `WARM_RESTART` and optional exports in the case's workflow file. Running with no arguments prompts for all four paths. [Parameter reference and legacy migration](docs/workflow-configuration.md) · [Workflow guide](03_adaptive_workflow/README.md)

The workflow uses native macOS project Python with NumPy and Matplotlib, and the existing `su2-docker` container with SU2 8.5.0. The four-rank Euler warm-start path was qualified in the container's AMD64 execution environment on ARM64. [Qualification and numerical limits](docs/mission-03-verification.md)

## Project documentation

| File | Responsibility |
| --- | --- |
| [AGENTS.md](AGENTS.md) | Collaboration, session entry, scope and publication rules |
| [Scientific framework](docs/scientific-framework.md) | Implemented method, scientific roadmap and unresolved choices |
| [Workflow](docs/workflow.md) | Execution architecture, Git, provenance and result retention |
| [Workflow configuration](docs/workflow-configuration.md) | Configuration inventory, options, defaults and migration |
| [Environment](docs/environment.md) | Historical observations, intended execution domains and limitations |
| [Project status](docs/project-status.md) | Current implementation and verification status, next actions |

## Reuse and publication

No license has been applied. A public repository alone does not establish permission to reuse its contents. The proposed license for original code remains subject to owner approval and rights checks. Third-party material requires separate provenance/redistribution review; protected scientific papers, teaching materials and datasets must not be uploaded without permission. Historical theory and local archives were preserved without restoring files removed by earlier commits.
