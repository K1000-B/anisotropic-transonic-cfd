# Three-file workflow qualification

The qualified Mission 03 reference is `b2d2eac` on `refactor/mesh-adaptation-v2`. Before editing, the existing suite passed all 69 tests. The case's tracked `baseline.su2`, `config.cfg` and `adaptation.cfg` match that reference byte for byte. The migrated case adds a separate workflow configuration. [Parameter inventory, defaults and migration](workflow-configuration.md)

## Host regression

The complete final suite passed 78 tests. The configuration tests cover typed options, comments, tuples, missing and invalid parameters, duplicate assignments, feature dependencies, legacy conflicts and validation before Docker preflight. They verify rank propagation to baseline and adapted solves, cold and warm solve settings, monitor activation, refresh and phase following, optional plot and diagnostic controls, configuration snapshots, and manifest settings.

The legacy/new numerical test uses two complete orchestration calls with a simulated solver and a deterministic square. It runs the actual remeshing, then checks identical source metric tensor bytes, ordered operation decisions, termination labels, mesh bytes and parsed native solve-local configurations. One side disables only histogram snapshots to check that pass and marker histories and numerical results are independent of that option.

A second comparison used the real retained `run_007` second-cycle Mach input, its baseline mesh and the archived scientific controls. The benchmark ran three passes with practical, interior and boundary relocation features active. It compared the qualified source from `b2d2eac` to the current remesher. The input, source metric, ordered operation trace, termination label (`iteration_limit`), exported SU2 mesh, and all pre-existing non-timing history fields matched. Both versions accepted 256 boundary relocations. The source tensor SHA-256 was `e3d13c6a30caab3eadb824ca40424e703e62abaf8060e46dac2b163c6d90a47b` and the mesh SHA-256 was `8950cb07f86be78a6f77c75f24d792eef37b8b2ff3fb86801bfbbda17929ae5e`.

## Bounded native Euler run

The four-path standard command completed `run_011` in the migrated Euler case. This run used the unchanged physical case at Mach 0.76, incidence 2.88 degrees and CFL 10. The separate qualification schedule limited the run to one adaptation, two remeshing passes and 100 iterations per solve. Both native solver logs report four MPI ranks and a 100-iteration limit. The manifest records observed SU2 8.5.0 and the effective workflow settings. The run retained byte-identical copies of the three input configurations.

| Stage | Nodes | Initialization | CFD iterations and result |
| --- | ---: | --- | --- |
| Baseline | 7,129 | Freestream | 100, iteration limit |
| Adapted | 12,946 | ASCII warm restart from baseline | 100, iteration limit |

SU2 reported `Read flow solution from: solution_flow.` during the adapted solve. The transfer covered every adapted vertex and the restart output passed validation. The remesher reached its two-pass limit. An independent audit recovered all 606 baseline vertices, the original marker names, both boundary components and zero measured relative area change.

The run used `MONITOR=NO` with PNG-only workflow summary export. The recorded settings include 1.25 s refresh and phase following disabled. The workflow emitted three PNGs and `cycle_summary.csv` and retained the native CFD output, logs and pass histories. It omitted the GUI, detailed report, mesh PNGs, PVD indexes and histogram snapshot as configured. The host tests separately verified the enabled monitor's launch and passed refresh and phase-following settings. The bounded run used a headless backend. It establishes workflow operation and warm restart, while the short CFD histories remain iteration-limited.

The runtime artifacts are in the case's ignored `results/run_011/` and `runs/final-config-qualification/`. Existing results and tracked scientific inputs were retained.

## Reproduction

Use the verified project environment from the repository root. These commands retain the standard case's native config and reproduce the bounded settings from the audited run. Use a fresh working directory for repetitions. The workflow allocates the next unused run identifier automatically.

```bash
py=.PROJECT_CFDvenv/bin/python
"$py" -B -c 'from pathlib import Path; import sys; p=Path(".PROJECT_CFDvenv").absolute(); assert Path(sys.prefix)==p and Path(sys.executable).parent==p/"bin"; print(sys.executable)' &&
MPLBACKEND=Agg "$py" -B -m unittest discover -s tests -v

case_dir=04_euler_simulations/NACA0012_Harris_M0791_AOAm014
retained="$case_dir/results/run_011"
work=runs/final-config-repeat
mkdir -p "$work/matplotlib"
cp "$retained/adaptation.cfg" "$retained/workflow.cfg" "$work/"
cmp "$case_dir/config.cfg" "$retained/reference_config.cfg" &&
MPLBACKEND=Agg MPLCONFIGDIR="$PWD/$work/matplotlib" \
  "$py" -B 03_adaptive_workflow/adaptive_workflow.py \
  "$case_dir/baseline.su2" "$case_dir/config.cfg" \
  "$work/adaptation.cfg" "$work/workflow.cfg"
```

For the fixed-input reference comparison:

```bash
kept="$case_dir/results/run_007"
mkdir -p "$work/reference"
for module in mesh_adaptation remeshing_convergence boundary_reference remeshing_history remeshing_populations; do
  git show "b2d2eac:02_mesh_adaptation/$module.py" > "$work/reference/$module.py"
done

for variant in reference current; do
  module=02_mesh_adaptation/mesh_adaptation.py
  if [ "$variant" = reference ]; then
    module="$work/reference/mesh_adaptation.py"
  fi
  "$py" -B tests/benchmark_interior_convergence.py "$module" "$work/trace-$variant" \
    --input "$kept/cycle_02/subiter_01/adaptation_input.npz" --baseline "$case_dir/baseline.su2" \
    --config "$kept/adaptation.cfg" --cycle 2 --passes 3 --policy interior --boundary-relocation --trace
done
"$py" -B tests/report_interior_convergence.py "$work/trace-current" --reference "$work/trace-reference"
```
