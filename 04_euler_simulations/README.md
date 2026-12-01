# Euler simulations

This stage holds approved Euler inputs, independent verification studies and quantitative analyses of shock capture, accuracy and cost.

The shared [adaptive workflow](../03_adaptive_workflow/README.md) routes `SOLVER=EULER` here. An omitted solver defaults to Euler and is made explicit in local solve configurations. Each case normally contains:

```text
case_name/
├── baseline.su2
├── config.cfg
├── adaptation.cfg
├── workflow.cfg
└── results/
    ├── run_001/
    └── run_002/
```

Case names and inputs are user-owned; no example is generated in the implementation mission. External configurations create uniquely named cases only at future runtime. Existing cases are reused without replacing their inputs, and every run snapshots the actually selected files/dependencies.

Each run contains `baseline/`, `cycle_NN/subiter_NN/`, all three configuration snapshots, a provenance manifest and `adaptation_history.csv`. Each solve retains its mesh, local `config.cfg`, `su2.log`, ASCII restart, VTU and CFD history. Mesh PNGs and cycle/workflow PVD collections are optional. PVD indices denote adaptation steps. [Workflow configuration reference](../docs/workflow-configuration.md)

Per-case `results/` is ignored; input meshes and configurations remain eligible for deliberate rights/size review and versioning. Root `runs/baseline/` remains reserved for existing baseline generation artifacts, not adaptive Euler runs. Retain publishable study summaries/manifests with case documentation and decide long-term storage before significant computation.

Reference the authoritative geometry and four shared programs without duplication. Distinguish solver-reported iterative convergence, remeshing status, adaptation-cycle stabilization and spatial discretization convergence. No physical conditions or numerical-study criteria are selected by the orchestration example. Independent verification may use controlled cases, conventional refinement and non-adapted baselines; the unavailable instructor procedure remains excluded.
