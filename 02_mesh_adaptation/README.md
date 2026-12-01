# Elementary extraction, adaptation and CFD programs

These three authoritative programs are called directly by [adaptive_workflow.py](../03_adaptive_workflow/adaptive_workflow.py). They remain in this directory; no package relocation or duplicate implementation is required. The original Mission 03 review was static. The remeshing rewrite has separate runtime verification and benchmark evidence below.

## Solution extraction

```python
extract_solution(mesh_path, restart_path, field_name, output_path)
read_su2_mesh(mesh_path)
read_restart_field(restart_path, field_name)
match_scalar_field(points, point_ids, coordinates, values)
```

[extract_solution.py](extract_solution.py) requires a 2D ASCII SU2 mesh, an ASCII CSV restart, the exact scalar column name and an `.npz` destination. It writes the seven arrays below and returns `None`. Its reader returns `(points, triangles, boundary_edges, boundary_tags)`; only volume type 5 triangles and boundary type 3 edges are supported. Connectivity indexes the coordinate array directly with contiguous zero-based IDs. Original numbering/order and coordinates are preserved. Quadrilaterals, partitioned meshes and 3D meshes are unsupported.

The restart must contain `PointID` and the selected scalar. `x` and `y` must both be present or both absent. The elementary matcher checks complete unique IDs, finite values and coordinate agreement when available; the workflow additionally requires coordinates to substantiate mesh association. It resolves sensor spelling case-insensitively before passing the exact header name. Missing quantities are never reconstructed. Only NumPy and the standard library are required. The extraction source was not changed in Mission 03.

| NPZ array | Shape | Meaning |
| --- | --- | --- |
| `points` | `(N, 2)` | Coordinates in mesh coordinate units |
| `triangles` | `(T, 3)` | Vertex indices into `points` |
| `scalar` | `(N,)` | Scalar value at the same indexed vertex |
| `boundary_edges` | `(E, 2)` | Physical boundary connectivity |
| `boundary_tags` | `(E,)` | Marker name for each boundary edge |
| `boundary_nodes` | `(P,)` | Unique protected vertex indices |
| `field_name` | scalar string | Exact extracted column name |

No scalar/coordinate normalization or solution interpolation is performed. NPZ is loaded without pickle by the adaptation program.

## Triangular mesh adaptation

```python
mesh_adaptation(input_path, target_nodes, epsilon, p, h_min, h_max,
                max_aspect_ratio, collapse_threshold, split_threshold,
                max_iterations, output_path='adapted_mesh.su2', *,
                diagnostics=None, history_path=None, stage="standalone",
                cycle=1, subiteration=1, on_remeshing=None)
```

[mesh_adaptation.py](mesh_adaptation.py) consumes the seven-array NPZ and explicit metric/remeshing parameters, writes a new SU2 mesh and returns `converged`, `stationary` or `iteration_limit`. `p`, `target_nodes` and `max_iterations` are positive integers; lengths use mesh coordinate units, epsilon uses scalar-Hessian units, and edge thresholds are dimensionless metric lengths. Dependencies are NumPy and the standard library.

The existing method uses double P1 recovery, Hessian symmetrisation, absolute eigenvalues with an epsilon floor, the analytical Lp metric, size/aspect-ratio bounding and complexity restoration. Its continuous P1 source metric remains fixed throughout one remesh. Local operations split/collapse edges, swap diagonals and relocate vertices. The workflow recomputes this metric from the latest CFD field at each adaptation step; it adds no alternative reconstruction or remesher.

`target_nodes` is an indicative vertex budget: the actual mathematical target is `C_star = sqrt(3)/2 * target_nodes`. Bounding restores metric complexity; it neither imposes the final vertex count nor proves remeshing/spatial convergence. A stationary or iteration-limited valid mesh can be used, with its status explicitly retained.

The optional `diagnostics` dictionary is a backward-compatible observation interface added in Mission 03. The internal `adapt_mesh(..., max_iterations, diagnostics=None)` forwards already computed final metric/physical quality statistics, metric-edge RMS deviation from one, short/long edge counts and frozen-edge violations; operation counts accumulate across passes. The public wrapper adds bounded complexity and relative complexity error. Neither return contract nor numerical choices change. No value is inferred from unavailable diagnostics.

The optional `history_path` enables pass histories, boundary-marker statistics and the latest distribution snapshot. The CLI exposes this as `--history`. The workflow supplies the Euler/RANS stage, cycle and subiteration, and uses the optional phase callback when remeshing begins. [Indicator definitions and monitoring commands](../docs/remeshing-monitoring.md).

### Working mesh and fixed source metric

`MetricField` owns the immutable source coordinates, triangle adjacency, barycentric maps and nodal tensors. `Mesh` maintains compact vertex, edge and triangle arrays with geometric capacity growth and reusable inactive slots. It records vertex-to-triangle incidence and two edge owners, and caches nodal metrics, integrated edge lengths, metric midpoints, triangle areas and mean-ratio qualities. Edge generations distinguish recycled slots from the IDs in an operation snapshot. Only export compacts the numbering.

At initialization, vectorized endpoint integration covers every original source edge. A candidate segment within a single source triangle uses the same analytical integral. Otherwise the Straight Walk follows the exit face to the next source triangle and integrates each affine piece. An axis-aligned bounding-box hierarchy supports point location and segment clipping at ambiguous crossings, including source vertices, nearly tangent segments and coincident source edges. Clipping checks continuous coverage of the entire segment. It first uses geometric crossings with roundoff cleanup at endpoints, then the existing barycentric tolerance for ambiguous cases. A real exterior gap rejects the candidate.

The metric midpoint is obtained by inverting the integral on its affine piece. A split restricts the parent's cached integration intervals to its two children, which inherit half of the parent's metric length. Moves resample the immutable source metric at the new position. The metric-weighted relocation stencil still uses the metric at each arithmetic edge midpoint.

`Remesher` evaluates geometry, topology and metric constraints for each candidate cavity before committing its connectivity and properties. Relocation reuses a fixed reference cavity during backtracking. The original split, collapse, swap and relocation sequence, thresholds, quality definition and stopping rules are retained. `MeshAdaptation` runs those passes and reports the existing diagnostics. Differences in floating-point accumulation, midpoint inversion and deterministic ordering can change individual edits.

### Boundary policy

The workflow keeps the original polygonal segments, vertices and marker assignments throughout adaptation. It permits subdividing and coarsening each segment above its baseline minimum, and permits eligible interior-to-boundary collapses towards an unchanged boundary endpoint. A standalone invocation opts in with `--baseline-mesh` using the same original mesh at every call. Standalone calls without a reference retain the fixed boundary policy. [Geometry, convergence and controls](../docs/boundary-adaptation.md).

With `BOUNDARY_RELOCATION=YES`, the workflow also tests safeguarded metric-midpoint moves of adaptive marked vertices along their original segments. The elementary Python interface accepts the optional keyword `boundary_relocation=True` with a baseline reference. Permanent vertices retain their fixed coordinates.

With practical convergence, the optional interior criterion assesses edges whose incident triangles have no marked boundary vertices. Global validity and zero unresolved marked edge violations are required. The earlier non-marked edge diagnostics remain available. [Interior status and CSV populations](../docs/interior-convergence.md).

### Verification and performance

Run `.PROJECT_CFDvenv/bin/python -B -m unittest discover -s tests -v` from the repository root after the interpreter check in [environment.md](../docs/environment.md). The tests cover analytical reconstruction and integration, metric bounds, topology, fixed geometry, active caches, slot reuse, the public CLI and the SU2 round trip through the workflow's host reader. [The benchmark report](../docs/remesher-benchmark.md) records measurements, the reference comparison and the solver-qualification status.

## Docker CFD runner

```python
run_simulation(mesh_path, config_path, *, log_path=None, n_cores=4)
```

[run_simulation.py](run_simulation.py) requires an existing mesh and `.cfg` accessible through a writable bind mount of `su2-docker`. It returns `None`; SU2 writes into the configuration directory, subject to configured filenames. It uses only the standard library and the Docker CLI. It inspects the existing container, selects the most specific matching host bind mount, maps paths, creates a temporary local configuration and runs `SU2_CFD` synchronously through `mpirun`.

If initially stopped, the container is started for the solve and stopped in `finally`. An already-running container is left running. Temporary launch configuration/PID markers are removed; scientific inputs and outputs are retained. Extraction/adaptation/plotting execute on the host, with no newly started container left running between solves. No image, mount, dependency or resource setting is changed.

The runner uses the documented non-interactive Python/MPI activation, optional terminal-plus-file output streaming, writable-mount checking and safe relative mesh naming for sibling workflow snapshots. On interruption, a unique invocation PID marker supports a guarded termination attempt. Full signal propagation and cleanup races remain unqualified.

`log_path`, when supplied, must be a new file. The original two-argument call and CLI remain accepted. The runner makes no CFD-convergence claim from a zero exit code; the workflow inspects outputs, history and explicit solver messages. Non-interactive activation uses the container-specific path recorded in [environment.md](../docs/environment.md), not the high-level `SU2` Python package.

See the [workflow guide](../03_adaptive_workflow/README.md) for execution instructions and the deferred validation list. No elementary program, Docker command or CFD calculation was executed during Mission 03.
