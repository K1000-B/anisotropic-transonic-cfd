# Anisotropic remesher verification and benchmark

Measured on 2026-11-29. The reference is `9cb7da17ca68d4e5de14d77ab58c0a7d9499958a`.
The rewrite is `5d95dba` on `refactor/high-performance-anisotropic-remesher`.
The timed source SHA-256 is
`786fc14a3ba49244fec35124224a46d93a748d99511ae5a01402dcc5c160e7a2`.
Timing uses a single serial Python 3.14.7 process with NumPy 2.5.5 on the ARM64 Apple M2 Pro development machine.

## Workloads and timings

The synthetic square has a triangular grid with a deterministic interior perturbation and a smooth nonuniform scalar. The Euler workload reuses the first-cycle Mach NPZ from the historical NACA 0012 run. For the matched benchmark only, the historical `outlet` edges were relabelled `farfield` in both inputs to give the reference and the rewrite equivalent protection. The original NPZ is unchanged. Its SHA-256 is `cff36f3301283bd695fae81c74791e7ca67c5fedb49855db92a85fce1d098ea9`. The matched input SHA-256 is `6257705ca0f68f8c309ede02d8d9fb9ce14a4a22beb7349768be97e149ba50e1`.

Both versions use two passes, `p=2`, `epsilon=1e-8`, and thresholds 0.707 and 1.41. The square uses `floor(1.15 N)` target nodes, size bounds `[1e-4, 10]` and aspect bound 100. The Euler input uses 10,000 target nodes, size bounds `[1e-5, 100]` and aspect bound 1,000. Each row is a process-level measurement. Wall time covers NPZ loading through SU2 export and excludes input generation and any comparison after export. Peak RSS is the process high-water mark, including setup. Times are single observations on a shared workstation, with separate profiled trials. There were no dependency, thread-count or solver-environment changes.

| Workload | Initial vertices | Reference wall (s) | Rewrite wall (s) | Speedup | Reference peak RSS (MiB) | Rewrite peak RSS (MiB) | Final vertices, ref / rewrite |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Square 24 | 576 | 3.793 | 0.450 | 8.43× | 73.3 | 48.1 | 804 / 804 |
| Square 64 | 4,096 | 29.829 | 3.546 | 8.41× | 226.6 | 84.8 | 5,873 / 5,873 |
| Square 128 | 16,384 | 193.718 | 14.294 | 13.55× | 338.5 | 217.5 | 23,803 / 23,803 |
| Euler Mach | 7,154 | 113.429 | 4.512 | 25.14× | 208.7 | 80.4 | 7,909 / 7,909 |
| Square 512 | 262,144 | Stopped at 150 s | 249.815 | — | — | 2,198.7 | — / 388,045 |

The rewrite reached 566,489 active vertices during the 512-square run and finished with 388,045 vertices. Its peak RSS was 2.147 GiB. The reference completed initialization and had reported no completed pass when the bounded trial stopped at 150.035 s. A full paired timing at that size remains unavailable. The 10× target was met for the Euler sample and the largest completed paired synthetic workload. The two smaller squares achieved approximately 8.4×. From 4,096 to 16,384 vertices, rewrite wall time grew 4.03× for a 4× input increase. From 16,384 to 262,144, it grew 17.48× for a 16× increase. The sample describes empirical scaling on these inputs.

## Profiling

Separate `cProfile` runs on Square 24 took 7.077 s and 0.825 s. Times below are inclusive, so rows that call one another overlap. Metric construction adds source geometry, incidence where used, Hessian recovery, regularization, optimal metric and bounding. Initial source search setup is accounted for separately.

| Phase or kernel | Reference (s) | Rewrite (s) |
| --- | ---: | ---: |
| Metric construction | 0.0127 | 0.0031 |
| Source metric field and spatial index initialization | 0.0135 | 0.0010 |
| Working mesh initialization, see scope below | 0.0036 | 0.0025 |
| Spatial index queries, point and segment | 1.2916 | 0.0135 |
| Exact edge-length access or candidate integral | 3.2402 | 0.2870 |
| Split | 0.6013 | 0.0927 |
| Collapse | 1.2902 | 0.2310 |
| Swap | 1.1592 | 0.1034 |
| Relocate | 3.6254 | 0.3723 |
| Candidate cavity validation | 5.0383 | 0.4374 |
| Global metric statistics | 0.2643 | 0.0004 |

Reference working mesh initialization measures the calls to `add_triangle` made directly by `adapt_mesh`. Rewrite initialization measures all of `Mesh.__init__`, including initial lengths, qualities and validation. The rewrite source edge extraction and ownership construction took 0.0003 s within source metric field initialization. Candidate validation in the rewrite adds geometry, topology and candidate edge integrals. The original length-access timing includes the reference cache lookups, while the rewrite column measures candidate integrals only. The original `edge_pieces` miss path itself took 2.9669 s.

| Count on Square 24 | Reference | Rewrite |
| --- | ---: | ---: |
| Requested point metric evaluations | 234,486 | 11,156 |
| Point evaluations reaching the reference interpolation cache miss path | 15,855 | — |
| Spatial candidate queries | 37,947 | 429 |
| Exact edge decomposition or candidate integration calls | 22,092 | 14,568 |
| Initial source edge integrals batched analytically | — | 1,633 |
| Committed edge cache reads counted in the rewrite | — | 67,534 |

The reference point LRU served 93.2% of point calls. The rewrite avoided most calls by reading nodal metrics directly and initialized the source edges in a single batch. On the profiled square, 429 of 14,568 candidate segments used spatial fallback and all 11,156 explicit point evaluations used local source information. The 67,534 recorded cache reads include cavity references and global statistics. They exclude direct reads for pass ordering and eligibility. Each accepted split reused the parent integral for its two children.

Candidate integration and relocation remained prominent after profiling. Coordinate and metric arithmetic for small cavities was moved to scalar kernels with early rejection. Global arithmetic stays batched in NumPy. The sequential edit dependencies were retained. No compilation or parallel edit engine was needed for the measured runs.

## Numerical regression

The comparison driver evaluates both final meshes through the same source field, checks oriented element areas, duplicate connectivity, domain area and exact equality of boundary coordinates, segments and tags, and invokes the project's SU2 reader for connectivity checks. It also compares the two independent integrators on 300 sampled edges from **each** export. Quantiles are measured over all final working edges or faces.

| Quantity | Square 24 | Euler Mach |
| --- | ---: | ---: |
| Maximum relative Frobenius error in the source nodal metrics | 1.20e-14 | 6.33e-12 |
| Largest relative metric length difference over the 600 sampled edges | 3.26e-11 | 5.47e-11 |
| Reference / rewrite bounded complexity | 573.308817334287 / 573.308817334289 | 8660.254038570998 / 8660.254038570922 |
| Reference / rewrite physical domain area | 1 / 1 | 1827.227490750844 / 1827.227490750844 |
| Reference / rewrite final triangles | 1,514 / 1,514 | 15,212 / 15,212 |
| Reference / rewrite metric edge length 5%, 50%, 95% | 0.69761, 0.95887, 1.24684 / 0.69761, 0.95887, 1.24684 | 0.54531, 1.02275, 2.03887 / 0.54743, 1.02203, 2.04335 |
| Reference / rewrite metric quality 5%, 50%, 95% | 0.76817, 0.95319, 0.99514 / 0.76817, 0.95319, 0.99514 | 0.66346, 0.95400, 0.99622 / 0.66617, 0.95369, 0.99609 |

| Workload | Version | Splits | Collapses | Swaps | Relocations | Final short / long edges |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Square 24 | Both | 722 | 494 | 227 | 1,548 | 127 / 38 |
| Square 64 | Both | 5,463 | 3,686 | 1,427 | 12,341 | 1,252 / 114 |
| Square 128 | Reference | 21,777 | 14,358 | 5,629 | 50,117 | 5,418 / 221 |
| Square 128 | Rewrite | 21,777 | 14,358 | 5,629 | 50,117 | 5,414 / 221 |
| Euler Mach | Reference | 5,591 | 4,836 | 3,549 | 9,176 | 2,293 / 4,003 |
| Euler Mach | Rewrite | 5,591 | 4,836 | 3,550 | 9,134 | 2,280 / 4,012 |
| Square 512 | Rewrite | 352,232 | 226,331 | 82,432 | 809,743 | 96,078 / 887 |

Vectorized recovery changes floating-point summation order. Source traversal integrates at geometric interface locations with tolerance-based clipping only when necessary. The rewrite uses closed-form midpoint inversion and a displacement form of the same relocation solve. These changes and stable slot-based tie ordering explain why local quality and length decisions can diverge. The tests do not identify the first operation causing the Euler trajectories to diverge. Boundary immutability applies to all markers and is the intentional policy change relative to legacy editable `outlet` edges. The continuous P1 metric, prescribed complexity, quality formula, operation criteria and stopping controls are preserved. All completed timed runs reported `iteration_limit`.

## Verification scope

Sixteen automated tests passed. They cover affine-gradient and interior quadratic-Hessian reconstruction, metric eigenvalue bounds and bisection, subdivided and multi-region metric integrals, collinear and near-tangent segments, rejection of exterior points and hole crossings, active slot reuse, manifold fans, cavity geometry and cache comparisons after each type of edit. The small edit sequence checks for triangle overlap with an independent separating-axis test. The large export was reread and checked for positive orientation, duplicates, exact equality of the 2,044 tagged boundary segments and unit physical area. Global pairwise overlap testing was limited to the small edit sequence. Large-mesh verification assumes conforming source connectivity.

The unchanged host workflow functions read the retained Euler ASCII restart, resolved Mach, produced the seven-array NPZ, performed both remeshing passes, reread the adapted SU2 mesh and generated the mesh plot. The output preserved all 606 original tagged boundary segments, including the historical `outlet`. The two-marker geometry was exercised separately using the analytical field `0.5*x^2 + 0.8*y^2 + 0.2*x*y`. The workflow reader accepted the export with 9,307 vertices and 18,008 triangles and all 606 original `airfoil` and `farfield` segments. The quadratic field is a verification input.

Native SU2 mesh interoperability remains awaiting a solver run. Automatic review rejected the planned two-solve, one-iteration workflow check because the repository instructions retain the earlier SU2 launch restriction. No new solver output was generated in these measurements. The relevant format and solver settings are documented by [SU2's native mesh specification](https://su2code.github.io/docs_v7/Mesh-File/) and the [SU2 8.5.0 configuration template](https://github.com/su2code/SU2/blob/v8.5.0/config_template.cfg).

Sorting phase snapshots costs O(E log E), and committed state uses linear storage in the allocated entities plus the total number of retained source-crossing intervals. Walk cost is proportional to traversed source triangles in ordinary cases. Degraded box overlap, long source walks and high-valence cavities can increase cost. The benchmarks establish feasibility over the measured sizes. They do not establish universal complexity bounds, adaptation convergence, discretization convergence or physical validation.

## Reproduction

From the repository root, run the interpreter identity check in [environment.md](environment.md). Then run the tests and benchmark each version in a fresh process. The optional profile and distribution passes have separate resource measurements.

```sh
.PROJECT_CFDvenv/bin/python -B -m unittest discover -s tests -v
mkdir -p local/remesher-benchmark
git show 9cb7da17ca68d4e5de14d77ab58c0a7d9499958a:02_mesh_adaptation/mesh_adaptation.py \
  > local/remesher-benchmark/reference.py
.PROJECT_CFDvenv/bin/python -B tests/benchmark_remesher.py \
  local/remesher-benchmark/reference.py local/remesher-benchmark/repeat-reference --square 128
.PROJECT_CFDvenv/bin/python -B tests/benchmark_remesher.py \
  02_mesh_adaptation/mesh_adaptation.py local/remesher-benchmark/repeat-rewrite --square 128
.PROJECT_CFDvenv/bin/python -B tests/compare_remeshers.py local/remesher-benchmark/reference.py \
  local/remesher-benchmark/repeat-reference local/remesher-benchmark/repeat-rewrite
```

Use `--square 24`, `--square 64`, or `--square 512` for the other square cases. Add `--profile` to persist the function profile and counters. For the Euler comparison, use `--input` with the retained original Mach NPZ in both benchmarks and `--euler` for the comparison driver. The comparison requires matching input hashes and pass counts. Detailed benchmark logs, profiles and generated SU2 outputs remain under ignored `local/remesher-benchmark/`.
