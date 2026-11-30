# Metric variation and remaining remeshing defects

This investigation retains the bounded optimal metric and its complexity restoration. It compares cached tensor samples and metric edge lengths on the actual connectivity. The central workload is the second retained Euler adaptation, stopped after 20 passes, with boundary relocation disabled. The matched Mach and deterministic polygon workloads give separate comparisons. The benchmark flag `--gradation-diagnostics` records both source and terminal populations in `metric_variation.json`. This post-processing is outside the timed remeshing call.

## Indicators

For two SPD tensors, the variation is the maximum absolute logarithm of the generalized eigenvalues of the pair. Cholesky whitening gives the same eigenvalues as symmetric inverse-square-root whitening. Reversing the edge replaces the eigenvalues by their reciprocals. Dividing the variation by the exact integrated metric length gives a rate per unit of metric distance. Short defect edges can inflate this rate, so the unnormalized variation and the length distribution are reported alongside it.

In 2D, `det(M)^(-1/4)` is the geometric-mean principal size and the square root of the eigenvalue ratio is the metric aspect ratio. The analysis records absolute log changes of both. It measures the acute angle between principal eigenvector lines only if both endpoint aspect ratios are at least two, where directions are separated from the isotropic limit. This cutoff is used for descriptive reporting only. Size and aspect bound occupancy counts an edge if either endpoint reaches the bound within a relative comparison tolerance of 10⁻⁸.

## Evidence

| Retained Euler cycle 2 population | Edges | Median metric length | Median SPD variation | 95th percentile SPD variation | Median rate |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pure interior conforming | 100,484 | 1.039 | 0.124 | 0.827 | 0.116 |
| Pure interior unresolved | 252 | 0.683 | 0.173 | 0.978 | 0.274 |
| Boundary-influenced conforming | 2,227 | 0.984 | 0.456 | 2.458 | 0.454 |
| Boundary-influenced unresolved | 265 | 0.599 | 1.173 | 3.315 | 2.164 |
| Unresolved marked edges | 8 | 0.633 | 1.156 | 1.676 | 1.859 |
| Unavoidable marked edges | 387 | 0.500 | 1.344 | 2.928 | 2.829 |

In this case the boundary-influenced unresolved group has higher median log size change (0.188 versus 0.073), log aspect change (0.348 versus 0.175) and direction change (11.16° versus 3.56° among strongly anisotropic pairs). No unresolved marked edge touches a size or aspect bound. Only 1.51% of the unresolved boundary-influenced edges touch the small-size bound, compared with 4.22% among conforming boundary-influenced edges. Most pure interior edges conform despite a tail of spatial metric variation. The standalone analysis took 0.281 s for this run.

On the matched Mach input, the corresponding boundary-influenced median SPD variations are 0.241 for conforming and 0.288 for unresolved edges. The normalized medians are 0.248 and 0.589. The deterministic square gives 0.313 and 0.284 for raw variation, with only four boundary-influenced unresolved edges. The latter example illustrates how length normalization can raise the reported rate for short edges even when the raw variation is lower.

The eight original marked defects lie on feasible baseline segments and all eight collapses hit the existing length guard. Boundary relocation removes six of them using identical source metric tensors. At the final fixed pass, one surviving adaptive endpoint fails the length tests and the other fails the cavity minimum-quality test. Higher tensor variation is associated with defects in the retained Euler case, and geometry, feasibility, boundary connectivity and operation acceptance also differ between the populations. These observations cannot isolate a causal gradation effect.

## Decision

Keep the original metric. The largest measured defect reduction came from releasing an admissible geometric degree of freedom under the existing metric. The case-dependent association, the low bound occupancy of the problematic edges, and the satisfactory pure interior metrics provide insufficient evidence for changing the optimal bounded metric. There is no `METRIC_GRADATION` control. A future causal study would need a fixed-mesh, fixed-complexity metric comparison with explicitly verified SPD, size and anisotropy bounds.

See the [Mission 03 verification report](mission-03-verification.md) for the benchmark commands and analysis limits.
