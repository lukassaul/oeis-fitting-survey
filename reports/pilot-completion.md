# Completed computational pilot

Protocol: **1.0.0-pilot**. Status: **passed**. Next stage: a bounded 100-sequence engineering survey.

The pilot uses the three captured OEIS accessions and 18 deterministic synthetic tracks, with windows 8, 32, 64 and 128. It fetches no new data and changes no schedules. Full original source records remain in `results/first-three.json`.

## Fixed-budget error curves

Best eligible family at **k=2**; energy-normalized reconstruction error, lower is better:

| Sequence | N=8 | N=32 | N=64 | N=128 | Endpoint log-log slope |
|---|---:|---:|---:|---:|---:|
| A000001 | 0.312309 | 0.707600 | 0.857583 | 0.944369 | 0.3991 |
| A000002 | 0.684653 | 0.722345 | 0.705724 | 0.706847 | 0.0115 |
| A000003 | 0.500000 | 0.320756 | 0.261842 | 0.225371 | -0.2874 |

A slope below zero indicates decreasing relative error over this interval; a positive slope indicates increasing relative error. Native preprocessing is used in this table. These are descriptive reconstruction profiles.

![Fixed-budget error curves](../figures/pilot-error-curves.svg)

## Frozen conventions

- Per-family and best-family curves retain every tested budget 1..16, with unavailable budgets explicit. Expanding-budget curves use min(16, floor(N/4)). Only k=1 and k=2 cover all four windows; spline curves begin at k=4 and cannot cover N=8.
- Each curve reports observed coverage, mean error, trapezoidal mean over log2(N), endpoint change, endpoint log-log slope, largest adjacent increase and definite winner switches. Missing windows are never bridged. Complete-curve averages require four windows. Logarithmic error summaries are null at errors <=1e-12.
- Errors are evaluated by an orthonormal SVD projection, avoiding cancellation from reconstructing ill-conditioned coefficients. The rank cutoff is max(matrix shape) times machine epsilon times the largest singular value.
- Ties use relative tolerance 1e-10 and absolute tolerance 1e-12. Winner switches require disjoint tied winner sets. Fits with deficient rank or condition number >1e8 remain visible but are excluded from best-family envelopes.
- Native windows are compared with fixed-depth targets (depth chosen from the largest available window), and then fixed-depth targets on a fixed largest-window coordinate grid. The latter restricts the parent design matrix to its prefix. Normalization denominators remain local to each target window and are stated explicitly.
- Compression depth, stop reason, raw and transformed scales, span reduction, amplitude scaling and coordinate maps are retained. Amplitude scaling remains the identity. Centered error is also retained to expose dominance by a constant level; zero target or centered norms yield null normalized errors.
- Raw direction, sign runs of first differences, largest jump divided by span, and transformed energy concentration are finite-window descriptors. No mathematical growth taxonomy is inferred.
- Histograms use fixed left-closed, right-open error bins, with an unbounded final bin, an undefined count and a denominator. OEIS and synthetic populations are counted separately. Empty cells are descriptive; no statistical significance is assigned.
- Perturbation calibration uses one seeded Gaussian direction per window with unit RMS, at relative target RMS levels 1e-10 and 1e-6, at k=2 and the largest supported budget. The seed is 20261108+N. This tests numerical reconstruction sensitivity after preprocessing, not robustness to integer edits or preprocessing-depth changes.
- Synthetic S17 is 2^(1000(n+1)), not the infeasible 128-term doubly exponential proposal. Its largest term has 128001 bits and its compression depth is 4.

## Verification

18 unit tests passed, including independent projection errors, analytic curve summaries, zero targets, missing windows, changing log depth, rank loss, tied winners and unrepresentable signed huge integers. The original smoke validation also passes independently.

The pilot checked 849 OEIS and 5094 synthetic supported fits in each of three coordinate/depth modes. It audited eligible nested-fit residual monotonicity, histogram conservation, equality of all modes at the reference window, and deterministic replay. There were 294 perturbation cases; maximum absolute family energy-error change was 1e-06, within the frozen numerical bound. The tied winner sets overlap in all 42 OEIS perturbation cases. Synthetic winner sets overlap in 226 cases, with 0 disjoint switches. Another 26 synthetic cases have undefined energy normalization and are excluded from winner comparisons. Conditioning exclusions are retained in machine-readable results rather than treated as failures.

## Compact production storage

The accepted production record uses **308 bytes per sequence**. The three OEIS sequences occupy **1,004 bytes** including the shared 80-byte header, with no scaling exceptions. A shared JSON manifest describes basis numbering, field offsets, protocol and source hashes. Four-window arrays retain small/large winner masks, direction and growth codes, log depths, scaling codes, numerical/availability flags, all seven family errors at both budgets, and winner margins. Winning errors and error curves are derived without duplicating measurements. Nonidentity scaling and unusually deep log counts use sparse, 25-byte exception rows.

18 unit tests pass, and all 21 OEIS/synthetic descriptor records agree byte-for-byte with exports from the detailed calibration calculations. At 400,000 sequences the fixed records and header occupy **123.2 MB**, before the shared manifest and rare exceptions. The fast production path computes only k=2 and min(16, floor(N/4)); it does not generate intermediate-budget, controlled-mode or perturbation archives.

Full diagnostic calculations remain part of pilot validation. Their verbose per-sequence dumps are regenerated only with `--keep-detailed`. The existing detailed files and captured sources are historical calibration fixtures. Growth code 0 remains unresolved; code 1 is used only for exact constants.

## Scope of readiness

The computational pilot is complete and supports an engineering run on 100 sequences. Before interpreting population deficits or gaps, ingest complete OEIS metadata, group related families, examine coverage/selection effects and freeze a statistical null/comparison design. Growth taxonomy, held-out prediction and extrapolation remain outside this reconstruction pilot. These results do not establish mathematical importance or any OEIS distributional gap.

## Reproduce

```bash
PYTHONPATH=src python scripts/validate_smoke.py
PYTHONPATH=src python scripts/finish_pilot.py
```

NumPy and SciPy are the only required numerical dependencies. Production export: `PYTHONPATH=src python -m oeis_fp.compact`. See `reports/compact-storage.md` for the binary layout and reader. Optional figure regeneration: `python scripts/plot_pilot.py` with Matplotlib installed. Frozen conventions are also recorded in `protocol/pilot.json`. Current production descriptors live in `results/compact/`. Historical detailed calibration fixtures live in `results/pilot/`; use `--keep-detailed` to regenerate them. The deterministic generator and checks reproduce all family fits without retaining those dumps by default. Validation retains source/implementation checksums. Timing fields are observational and are excluded from deterministic scientific results.
