# Initial smoke test — 2026-11-08 (America/New_York)

Historical smoke-test report. The completed computational pilot and current readiness assessment are in [pilot-completion.md](pilot-completion.md).

Status at this initial stage: initial implementation test passed; **not corpus-ready**.

This test ran against live OEIS b-files for A000001, A000002 and A000003, and then replayed the captured indexed integer terms twice without network access. Source URLs, retrieval timestamps, b-file checksums, first indices and exact integer strings are retained in `results/first-three.json`. All four windows were available for every sequence.

No schedules, analytic-continuation survey settings, or public-posting settings were changed. The test is stored on the private `work/initial-survey-test` branch.

## Checks executed

- Six starter tests passed, including uncapped log depth through five iterations, term-preserving blocker checks and preprocessing scale records.
- 283 basis-generated reconstruction tests passed. Maximum relative residual: 7.03e-15.
- DCT, Walsh and Haar discrete orthogonality, Walsh sequency ordering, spline partition of unity and real coefficient counts checked.
- 18 synthetic integer tracks across four windows: 72 windows and 5,094 supported fits, without solver failures. The 198 unsupported spline budgets remain explicit.
- Three OEIS sequences: 849 supported fits, without solver failures. The 33 unsupported spline budgets remain explicit.
- Two offline replays matched the original classifications, coefficients, ranks, condition numbers and errors exactly in this environment, excluding runtime fields. This is not a claim of bitwise agreement across different numerical libraries or platforms.
- Initial per-window occupancy counts and 12 transition records (three adjacent transitions plus 8->128 for each accession) were generated. Transition error comparisons use shared supported coefficient budgets and record both applied log depths. These are native-window reconstruction comparisons.

## Coverage and preprocessing

| Accession | First b-file index | Available source terms | Log depth at 8 / 32 / 64 / 128 |
|---|---:|---:|---|
| A000001 | 0 | 2,048 | 0 / 0 / 0 / 0 |
| A000002 | 1 | 10,502 | 1 / 1 / 1 / 1 |
| A000003 | 1 | 20,000 | 1 / 1 / 1 / 1 |

First b-file indices are preserved; complete OEIS offset metadata is still pending ingestion. No term was dropped to permit an additional logarithm.

Protocol 0.3.0-dev removes the two-log cap. Apply the first natural log when all original terms are positive; thereafter continue while every transformed term exceeds 1. Stop as soon as any transformed term is at most 1, retaining that window intact and recording the depth and blocking indices. The S17 synthetic track now reaches depth 4. The three OEIS smoke sequences retain their original depths and numerical fits.

All three have mixed monotonic direction and no qualifying exact period in each tested window. These limited categorical results do not imply stability of the fitting profiles.

## Example of cross-window behavior

Chebyshev reconstruction with two real coefficients, energy-normalized error (lower means closer reconstruction):

| Accession | 8 terms | 32 terms | 64 terms | 128 terms |
|---|---:|---:|---:|---:|
| A000001 | 0.379174 | 0.729750 | 0.868520 | 0.951361 |
| A000002 | 0.702885 | 0.724291 | 0.707081 | 0.707076 |
| A000003 | 0.620420 | 0.331559 | 0.280884 | 0.235613 |

Thus fitting errors change differently across windows even when the recorded direction and log depth stay the same. Each window uses its native coordinate map. These values are descriptive; they are neither extrapolation results nor evidence of mathematical importance or a distributional gap.

## Pre-fit characteristics (protocol 0.4.0-dev)

Each available sequence/window now retains a `preprocessing` record before fitting:

- Log depth, transform convention, stopping reason and original blocking indices; additive shift and number of dropped terms are both zero.
- Exact raw minimum and maximum, log10 of maximum absolute magnitude and raw span. Zero magnitudes/spans have null logarithms.
- Transformed minimum, maximum, mean, population standard deviation, span, L2 norm and RMS.
- Log10 of raw span divided by transformed span, describing range reduction rather than a storage compression ratio. It is null when either span is zero.
- Applied amplitude offset and multiplier, currently 0 and 1 (identity).
- Original index bounds and family-specific coordinate maps, including Fourier and DCT conventions.
- Energy and range error-normalization denominators, with null normalized errors for zero denominators.

These characteristics are stored independently for every window so changes in preprocessing can be examined alongside error curves. Existing fit results are unchanged. No error-curve summary metric has yet been frozen.

## Best tested fitting family per window

Rank by energy-normalized reconstruction error at the largest tested common budget, k=min(16, floor(N/4)). Lower is better. Ties use relative tolerance 1e-10 and absolute tolerance 1e-12. At these dyadic budgets Walsh and Haar span the same piecewise-constant space, so their ties are expected.

| Accession | N | k | Best family | Error |
|---|---:|---:|---|---:|
| A000001 | 8 | 2 | Hermite | 0.312309 |
| A000001 | 32 | 8 | Walsh / Haar | 0.651645 |
| A000001 | 64 | 16 | Real Fourier | 0.791080 |
| A000001 | 128 | 16 | Real Fourier | 0.905741 |
| A000002 | 8 | 2 | Real Fourier | 0.684653 |
| A000002 | 32 | 8 | DCT-II | 0.691752 |
| A000002 | 64 | 16 | Chebyshev | 0.658078 |
| A000002 | 128 | 16 | Walsh / Haar | 0.698771 |
| A000003 | 8 | 2 | Walsh / Haar | 0.500000 |
| A000003 | 32 | 8 | Walsh / Haar | 0.280998 |
| A000003 | 64 | 16 | Walsh / Haar | 0.227901 |
| A000003 | 128 | 16 | Walsh / Haar | 0.199592 |

These are best tested reconstructions within the specified families and budgets. They do not establish predictive models or mathematical importance. Errors refer to the preprocessed target (raw at depth 0; logarithmic at depth 1 here).

## Numerical findings and pilot correction

Six Hermite design matrices (k=14..16 at N=64 and 128) have condition numbers above 1e8, reaching about 9.92e9. They remained full numerical rank and reconstructed basis-generated vectors, but coefficient interpretation is sensitive. No Gaussian width, coordinate scale or other basis-specific convention was tuned.

The earlier proposed S17 track, 2^(2^n) for n=0..127, cannot practically be materialized as exact integers. That earlier feasibility statement was incorrect. This initial calibration replaces S17 with 2^(1000(n+1)); its largest term has 128,001 bits. S07 still supplies superexponential growth. The change is explicit in `results/validation.json` and must enter the frozen pilot specification before a corpus run.

The corrected supported-fit count is 283 per sequence across all four windows: 12 at N=8, 53 at N=32, and 109 each at N=64 and N=128. Earlier planning counts understated this.

## Remaining acceptance gates

Growth classification is deliberately unresolved/not_yet_calibrated in this starter. Post-transform classification, runs/jumps, concentration diagnostics, complete OEIS metadata, related-family grouping, controlled-coordinate comparisons and perturbation calibration remain incomplete. Held-out evaluation and extrapolation were not performed. The occupancy JSON is a small test of count output, not the complete planned histogram atlas. No population or gap conclusions are supported by these three accession numbers.

## Reproduce

From the repository root with NumPy and SciPy installed:

```bash
PYTHONPATH=src python scripts/validate_smoke.py
PYTHONPATH=src python -m oeis_fp.smoke --input results/first-three.json --output results/replay.json
```

To refresh the live smoke test instead:

```bash
PYTHONPATH=src python -m oeis_fp.smoke --output results/first-three.json
PYTHONPATH=src python scripts/validate_smoke.py
```

Review the exact dependency versions and implementation checksum in `results/validation.json`. Refreshing live inputs changes the source snapshot; the existing stored test remains reproducible offline.
