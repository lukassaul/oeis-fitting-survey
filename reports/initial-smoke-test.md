# Initial smoke test — 2026-11-08 (America/New_York)

Status: initial implementation test passed; **not corpus-ready**.

This test ran against live OEIS b-files for A000001, A000002 and A000003, and then replayed the captured indexed integer terms twice without network access. Source URLs, retrieval timestamps, b-file checksums, first indices and exact integer strings are retained in `results/first-three.json`. All four windows were available for every sequence.

No schedules, analytic-continuation survey settings, or public-posting settings were changed. The test is stored on the private `work/initial-survey-test` branch.

## Checks executed

- Three existing starter tests passed.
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

All three have mixed monotonic direction and no qualifying exact period in each tested window. These limited categorical results do not imply stability of the fitting profiles.

## Example of cross-window behavior

Chebyshev reconstruction with two real coefficients, energy-normalized error (lower means closer reconstruction):

| Accession | 8 terms | 32 terms | 64 terms | 128 terms |
|---|---:|---:|---:|---:|
| A000001 | 0.379174 | 0.729750 | 0.868520 | 0.951361 |
| A000002 | 0.702885 | 0.724291 | 0.707081 | 0.707076 |
| A000003 | 0.620420 | 0.331559 | 0.280884 | 0.235613 |

Thus fitting errors change differently across windows even when the recorded direction and log depth stay the same. Each window uses its native coordinate map. These values are descriptive; they are neither extrapolation results nor evidence of mathematical importance or a distributional gap.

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
