# OEIS fitting-profile survey

Private computational survey of OEIS reconstruction profiles, independent of the analytic-continuation survey. The computational pilot passed under frozen protocol `1.0.0-pilot`; see [the pilot report](reports/pilot-completion.md) and [machine-readable validation](results/pilot/validation.json).

## Frozen full-corpus run

[Run v1](runs/v1/README.md) pins the official source snapshot, accession frame, numerical protocol and implementation hashes. It covers 401,133 records, including 1,969 withdrawn status records, and is scheduled to begin November 10, 2026. The daily targets ramp from 100 + 1,000 to 10,000 and then 20,000, with durable checkpoints and a resource cap. Actual activation is recorded in `runs/v1/activation.json`; the analytic-continuation survey remains independent.

## Compact production output

The default production record is **308 bytes per sequence**: tied winners, both selected budgets' seven-family error vectors, winner margins, direction/growth codes, preprocessing and quality flags. That is about **123 MB for 400,000 sequences**, plus one shared manifest and rare scaling exceptions. See [the compact format](reports/compact-storage.md).

```bash
PYTHONPATH=src python -m oeis_fp.compact --input results/first-three.json --output results/compact/first-three
```

This fast path computes only k=2 and min(16, floor(N/4)), reusing identical budgets at N=8. It does not save coefficients, intermediate-budget or controlled-mode fits, perturbation runs, raw term arrays or repeated error curves. Existing detailed pilot data are historical validation fixtures. Protocol, source and implementation references are saved once in the shared manifest.

## Reproduce the pilot offline

```bash
pip install -e .
PYTHONPATH=src python scripts/validate_smoke.py
PYTHONPATH=src python scripts/finish_pilot.py
```

The pilot uses captured source records for A000001, A000002 and A000003 plus 18 deterministic synthetic tracks. Windows are 8, 32, 64 and 128 terms. Calibration computes compression/scaling characteristics, family fits at every supported coefficient budget, fixed-budget and expanding-budget error curves, controlled-depth/coordinate comparisons, perturbation sensitivity and occupancy histograms. It exports compact records by default; pass `--keep-detailed` to regenerate verbose per-sequence fixtures. No network access is needed for replay.

Optional figures: install Matplotlib and run `python scripts/plot_pilot.py`.

To explicitly refresh the three live source snapshots:

```bash
PYTHONPATH=src python -m oeis_fp.smoke --output results/first-three.json
```

Refreshing snapshots changes the data provenance; rerun both validators afterwards. `protocol/manifest.json` specifies the original smoke protocol; `protocol/pilot.json` freezes the completed computational pilot.

## Next stage and constraints

The frozen run begins with the bounded 100-sequence engineering gate before scaling up. Full OEIS metadata, related-family grouping and selection/null-model checks remain necessary before interpreting population deficits or gaps. Growth taxonomy remains unresolved. Reconstruction/compression scores are not measures of mathematical importance.

No analytic continuation, program synthesis, minimum-program searches, extrapolation or publication automation. Daily execution is controlled by the separate fitting-survey automation; existing external survey schedules remain unchanged.

## Five-sequence compact regression test

[Results for A000001–A000005](reports/first-five-compact-test.md): all 20 windows available, 18 unit tests passed, and five compact records occupy 1,620 bytes including the header. The shared calibration snapshot contains only 128 terms per accession.

```bash
PYTHONPATH=src python scripts/test_first_five.py
```

This replays the captured source prefixes offline. Add `--refresh` only to fetch fresh b-files. A000004 is explicitly flagged as a zero-energy constant, with undefined relative-error ranking.
