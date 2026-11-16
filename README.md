# OEIS fitting-profile survey

Private computational survey of OEIS reconstruction profiles, independent of the analytic-continuation survey. The computational pilot passed under frozen protocol `1.0.0-pilot`; see [the pilot report](reports/pilot-completion.md) and [machine-readable validation](results/pilot/validation.json).

## Current bulk census

The November 12 bulk-only implementation remained local; the scheduled task continued using v1. The November 16 repair publishes that implementation and switches the existing automation to it.

[Run v2](runs/v2/README.md) is activated on November 16, 2026: use only main-entry terms from the same pinned bulk snapshot and reuse fixed basis decompositions. Supporting-file downloads are deferred. This keeps the seven bases, selected budgets and compact schema while reducing work per sequence. Missing long windows remain explicit. The daily morning task keeps its 20,000-record cap and 40-minute total allowance.

V2 starts a separate census from the beginning of the frame; its counts and histograms must not be merged with the enriched v1 pass. See [the switch report](reports/bulk-switch-2026-11-12.md) and [offline validation](reports/bulk-validation-2026-11-12.json).

## Historical enriched run

[Run v1](runs/v1/README.md) pinned the official source snapshot, accession frame, numerical protocol and implementation hashes. It saved 2,439 records, including 32 withdrawn entries, through November 13. Its enriched results and retry queue remain available separately. V1's frozen setup code is preserved at commit `882ead000f160756bb0a0d280e8a9d348e0b7fa9`; the analytic-continuation survey remains independent.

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

The main-only v2 census follows the completed engineering gate and offline equivalence validation. Full OEIS metadata, related-family grouping and selection/null-model checks remain necessary before interpreting population deficits or gaps. Growth taxonomy remains unresolved. Reconstruction/compression scores are not measures of mathematical importance.

No analytic continuation, program synthesis, minimum-program searches, extrapolation or publication automation. Daily execution is controlled by the separate fitting-survey automation; existing external survey schedules remain unchanged.

## Five-sequence compact regression test

[Results for A000001–A000005](reports/first-five-compact-test.md): all 20 windows available, 18 unit tests passed, and five compact records occupy 1,620 bytes including the header. The shared calibration snapshot contains only 128 terms per accession.

```bash
PYTHONPATH=src python scripts/test_first_five.py
```

This replays the captured source prefixes offline. Add `--refresh` only to fetch fresh b-files. A000004 is explicitly flagged as a zero-energy constant, with undefined relative-error ranking.
