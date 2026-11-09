# OEIS fitting-profile survey

Private computational survey of OEIS reconstruction profiles, independent of the analytic-continuation survey. The computational pilot passed under frozen protocol `1.0.0-pilot`; see [the pilot report](reports/pilot-completion.md) and [machine-readable validation](results/pilot/validation.json).

## Reproduce the pilot offline

```bash
pip install -e .
PYTHONPATH=src python scripts/validate_smoke.py
PYTHONPATH=src python scripts/finish_pilot.py
```

The pilot uses captured source records for A000001, A000002 and A000003 plus 18 deterministic synthetic tracks. Windows are 8, 32, 64 and 128 terms. It records compression/scaling characteristics, family fits at every supported coefficient budget, fixed-budget and expanding-budget error curves, controlled-depth/coordinate comparisons, perturbation sensitivity and occupancy histograms. No network access is needed for replay.

Optional figures: install Matplotlib and run `python scripts/plot_pilot.py`.

To explicitly refresh the three live source snapshots:

```bash
PYTHONPATH=src python -m oeis_fp.smoke --output results/first-three.json
```

Refreshing snapshots changes the data provenance; rerun both validators afterwards. `protocol/manifest.json` specifies the original smoke protocol; `protocol/pilot.json` freezes the completed computational pilot.

## Next stage and constraints

Ready for a bounded 100-sequence engineering survey. Full OEIS metadata, related-family grouping and selection/null-model checks remain necessary before interpreting population deficits or gaps. Growth taxonomy remains unresolved. Reconstruction/compression scores are not measures of mathematical importance.

No analytic continuation, program synthesis, minimum-program searches, extrapolation or publication automation. No jobs are scheduled by this repository, and no external survey schedules are changed.
