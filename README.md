# OEIS fitting-profile survey

Private research scaffold, protocol v0.2.0-dev. Independent of the analytic-continuation survey. No scheduled jobs or publication automation.

## Setup

```bash
python -m venv .venv
. .venv/bin/activate
pip install -e .
python -m oeis_fp.smoke --output results/first-three.json
```

The smoke command fetches OEIS b-files for A000001, A000002, A000003, preserves exact terms and offsets, and computes the first classification and fixed-basis reconstruction diagnostics for windows 8, 32, 64, 128 where available. Missing coverage is recorded. This is an initial implementation, not the fully calibrated corpus pipeline.

## Research constraints

- No analytic continuation, program synthesis, minimum-program searches, or publication.
- Do not change any external survey schedules.
- The 18-track synthetic calibration and numerical reference vectors must pass before corpus-scale analysis.
