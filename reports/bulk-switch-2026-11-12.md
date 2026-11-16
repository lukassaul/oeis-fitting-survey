# Reduced-work census switch — November 12, 2026

The user authorized a main-entry-only census and reuse of fixed basis decompositions. These changes are implemented in `oeis_fp.bulk`, with explicit optional fit/record hooks in `compact.py`. The existing daily task will execute the separate `runs/v2` plan starting November 13. Its schedule, 20,000-record daily cap and 40-minute total allowance remain unchanged.

## What is saved and compared

The source commit, complete accession frame and compact numerical protocol stay fixed. All seven families and both selected budgets remain. The cached solver evaluates the same orthonormal SVD residual and retains the original eligibility and tie rules. At most 45 supported decompositions are initialized per process, then reused for every series in that process. Unsupported spline budgets are still flagged.

No supplementary b-file is retrieved or read from the old enriched cache. Available main-entry windows are measured; unavailable windows remain explicit. A later enrichment pass is possible but is not scheduled or started by this change.

The v2 census restarts at the beginning of the frozen frame to produce consistent main-only coverage. V1's 1,915 saved records, 985 pending retries and its histograms remain separately available and unchanged; the two counts must never be added. V1 reproducibility uses its original frozen setup commit. Its old plan correctly rejects the changed compact implementation if mixed with new code.

## Validation

All **28 offline checks passed**: the prior 23 checks plus five new groups covering cached decompositions, exact record agreement, no-network main acquisition, isolation from cached enrichment, checkpoint replay/resume, prefix-only deadline handling, source/plan guards and quotas.

The new compact records matched the original path **byte-for-byte for 1,000 main-entry records and 300 additional enriched-source inputs**. The enriched inputs are regression tests only; v2 does not consume them. Synthetic checks cover zero energy, constant data, random signed data, huge values and numerical exclusions. The cache test verifies 45 supported SVD calls across repeated full-window sequences.

On the first 1,000 main entries:

| Measurement | Seconds |
|---|---:|
| Read main-entry rows | 0.0140 |
| Original uncached fitting | 2.2095 |
| Cached fitting, including initial decompositions | 0.3130 |
| Complete dry checkpoint, including frame checks and local shard writes | 0.7472 |

The fitting speedup on these same input terms was **7.06×**. The dry checkpoint made **zero network requests**, wrote a 308,080-byte binary shard in a temporary validation directory, and left both committed and production-local state unchanged. This checkpoint was not published or counted as survey progress. Cold archive reconstruction and GitHub persistence are excluded from these measurements; actual daily throughput will be assessed on the next scheduled run.

## Coverage cost

Only **921, 412, 108 and 1** of the first 1,000 main entries have 8, 32, 64 and 128 terms, respectively. These sample denominators include withdrawn/status records; they are available-window counts, not usable-ranking counts. Full main-only coverage must be reported per window, and no unavailable window establishes a fitting failure or population gap.

## Reproduce and resume

Run `PYTHONPATH=src python scripts/validate_bulk.py --cache .cache/oeis-v1` for the offline checks, comparisons and fitting benchmark. The fixture-based deadline/resume checks also exercise the complete prepare-and-read path. The additional measured 1,000-entry dry checkpoint used copies of the new frozen plan/initial state and the shared frame in a temporary root, `bulk.prepare(..., count=1000, seconds=600, day='2026-11-13')`, and patched `oeis_fp.corpus.request` to raise on any network request.

The new plan is `runs/v2/frozen.json`; its canonical SHA256 is `b160eb41033df882835833713d671ffef6f2fb09ed1462ca1ee8d82ebb90f456`. The new initial state is `runs/v2/state.json` at cursor zero. The prepared-state publication barrier, source/frame/code guards, atomic shard-plus-state commits, expected-head lease and checksum readbacks remain required. See `runs/v2/README.md` for execution and reporting instructions.

No analytic-continuation results, schedule, other automation, public settings or external compute service was changed.
