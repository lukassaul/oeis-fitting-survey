# Main-entry-only OEIS census v2

Authorized November 12, 2026 and activated November 16 after discovering that the prepared changes had not reached GitHub or the automation. The existing daily morning task resumes on this pass. The frozen plan retains its original November 13 eligibility date; that is not evidence of an executed run. The fixed frame remains **401,133 records**, including **1,969 withdrawn entries**; the official source export is unchanged at `e62b819dcc59845376a2aa4a858040aab4da5066`.

## Reduced work

Read only the terms already present in the pinned bulk export. No per-accession network requests, LFS metadata, supporting-file downloads, or use of previously enriched cache rows. A missing 8/32/64/128-term window stays missing. Supporting-file enrichment is deferred, not automatically scheduled.

Cache fixed basis decompositions once per process: 45 supported SVDs for all seven distinct window/budget combinations, rather than up to 45 SVDs per full-length sequence. The projections, eligibility checks, tie decisions, seven families, selected budgets, logarithmic compression, identity scaling and 308-byte record schema are unchanged.

This pass starts at the beginning of the frame with **separate v2 shards, state and histograms**. The 2,439 existing enriched v1 records, its retry queue and all v1 artifacts remain historical and are not added to v2 counts. Recomputing their short prefixes is cheap and avoids mixing source-coverage policies. To reproduce v1, hydrate its frozen code commit; the updated compact module on the work branch has an explicit optional cached-fit interface and therefore a different implementation hash.

## Measured validation and coverage

See [validation](../../reports/bulk-validation-2026-11-12.json) and [switch report](../../reports/bulk-switch-2026-11-12.md). On the first 1,000 main entries, reading took 0.014 seconds and cached fitting took 0.313 seconds, including initial decompositions. Uncached fitting of the same terms took 2.209 seconds. All 1,000 compact records and an additional 300 enriched-source regression records agreed byte-for-byte. All 28 offline checks passed, including no-network acquisition, contaminated-cache isolation, numerical ties/flags, deterministic replay, deadline-prefix recovery, freeze guards and publication-before-advance behavior.

Available main-only windows in that validation sample were 921/1000 at 8 terms, 412/1000 at 32, 108/1000 at 64 and 1/1000 at 128. These denominators include withdrawn/status records; production coverage reports exclude withdrawn records explicitly. These are coverage counts, not usable-ranking counts or population-gap evidence.

Timings are local offline measurements and exclude cold archive rebuild and GitHub publication. Do not infer end-to-end daily throughput or a finish date from them. No production records were advanced by validation.

## Execute and persist

The daily target remains 20,000 records with a 40-minute total task allowance. Prepare checkpoints of up to 1,000; each checkpoint should now be inexpensive once the bulk cache is ready. The existing morning schedule and other automations remain unchanged.

```bash
PYTHONPATH=src python -m oeis_fp.bulk prepare --root . --cache .cache/oeis-v1 --count 1000 --seconds 600
```

Read the latest committed `runs/v2/state.json` and branch head before starting. Hydrate the new frozen code and `runs/v2/frozen.json`; verify its plan, protocol, implementation and shared `runs/v1/frame.u32.gz` hashes. `ensure_cache` validates the source snapshot and the runner validates its full accession frame. A valid existing cache is reusable, but only main-entry rows are read. If the cache must be rebuilt, fetch the pinned bulk archive once and verify it before parsing; no per-sequence fetch is permitted.

Inspect `runs/v2/prepared-bundle.json`. The runner **does not modify state.json**. Commit all listed shard files, including an exception table when listed, and publish the prepared state at `runs/v2/state.json` in one atomic commit. Require the latest state's canonical SHA256 to equal `base_state_sha256`, use the expected branch head without force, and read back state and shard hashes before advancing locally. Discard stale work on a mismatch. Never count an unsaved checkpoint as progress.

Per-checkpoint deadlines advance only through the fully calculated contiguous prefix. No acquisition retries are needed in this pass. A missing window is a recorded coverage outcome, not an acquisition failure. Report actual durable counts, source coverage, usable rankings and time spent preparing versus saving. Compare the next full run against November 12's 562 saved enriched v1 records, explicitly noting the changed source policy; do not describe the difference as a pure numerical speedup.

After all frozen accessions have durable v2 records, report final qualified coverage and pause only this task using its activation identity. Do not silently begin enrichment. The separate analytic-continuation survey is unaffected.

## November 16 activation repair

See [repair and checkpoint report](../../reports/bulk-activation-2026-11-16.md) and [fresh regression results](../../reports/bulk-validation-2026-11-16.json). The scheduled task must hydrate the published v2 implementation, use `python -m oeis_fp.bulk prepare`, and read/write only `runs/v2/state.json`. Never fall back to `oeis_fp.batch prepare` or resume the v1 retry queue. A cold source cache may require one verified bulk archive download; it must never trigger per-accession requests.
