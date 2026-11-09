# Frozen OEIS fitting survey v1

The fixed accession frame has **401,133 records**, including **1,969 withdrawn entries**. There are **399,164 fitting candidates**. The source is official `oeis/oeisdata` commit `e62b819dcc59845376a2aa4a858040aab4da5066`, exported November 8, 2026 at 03:00:09 America/New_York. Later additions and edits are outside this run.

Scientific settings, source policy, accession IDs and code checksums are frozen in `frozen.json` and `frame.u32.gz`. The compact record remains 308 bytes. Base entries and offsets come from the pinned archive. Missing long windows are supplemented from the supporting-file LFS object versions recorded in the same commit. Full object hashes and sizes are verified; conflicting offsets/terms are retried and explicitly reported. Live OEIS pages are never substituted.

## Planned execution

Start **Tuesday, November 10, 2026**, in America/New_York. One flexible morning run per day, approximately 8am. First day: a 100-entry checkpoint, then up to 1,000 additional entries. Second day: target 10,000 attempts. Thereafter: target 20,000 attempts per day, with 1,000-entry checkpoints. A 40-minute task budget limits resource use; actual throughput and source failures determine the completion date. The 3–4-week estimate is a target, not a guarantee. An activation receipt in `activation.json` records actual automation creation when successful.

No production entries were processed during setup. The existing first-five regression was reproduced from the pinned supporting files, and 23 unit tests passed. `preflight.json` retains the checks. The existing analytic-continuation automation is untouched.

## Source limits and coverage

Four download workers, 20 objects per LFS metadata request, 30-second HTTP timeouts and an 8 MiB per-object limit bound acquisition. Oversized objects use available pinned main-entry terms with explicit `source_resource_limit` status; no missing window is called a mathematical gap. Failed acquisitions stay in a retry queue. After three actual failures, available pinned main terms are retained with explicit `source_failed` status. Deadline deferrals do not consume retries. Withdrawn entries receive status records and are excluded from fit-histogram denominators. Short or unrepresentable sequences and zero-energy targets remain explicit.

The source archive/cache are rebuildable temporary inputs, not per-series deliverables. The immutable export commit and supporting-file hashes permit recovery if scratch storage disappears. Only source prefixes needed for fitting are cached after verified downloads. All sequence content is attributed to the OEIS Foundation under CC BY-SA 4.0; no public posting is authorized.

## Resume and publish

Always read the latest **committed** `runs/v1/state.json` from `work/initial-survey-test` in `lukassaul/oeis-fitting-survey`; never trust a remembered cursor or an old local file. Hydrate pinned source modules and the accession frame, verify the frozen code/plan hashes, then prepare a checkpoint:

```bash
PYTHONPATH=src python -m oeis_fp.batch prepare --root . --cache .cache/oeis-v1 --count 1000 --seconds 600
```

Use an allowed writable workspace cache path; the example cache directory is illustrative. The runner refuses to start before the frozen first date. It emits immutable shard files, an audit ledger, `prepared-state.json` and `prepared-bundle.json`. It **does not advance `state.json`**.

Publish each bundle atomically through GitHub: create blobs/tree/commit for the shard files and the prepared state under `runs/v1/state.json`, parented on the current branch head; update the branch using its expected-head lease. Before publication, check that the latest committed state's canonical SHA256 still equals the bundle's `base_state_sha256`. Rehydrate/discard stale work on a mismatch. Do not force an update, and do not advance state after a failed save. Verify the saved cursor and shard checksum, then copy the committed state locally and prepare the next checkpoint. Commit each checkpoint, not an entire day's output only at the end.

The coverage invariant is `emitted_records + len(retry_queue) == cursor`. Remaining work is `frame_count - emitted_records`, which includes both not-yet-attempted and retry accessions. Daily quota counts acquisition attempts, including retries. Histograms keep explicit denominators, missing errors, tie masks, source statuses, available-window counts and log-depth counts. The first 100 entries are a throughput/error gate: stop early on substantial retrieval failures. Every seventh day add a fuller coverage/histogram review to the normal concise progress report.

At completion, report processed records, withdrawn cases, usable coverage per window, resource-limited/source-failed cases and remaining scientific qualifications; do not equate low fit error with importance or empty bins with established mathematical gaps. Pause only this fitting task after final persistence. Never modify the analytic-continuation survey or other automations.
