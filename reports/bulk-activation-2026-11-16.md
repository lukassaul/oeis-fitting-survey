# Bulk-only activation repair — November 16, 2026

The November 12 bulk-only implementation had remained in the workspace. The private work branch and paused automation still selected the enriched v1 runner, which requested supplementary b-files. This repair publishes the prepared implementation and frozen v2 plan, initializes a separate production checkpoint, and replaces the stale automation instructions with the bulk-only execution path.

## Verified source and computation

The existing 208,757,284-byte bulk archive matches frozen SHA256 `d7ddc6060e34f9fe9375a1b77ab8794559e5df4f8bb255c57faa067caa55b532`. Its parsed source database has 401,133 entries, matching snapshot metadata, and passes SQLite quick_check. There is no need for another source upload.

All 28 offline checks pass. Cached and original computations produce byte-identical compact records on 1,000 main-entry inputs and 300 enriched regression inputs. The enriched inputs are regression fixtures only; v2 never reads their supplementary terms. See [fresh validation](bulk-validation-2026-11-16.json).

## First production checkpoint

The first 1,000 frozen accessions were prepared in 0.9713 seconds, including source-frame validation, fitting, shard writes and readback. The source request function was patched to raise on any call throughout preparation; it was called zero times. This timing excludes GitHub publication and initial cache construction.

The checkpoint contains 1,000 compact records, including 5 withdrawn entries. Available windows among the 995 nonwithdrawn entries are 921 at 8 terms, 412 at 32, 108 at 64, and 1 at 128. Availability is distinct from usable ranking. The binary shard is 308,080 bytes. There are no acquisition retries; 400,133 accessions remain in this separate main-only census. The runner leaves committed state untouched until shard and prepared state are atomically published and verified.

## Scheduled execution

Resume the existing fitting automation with its existing daily morning schedule, 20,000-entry cap, and 40-minute total allowance. Pin the new published implementation commit and frozen plan hash `b160eb41033df882835833713d671ffef6f2fb09ed1462ca1ee8d82ebb90f456`. Use `python -m oeis_fp.bulk prepare`, `runs/v2/state.json`, and the main-entry source policy. Explicitly prohibit fallback to `oeis_fp.batch prepare`, v1 retries, OEIS LFS requests, supplementary downloads, and use of enriched cached terms. A cold cache may require one verified pinned bulk archive download; it must not trigger per-accession acquisition.

V1's 2,439 records and pending retries remain historical and are not added to v2 counts. No analytic-continuation work or schedule changes are part of this repair. Missing long windows remain missing; changing source coverage does not establish fitting deficits or mathematical gaps.
