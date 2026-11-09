# First five sequences: compact regression test

Status: **passed**. 18 unit tests; all 20 sequence/window combinations available; all five compact records match detailed calculations byte-for-byte; offline replay is byte-identical.

All five b-files were refreshed for this test. Only the first 128 indexed terms are retained in the small shared calibration fixture, alongside retrieval timestamps, full original b-file checksums and source URLs. Previous snapshots remain unchanged.

The binary catalog is **1,620 bytes**, including the shared 80-byte header. Records use **308 bytes each**. The shared manifest is 6,201 bytes. There are no scaling/depth exception records.

Small k=2 throughout; large k=2, 8, 16, 16 for the four windows. Errors below are energy-normalized reconstruction errors on each native preprocessed target. Winning masks retain ties.

| Sequence | N | Small-k winner(s) | Error | Large-k winner(s) | Error |
|---|---:|---|---:|---|---:|
| A000001 | 8 | hermite | 0.312309 | hermite | 0.312309 |
| A000001 | 32 | walsh / haar | 0.707600 | walsh / haar | 0.651645 |
| A000001 | 64 | walsh / haar | 0.857583 | real_fourier | 0.791080 |
| A000001 | 128 | walsh / haar | 0.944369 | real_fourier | 0.905741 |
| A000002 | 8 | real_fourier | 0.684653 | real_fourier | 0.684653 |
| A000002 | 32 | hermite | 0.722345 | dct2 | 0.691752 |
| A000002 | 64 | walsh / haar | 0.705724 | chebyshev | 0.658078 |
| A000002 | 128 | real_fourier | 0.706847 | walsh / haar | 0.698771 |
| A000003 | 8 | walsh / haar | 0.500000 | walsh / haar | 0.500000 |
| A000003 | 32 | hermite | 0.320756 | walsh / haar | 0.280998 |
| A000003 | 64 | hermite | 0.261842 | walsh / haar | 0.227901 |
| A000003 | 128 | hermite | 0.225371 | walsh / haar | 0.199592 |
| A000004 | 8 | undefined (zero energy) | undefined | undefined (zero energy) | undefined |
| A000004 | 32 | undefined (zero energy) | undefined | undefined (zero energy) | undefined |
| A000004 | 64 | undefined (zero energy) | undefined | undefined (zero energy) | undefined |
| A000004 | 128 | undefined (zero energy) | undefined | undefined (zero energy) | undefined |
| A000005 | 8 | chebyshev | 0.313280 | chebyshev | 0.313280 |
| A000005 | 32 | hermite | 0.345132 | chebyshev | 0.320118 |
| A000005 | 64 | chebyshev | 0.347139 | chebyshev | 0.325286 |
| A000005 | 128 | chebyshev | 0.351494 | chebyshev | 0.339603 |

## Preprocessing and types

| Sequence | First index | Log depths (8 / 32 / 64 / 128) | Raw direction | Growth | Amplitude scaling |
|---|---:|---|---|---|---|
| A000001 | 0 | 0 / 0 / 0 / 0 | mixed | unresolved | identity |
| A000002 | 1 | 1 / 1 / 1 / 1 | mixed | unresolved | identity |
| A000003 | 1 | 1 / 1 / 1 / 1 | mixed | unresolved | identity |
| A000004 | 0 | 0 / 0 / 0 / 0 | constant | constant | identity |
| A000005 | 1 | 1 / 1 / 1 / 1 | mixed | unresolved | identity |

A000004 is the all-zero sequence. Its raw RMS reconstruction error is zero for every supported model; relative energy error divides by zero, so the compact convention stores NaN and no ranked winner. It must not be interpreted as an unfit sequence or a distributional gap.

The first three source prefixes remain identical to the previous capture, and their compact records are unchanged. Other than exact constants, growth classifications remain unresolved. This five-accession test supports engineering validation, not population conclusions.

Reproduce offline:

```bash
PYTHONPATH=src python scripts/test_first_five.py
```

To refresh live inputs, add `--refresh`. No schedules, analytic-continuation settings or publication settings are changed.
