# Compact survey records

The production format saves **308 bytes per sequence**, plus one 80-byte file header and one shared JSON manifest. It records only native preprocessing, small k=2 and large k=min(16, floor(N/4)), for N=8, 32, 64 and 128. At 400,000 sequences that is **123,200,080 bytes (123.2 MB)** before the manifest and rare exceptions. This replaces the verbose production layout; existing detailed pilot artifacts remain historical calibration fixtures.

## Record layout

All multibyte numbers are little-endian. Arrays use criterion, window, basis order where applicable. Criterion 0 is small k and criterion 1 is large k.

| Fields | Bytes |
|---|---:|
| Numeric OEIS ID and signed starting index | 8 |
| Tied winner masks, two criteria by four windows | 8 |
| Direction and growth codes, four windows | 8 |
| Log depth and scaling codes, four windows | 8 |
| Window availability and numerical flags | 4 |
| Two-bit quality codes for every selected family fit | 16 |
| All seven family errors, two criteria by four windows, float32 | 224 |
| Winner margins, two criteria by four windows, float32 | 32 |
| **Total** | **308** |

The complete field offsets, codes and formulas are in [the machine-readable format](../protocol/compact.json). Basis IDs follow the existing basis ordering: 1 Chebyshev, 2 real Fourier, 3 DCT-II, 4 Walsh, 5 Haar, 6 Hermite, 7 cubic spline. A winner mask uses bit (ID-1); zero means no eligible winner. Multiple bits preserve ties.

Winner errors are recovered from the family-error vector using the stored mask. Do not recompute winners from the rounded float32 vector: two distinct float64 errors can round to the same value. Masks and margins are computed before quantization. The margin is runner-up minus best eligible error, zero when tied, and NaN when fewer than two eligible families exist. Unsupported, excluded and undefined fits remain distinguishable through quality codes; window flags distinguish missing data, zero-energy targets and numerical failures.

Direction codes describe the raw window. Growth code 0 means unresolved and code 1 means an exact constant; exponential and other growth labels await calibration. The format does not pretend those classifications already exist.

## Preprocessing and provenance

Log depth is stored directly through 254. Code 255 refers to a sparse exception row with the actual uint32 depth. This storage escape does not limit the preprocessing loop. Scaling code 0 is the identity; code 1 uses an exception row containing float64 offset and multiplier. The convention is y=(log-transformed target + offset)*multiplier. No terms are shifted or dropped by the current preprocessing algorithm, and current amplitude scaling is the identity. Coordinate formulas are global protocol settings.

Each exception row is 25 bytes: sequence ID, window index, full log depth, offset and multiplier. There is no exception file when none are needed.

The shared manifest retains the protocol hash, hashes of the compiler/solver/preprocessor implementations, a hash of the exact source prefixes actually consumed, a source-reference location and catalog checksum. The source fingerprint covers IDs, starting indices and up to 128 exact integer strings, in catalog order. A hash verifies source identity; it cannot reconstruct the original terms. Calibration inputs remain in the existing captured source fixture; a future corpus run must name its immutable source snapshot.

## Run and read

```bash
PYTHONPATH=src python -m oeis_fp.compact --input results/first-three.json --output results/compact/first-three
PYTHONPATH=src python scripts/finish_pilot.py
```

The first command is the fast production path. It computes only the selected budgets, reusing the k=2 calculation where the two criteria coincide at N=8. For a complete sequence this is 45 supported native fits, with spline unsupported budgets flagged. No intermediate-budget fits, controlled-mode records, perturbation records, coefficients or repeated curves are archived by this path.

The second command runs the complete calibration suite in memory, compares the compact output against detailed results, and writes compact production records plus shared validation/histogram reports. Add `--keep-detailed` only to regenerate the historical verbose fixtures.

```python
from oeis_fp.compact import read_catalog, winning_error
rows, exceptions, manifest = read_catalog('results/compact/first-three')
for row in rows:
    print(int(row['sequence_id']), winning_error(row, criterion=0, window=0))
```

The reader checks the schema, size, protocol and data checksums. Exact byte round trips, float32 precision, tie retention, missing/zero targets, solver failure isolation, large integers, depth/scaling exceptions and corruption detection are covered by tests. All three OEIS and 18 synthetic records are compared byte-for-byte against the corresponding detailed calculations.
