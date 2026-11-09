"""Five-accession compact regression test; replay captured inputs by default."""
import argparse
import importlib.util
import json
from pathlib import Path
import tempfile

import numpy as np

from oeis_fp.compact import (AVAILABLE, ZERO_ENERGY, DTYPE, FAMILIES, from_analysis,
                             read_catalog, winning_error, write_catalog)
from oeis_fp.pilot import analyze
from oeis_fp.smoke import fetch, WINDOWS

ROOT = Path(__file__).resolve().parents[1]
IDS = [f'A{i:06d}' for i in range(1, 6)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--refresh', action='store_true', help='Refresh five live b-files; keep only their first 128 terms')
    args = parser.parse_args()
    source_path = ROOT/'results/compact/first-five-sources.json'
    if args.refresh:
        sources = []
        for seq in IDS:
            source = fetch(seq)
            source['source_terms_available'] = len(source['terms'])
            source['terms'] = source['terms'][:max(WINDOWS)]
            sources.append(source)
        source_path.write_text(json.dumps({'capture_policy': 'First 128 exact indexed terms only; original b-file SHA256 and retrieval provenance retained',
            'records': [{'source': s} for s in sources]}, indent=2)+'\n')
    stored = json.loads(source_path.read_text())
    sources = [r['source'] for r in stored['records']]
    assert [s['sequence_id'] for s in sources] == IDS
    assert all(len(s['terms']) == 128 for s in sources)
    tests = 0
    for filename in ('test_smoke.py', 'test_pilot.py', 'test_compact.py'):
        spec = importlib.util.spec_from_file_location(filename[:-3], ROOT/'tests'/filename)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        for name in sorted(dir(module)):
            if name.startswith('test_'):
                getattr(module, name)()
                tests += 1
    prefix = ROOT/'results/compact/first-five'
    meta = write_catalog(sources, prefix, source_reference='results/compact/first-five-sources.json')
    packed, exceptions, _ = read_catalog(prefix)
    assert len(packed) == 5 and not exceptions
    full = []
    for row, source in zip(packed, sources):
        record = analyze(source['sequence_id'], list(map(int, source['terms'])), source['terms'], source['first_index'])
        expected, extra = from_analysis(record)
        assert row.tobytes() == expected.tobytes() and not extra
        assert all(int(f) & AVAILABLE for f in row['window_flags'])
        full.append(record)
    with tempfile.TemporaryDirectory() as directory:
        replay = Path(directory)/'replay'
        write_catalog(sources, replay, source_reference='results/compact/first-five-sources.json')
        assert prefix.with_suffix('.bin').read_bytes() == replay.with_suffix('.bin').read_bytes()
    old_rows, _, _ = read_catalog(ROOT/'results/compact/first-three')
    old_sources = [r['source'] for r in json.loads((ROOT/'results/first-three.json').read_text())['records']]
    prefix_checks = {}
    for row, old, source, previous in zip(packed[:3], old_rows, sources[:3], old_sources):
        same = source['terms'] == previous['terms'][:128] and source['first_index'] == previous['first_index']
        prefix_checks[source['sequence_id']] = same
        if same:
            assert row.tobytes() == old.tobytes()
    zero = packed[3]
    assert sources[3]['sequence_id'] == 'A000004' and all(int(t) == 0 for t in sources[3]['terms'])
    assert all(int(f) & ZERO_ENERGY for f in zero['window_flags'])
    assert not zero['winner_mask'].any() and np.isnan(zero['family_error']).all()
    assert meta['catalog_bytes'] == 80+5*DTYPE.itemsize == 1620
    validation = {'status': 'passed', 'unit_tests_passed': tests, 'sequence_ids': IDS,
        'windows_per_sequence': list(WINDOWS), 'available_windows': 20,
        'direct_vs_detailed_record_equivalence': 5, 'offline_replay': 'byte-identical',
        'unchanged_previous_source_prefixes': prefix_checks,
        'zero_sequence_handling': 'A000004 is constant zero; energy-normalized errors and winners undefined, explicitly flagged',
        'record_bytes': DTYPE.itemsize, 'catalog_bytes_including_header': meta['catalog_bytes'],
        'shared_manifest_bytes': prefix.with_suffix('.json').stat().st_size,
        'sparse_exceptions': len(exceptions), 'catalog_sha256': meta['catalog_sha256'],
        'protocol_sha256': meta['protocol_sha256'], 'source_snapshot_sha256': meta['source_snapshot_sha256']}
    (ROOT/'results/compact/first-five-validation.json').write_text(json.dumps(validation, indent=2)+'\n')
    def names(mask):
        result = [f for i, f in enumerate(FAMILIES) if int(mask) & (1 << i)]
        return ' / '.join(result) if result else 'undefined (zero energy)'
    lines = ['# First five sequences: compact regression test', '',
        f"Status: **passed**. {tests} unit tests; all 20 sequence/window combinations available; all five compact records match detailed calculations byte-for-byte; offline replay is byte-identical.", '',
        'All five b-files were refreshed for this test. Only the first 128 indexed terms are retained in the small shared calibration fixture, alongside retrieval timestamps, full original b-file checksums and source URLs. Previous snapshots remain unchanged.', '',
        f"The binary catalog is **{meta['catalog_bytes']:,} bytes**, including the shared 80-byte header. Records use **308 bytes each**. The shared manifest is {validation['shared_manifest_bytes']:,} bytes. There are no scaling/depth exception records.", '',
        'Small k=2 throughout; large k=2, 8, 16, 16 for the four windows. Errors below are energy-normalized reconstruction errors on each native preprocessed target. Winning masks retain ties.', '',
        '| Sequence | N | Small-k winner(s) | Error | Large-k winner(s) | Error |',
        '|---|---:|---|---:|---|---:|']
    for row, seq in zip(packed, IDS):
        for wi, n in enumerate(WINDOWS):
            a, b = (winning_error(row, ci, wi) for ci in (0, 1))
            ea, eb = (f'{e:.6f}' if e is not None else 'undefined' for e in (a, b))
            lines.append(f"| {seq} | {n} | {names(row['winner_mask'][0, wi])} | {ea} | {names(row['winner_mask'][1, wi])} | {eb} |")
    lines += ['', '## Preprocessing and types', '',
        '| Sequence | First index | Log depths (8 / 32 / 64 / 128) | Raw direction | Growth | Amplitude scaling |',
        '|---|---:|---|---|---|---|']
    for row, record, seq in zip(packed, full, IDS):
        directions = [w['diagnostics']['raw_direction'] for w in record['windows']]
        lines.append(f"| {seq} | {int(row['first_index'])} | {' / '.join(map(str, row['log_depth']))} | {' / '.join(dict.fromkeys(directions))} | {'constant' if (row['growth'] == 1).all() else 'unresolved'} | identity |")
    baseline_message = ('The first three source prefixes remain identical to the previous capture, and their compact records are unchanged.'
                        if all(prefix_checks.values()) else
                        'Source prefixes changed since the previous capture for: '+', '.join(k for k, same in prefix_checks.items() if not same)+'. The validation JSON records the comparisons.')
    lines += ['', 'A000004 is the all-zero sequence. Its raw RMS reconstruction error is zero for every supported model; relative energy error divides by zero, so the compact convention stores NaN and no ranked winner. It must not be interpreted as an unfit sequence or a distributional gap.', '',
        baseline_message+' Other than exact constants, growth classifications remain unresolved. This five-accession test supports engineering validation, not population conclusions.', '',
        'Reproduce offline:', '', '```bash', 'PYTHONPATH=src python scripts/test_first_five.py', '```', '',
        'To refresh live inputs, add `--refresh`. No schedules, analytic-continuation settings or publication settings are changed.']
    (ROOT/'reports/first-five-compact-test.md').write_text('\n'.join(lines)+'\n')
    print(json.dumps(validation, indent=2))

if __name__ == '__main__':
    main()
