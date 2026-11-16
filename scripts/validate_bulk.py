"""Run offline regression checks and compare production paths on pinned sources."""
import argparse
import hashlib
import json
from pathlib import Path
import runpy
import sqlite3
import time
from unittest.mock import patch

from oeis_fp import bulk
from oeis_fp.compact import from_source
from oeis_fp.corpus import source_rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache', required=True)
    parser.add_argument('--output', default='reports/bulk-validation-2026-11-12.json')
    parser.add_argument('--sample', type=int, default=1000)
    args = parser.parse_args()
    tests = []
    for path in sorted(Path('tests').glob('test_*.py')):
        for name, fn in runpy.run_path(str(path)).items():
            if name.startswith('test_'):
                fn()
                tests.append(f'{path.name}:{name}')
    database = Path(args.cache)/'source.sqlite'
    with sqlite3.connect(database) as con:
        ids = [r[0] for r in con.execute('SELECT id FROM entries ORDER BY id LIMIT ?', (args.sample,))]
        enriched_ids = [r[0] for r in con.execute('SELECT id FROM resolved ORDER BY id LIMIT 300')]
    with patch('oeis_fp.corpus.request', side_effect=AssertionError('unexpected network')):
        started = time.perf_counter()
        main_terms, audit = bulk.main_sources(database, ids)
        source_seconds = time.perf_counter()-started
        sources = [main_terms[i] for i in ids]
        started = time.perf_counter()
        original = [from_source(s) for s in sources]
        original_seconds = time.perf_counter()-started
        bulk.projection.cache_clear()
        started = time.perf_counter()
        cached = [bulk.record(s) for s in sources]
        cached_seconds = time.perf_counter()-started
        assert all(a[0].tobytes() == b[0].tobytes() and a[1] == b[1]
                   for a, b in zip(original, cached))
        enriched = source_rows(database, enriched_ids)
        for seq in enriched_ids:
            r = enriched[seq]
            offset, terms, _ = r['resolved']
            s = {'sequence_id': f'A{seq:06d}', 'first_index': offset, 'terms': terms}
            a, ae = from_source(s)
            b, be = bulk.record(s)
            assert a.tobytes() == b.tobytes() and ae == be
    checksum = hashlib.sha256(b''.join(r[0].tobytes() for r in cached)).hexdigest()
    result = {'test_count': len(tests), 'tests': tests,
        'main_entry_sample_records': len(sources), 'additional_enriched_regression_records': len(enriched_ids),
        'compact_records_byte_identical': True, 'network_requests': 0,
        'main_source_read_seconds': source_seconds, 'uncached_fit_seconds': original_seconds,
        'cached_fit_seconds_including_initial_decompositions': cached_seconds,
        'fit_speedup': original_seconds/cached_seconds,
        'main_only_records_per_second': len(sources)/(source_seconds+cached_seconds),
        'record_payload_sha256': checksum,
        'main_only_available_windows': [sum(bool(int(r[0]['window_flags'][i]) & 1) for r in cached) for i in range(4)],
        'projection_cache': bulk.projection.cache_info()._asdict(),
        'qualification': 'Local offline sample; excludes cold archive reconstruction and GitHub persistence. This is validation, not new production progress.'}
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k != 'tests'}, indent=2))


if __name__ == '__main__':
    main()
