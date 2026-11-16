import json
from pathlib import Path
import shutil
import sqlite3
import tempfile
from unittest.mock import patch

import numpy as np

from oeis_fp import batch, bulk
from oeis_fp.compact import AVAILABLE, canonical, from_source, read_catalog, write_catalog


def setup(root, cache):
    cache.mkdir(parents=True)
    with sqlite3.connect(cache/'source.sqlite') as con:
        con.executescript('CREATE TABLE entries(id INTEGER PRIMARY KEY, offset INTEGER, terms TEXT, keywords TEXT, error TEXT); CREATE TABLE bfiles(id INTEGER PRIMARY KEY, oid TEXT, size INTEGER); CREATE TABLE resolved(id INTEGER PRIMARY KEY, offset INTEGER, terms TEXT, status TEXT); CREATE TABLE metadata(key TEXT PRIMARY KEY,value TEXT);')
        rows = [(1, -2, json.dumps(['1','2']*4), 'nonn', None),
                (2, 0, json.dumps(['0']*128), 'nonn', None),
                (3, 0, json.dumps(['3']*128), 'dead', None),
                (4, None, json.dumps(['2']*128), 'nonn', 'missing_offset'),
                (5, 0, json.dumps(['1']*7), 'nonn', None)]
        con.executemany('INSERT INTO entries VALUES(?,?,?,?,?)', rows)
        con.execute('INSERT INTO resolved VALUES(?,?,?,?)',
                    (1, -2, json.dumps(['1','2']*64), 'bfile_verified'))
        con.execute('INSERT INTO bfiles VALUES(?,?,?)', (1, 'c'*64, 1024))
        con.executemany('INSERT INTO metadata VALUES(?,?)',
            [('commit','a'*40), ('archive_sha256','b'*64), ('export_time','test')])
    batch.freeze(root, cache, 'a'*40, 'b'*64, '2026-11-10')
    return bulk.freeze(root, '2026-11-13')


def test_cached_projection_records_and_reuse():
    rng = np.random.default_rng(12345)
    tracks = [list(range(1,129)), [0]*128, [1]*128, [3,4]*64,
              [10**300]*128, [-10**300,10**300]*64]
    tracks += [rng.integers(-1000,1000,size=128).tolist() for _ in range(12)]
    bulk.projection.cache_clear()
    real_svd = np.linalg.svd
    with patch('numpy.linalg.svd', wraps=real_svd) as svd:
        first = {'sequence_id': 'A000001', 'first_index': 0, 'terms': tracks[0]}
        bulk.record(first)
        assert svd.call_count == 45
        for values in tracks:
            bulk.record({**first, 'terms': values})
        assert svd.call_count == 45
    for i, values in enumerate(tracks):
        source = {'sequence_id': f'A{i+1:06d}', 'first_index': -2, 'terms': values}
        fast, extras = bulk.record(source)
        old, old_extras = from_source(source)
        assert fast.tobytes() == old.tobytes() and extras == old_extras
    assert bulk.projection.cache_info().misses == 49
    assert not bulk.projection(128,'chebyshev',16)[0].flags.writeable


def test_main_only_ignores_enrichment_and_network():
    with tempfile.TemporaryDirectory() as d:
        root, cache = Path(d)/'root', Path(d)/'cache'
        setup(root, cache)
        with patch('oeis_fp.corpus.request', side_effect=AssertionError('network forbidden')):
            sources, audit = bulk.main_sources(cache/'source.sqlite', [1,2,3,4,5])
        assert len(sources[1]['terms']) == 8 and sources[1]['first_index'] == -2
        assert audit == {1:'main_short',2:'main_complete',3:'withdrawn',
                         4:'invalid_or_out_of_range_offset',5:'main_short'}
        assert not sources[3]['terms'] and not sources[4]['terms']
        row, _ = bulk.record(sources[1])
        assert list(row['window_flags'] & AVAILABLE) == [AVAILABLE,0,0,0]


def test_bulk_checkpoint_replay_and_resume():
    with tempfile.TemporaryDirectory() as d:
        root, cache = Path(d)/'root', Path(d)/'cache'
        plan, initial = setup(root, cache)
        committed = root/'runs/v2/state.json'
        old = committed.read_bytes()
        with patch('oeis_fp.corpus.request', side_effect=AssertionError('network forbidden')):
            a = bulk.prepare(root, cache, count=2, day='2026-11-13')
        assert committed.read_bytes() == old
        assert a['records_added'] == 2
        first = (root/'runs/v2/shards/000000.bin').read_bytes()
        b = bulk.prepare(root, cache, count=2, day='2026-11-13')
        assert first == (root/'runs/v2/shards/000000.bin').read_bytes()
        assert a['base_state_sha256'] == b['base_state_sha256']
        import hashlib
        assert a['base_state_sha256'] == hashlib.sha256(canonical(initial)).hexdigest()
        shutil.copyfile(root/'runs/v2/prepared-state.json', committed)
        c = bulk.prepare(root, cache, count=3, day='2026-11-13')
        assert c['status'] == 'complete' and c['emitted_records'] == 5
        final = json.loads((root/'runs/v2/prepared-state.json').read_text())
        assert final['aggregates']['withdrawn'] == 1
        assert final['aggregates']['denominator_excluding_withdrawn'] == 4
        assert final['aggregates']['available_windows'] == [2,1,1,1]
        assert final['cursor'] == final['emitted_records'] == 5 and not final['retry_queue']
        assert final['daily']['attempted'] == 5
        assert (root/'runs/v1/state.json').read_bytes() != committed.read_bytes()


def test_deadline_advances_only_completed_prefix():
    with tempfile.TemporaryDirectory() as d:
        root, cache = Path(d)/'root', Path(d)/'cache'
        setup(root, cache)
        clock = [0.0]
        original = bulk.record
        def slow(source):
            result = original(source)
            clock[0] += 1
            return result
        with patch('oeis_fp.bulk.time.monotonic', side_effect=lambda:clock[0]), patch('oeis_fp.bulk.record', side_effect=slow):
            bundle = bulk.prepare(root, cache, count=5, seconds=1.5, day='2026-11-13')
        assert bundle['records_added'] == 2 and bundle['checkpoint_deadline_reached']
        state = json.loads((root/'runs/v2/prepared-state.json').read_text())
        assert state['cursor'] == 2 and state['emitted_records'] == 2
        rows, _, _ = read_catalog(root/'runs/v2/shards/000000')
        assert list(rows['sequence_id']) == [1,2]


def test_bulk_freeze_quota_and_guards():
    with tempfile.TemporaryDirectory() as d:
        root, cache = Path(d)/'root', Path(d)/'cache'
        plan, state = setup(root, cache)
        assert list(bulk.verify(root, plan, state)) == [1,2,3,4,5]
        for operation in (lambda: bulk.freeze(root,'2026-11-13'),
                          lambda: bulk.prepare(root,cache,day='2026-11-12'),
                          lambda: bulk.verify(root,{**plan,'source_mode':'LFS'},state),
                          lambda: bulk.verify(root,{**plan,'checkpoint_size':2},state),
                          lambda: bulk.prepare(root,cache,count=0,day='2026-11-13')):
            try:
                operation()
            except ValueError:
                pass
            else:
                raise AssertionError('Frozen bulk guard bypassed')
        state['daily'] = {'date':'2026-11-13','attempted':20000}
        batch.save(root/'runs/v2/state.json',state)
        assert not bulk.prepare(root,cache,day='2026-11-13')['prepared']
