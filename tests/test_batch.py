import hashlib
import json
from pathlib import Path
import shutil
import sqlite3
import tempfile

import numpy as np

from oeis_fp.batch import freeze, prepare, verify, daily_limit
from oeis_fp.compact import read_catalog
from oeis_fp.corpus import parse_entry, parse_bfile, resolve_sources


def make_cache(path):
    path.mkdir(parents=True)
    con = sqlite3.connect(path/'source.sqlite')
    con.executescript('CREATE TABLE entries(id INTEGER PRIMARY KEY, offset INTEGER, terms TEXT, keywords TEXT, error TEXT); CREATE TABLE bfiles(id INTEGER PRIMARY KEY, oid TEXT, size INTEGER); CREATE TABLE resolved(id INTEGER PRIMARY KEY, offset INTEGER, terms TEXT, status TEXT); CREATE TABLE metadata(key TEXT PRIMARY KEY,value TEXT);')
    for i in range(1,6):
        con.execute('INSERT INTO entries VALUES(?,?,?,?,?)', (i, 0, json.dumps(['1','2']*64), 'dead' if i == 5 else 'nonn', None))
    con.executemany('INSERT INTO metadata VALUES(?,?)', [('commit','a'*40),('archive_sha256','b'*64),('export_time','test snapshot')])
    con.commit();con.close()


def test_pinned_source_parsing():
    offset, terms, keywords, error = parse_entry(b'%S A000001 3,4,\n%T A000001 5,6\n%O A000001 -2,1\n%K A000001 sign\n', 'A000001')
    assert (offset, terms, keywords, error) == (-2, ['3','4','5','6'], 'sign', None)
    assert parse_bfile(b'# header\n-2 3\n-1 4\n0 5\n') == (-2, ['3','4','5'])
    for raw in (b'0 1\n2 3\n', b'0 x\n', b''):
        try:
            parse_bfile(raw)
        except ValueError:
            pass
        else:
            raise AssertionError('Invalid b-file accepted')


def test_freeze_guards_and_daily_ramp():
    with tempfile.TemporaryDirectory() as d:
        root, cache = Path(d)/'root', Path(d)/'cache'
        make_cache(cache)
        plan, state = freeze(root, cache, 'a'*40, 'b'*64, '2026-11-10')
        assert (plan['frame_count'], plan['withdrawn_entries']) == (5,1)
        assert list(verify(root, plan, state)) == [1,2,3,4,5]
        assert [daily_limit(plan, day) for day in ('2026-11-10','2026-11-11','2026-11-12')] == [1100,10000,20000]
        for operation in (lambda: daily_limit(plan,'2026-11-09'), lambda: freeze(root,cache,'a'*40,'b'*64,'2026-11-10')):
            try:
                operation()
            except ValueError:
                pass
            else:
                raise AssertionError('Freeze/start-date guard bypassed')
        changed = dict(plan);changed['first_chunk']=101
        try:
            verify(root,changed,state)
        except ValueError:
            pass
        else:
            raise AssertionError('Plan tampering accepted')


def test_checkpoint_retries_and_no_advance_before_publish():
    with tempfile.TemporaryDirectory() as d:
        root, cache = Path(d)/'root', Path(d)/'cache'
        make_cache(cache)
        plan, initial = freeze(root,cache,'a'*40,'b'*64,'2026-11-10')
        original = (root/'runs/v1/state.json').read_bytes()
        def resolver(database, ids, limits, deadline):
            source, retry, audit = {}, {}, {}
            for seq in ids:
                if seq == 2:
                    retry[seq] = 'injected temporary failure'
                else:
                    source[seq]={'sequence_id':f'A{seq:06d}','first_index':0,'terms':[] if seq==5 else ['1','2']*64}
                    audit[seq]='withdrawn' if seq==5 else 'main_complete'
            return source,retry,audit
        bundle=prepare(root,cache,day='2026-11-10',resolver=resolver)
        assert (root/'runs/v1/state.json').read_bytes() == original
        assert bundle['emitted_records']==4 and bundle['retry_queue']==1
        for _ in range(2):
            shutil.copyfile(root/'runs/v1/prepared-state.json', root/'runs/v1/state.json')
            bundle=prepare(root,cache,day='2026-11-10',resolver=resolver)
        assert bundle['status']=='complete' and bundle['emitted_records']==5 and bundle['retry_queue']==0
        final=json.loads((root/'runs/v1/prepared-state.json').read_text())
        assert final['aggregates']['withdrawn']==1
        assert final['aggregates']['denominator_excluding_withdrawn']==4
        assert final['aggregates']['source_statuses']['source_failed']==1
        assert final['daily']['attempted']==7
        assert len(final['shards'])==3


def test_resource_limits_and_withdrawn_no_network():
    with tempfile.TemporaryDirectory() as d:
        cache=Path(d)/'cache';make_cache(cache)
        con=sqlite3.connect(cache/'source.sqlite')
        con.execute('UPDATE entries SET terms=? WHERE id=1', (json.dumps(['1','2']*4),))
        con.execute('INSERT INTO bfiles VALUES(?,?,?)', (1,'c'*64,1000))
        con.commit();con.close()
        sources,retry,audit=resolve_sources(cache/'source.sqlite',[1,5],{'max_bfile_bytes':100,'http_timeout_seconds':1,'parallel_downloads':1,'lfs_batch_size':2})
        assert not retry and audit=={1:'source_resource_limit',5:'withdrawn'}
        assert len(sources[1]['terms'])==8 and sources[5]['terms']==[]

def test_lfs_checksum_and_offset_guards():
    import io
    from unittest.mock import patch
    from oeis_fp.corpus import LFS_URL
    with tempfile.TemporaryDirectory() as d:
        cache=Path(d)/'cache';make_cache(cache)
        raw=b'0 1\n1 2\n2 1\n3 2\n4 1\n5 2\n6 1\n7 2\n'
        oid=hashlib.sha256(raw).hexdigest()
        con=sqlite3.connect(cache/'source.sqlite')
        con.execute('UPDATE entries SET terms=? WHERE id=1',(json.dumps(['1','2']*4),))
        con.execute('INSERT INTO bfiles VALUES(?,?,?)',(1,oid,len(raw)));con.commit();con.close()
        limits={'max_bfile_bytes':1000,'http_timeout_seconds':1,'parallel_downloads':1,'lfs_batch_size':20}
        def reply(url, **kw):
            return io.BytesIO(json.dumps({'objects':[{'oid':oid,'actions':{'download':{'href':'https://test.invalid/object'}}}]}).encode() if url==LFS_URL else raw)
        def corrupt(url, **kw):
            return reply(url,**kw) if url==LFS_URL else io.BytesIO(b'x'*len(raw))
        with patch('oeis_fp.corpus.request',side_effect=corrupt):
            sources,retry,_=resolve_sources(cache/'source.sqlite',[1],limits)
        assert not sources and 'checksum' in retry[1]
        con=sqlite3.connect(cache/'source.sqlite');con.execute('UPDATE entries SET offset=1 WHERE id=1');con.commit();con.close()
        with patch('oeis_fp.corpus.request',side_effect=reply):
            sources,retry,_=resolve_sources(cache/'source.sqlite',[1],limits)
        assert not sources and 'starting-index conflict' in retry[1]
        con=sqlite3.connect(cache/'source.sqlite');con.execute('UPDATE entries SET offset=0 WHERE id=1');con.commit();con.close()
        with patch('oeis_fp.corpus.request',side_effect=reply):
            sources,retry,audit=resolve_sources(cache/'source.sqlite',[1],limits)
        assert not retry and audit[1]=='bfile_verified' and len(sources[1]['terms'])==8
