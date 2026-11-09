"""Frozen, checkpointed corpus batches; publication of prepared bundles is external."""
import argparse
from collections import Counter
from datetime import date, datetime
import gzip
import hashlib
import json
from pathlib import Path
import sqlite3
import time
from zoneinfo import ZoneInfo

import numpy as np

from .compact import SPEC, AVAILABLE, canonical, read_catalog, winning_error, write_catalog
from .corpus import ensure_cache, frame_ids, resolve_sources, source_rows
from .pilot import ERROR_EDGES

MODULES = ('compact.py', 'pilot.py', 'smoke.py', 'corpus.py', 'batch.py')


def save(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix+'.tmp')
    temp.write_text(json.dumps(obj, indent=2, allow_nan=False)+'\n')
    temp.replace(path)


def module_hashes():
    return {name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() for name in MODULES}


def initial_aggregates():
    return {'denominator_excluding_withdrawn': 0, 'withdrawn': 0,
        'available_windows': [0]*4,
        'winner_masks': [[{} for _ in range(4)] for _ in range(2)],
        'error_counts': [[[0]*(len(ERROR_EDGES)-1) for _ in range(4)] for _ in range(2)],
        'undefined_errors': [[0]*4 for _ in range(2)],
        'log_depths': [{} for _ in range(4)], 'source_statuses': {}}


def add_aggregates(aggregate, rows, audit):
    for row in rows:
        seq = int(row['sequence_id'])
        status = audit[seq]
        aggregate['source_statuses'][status] = aggregate['source_statuses'].get(status, 0)+1
        if status == 'withdrawn':
            aggregate['withdrawn'] += 1
            continue
        aggregate['denominator_excluding_withdrawn'] += 1
        for wi in range(4):
            if int(row['window_flags'][wi]) & AVAILABLE:
                aggregate['available_windows'][wi] += 1
                depth = str(int(row['log_depth'][wi]))
                aggregate['log_depths'][wi][depth] = aggregate['log_depths'][wi].get(depth, 0)+1
            for ci in range(2):
                mask = str(int(row['winner_mask'][ci, wi]))
                a = aggregate['winner_masks'][ci][wi]
                a[mask] = a.get(mask, 0)+1
                error = winning_error(row, ci, wi)
                if error is None:
                    aggregate['undefined_errors'][ci][wi] += 1
                else:
                    for j, (left, right) in enumerate(zip(ERROR_EDGES, ERROR_EDGES[1:])):
                        if error >= left and (right is None or error < right):
                            aggregate['error_counts'][ci][wi][j] += 1
                            break
                    else:
                        raise ValueError('Invalid compact error')
    denominator = aggregate['denominator_excluding_withdrawn']
    for ci in range(2):
        for wi in range(4):
            assert sum(aggregate['error_counts'][ci][wi])+aggregate['undefined_errors'][ci][wi] == denominator
            assert sum(aggregate['winner_masks'][ci][wi].values()) == denominator


def freeze(root, cache, upstream, archive_sha, first_date):
    root = Path(root)
    folder = root/'runs/v1'
    if (folder/'frozen.json').exists():
        raise ValueError('Frozen run already exists; never silently replace it')
    source = {'upstream_commit': upstream, 'archive_sha256': archive_sha,
        'archive_url': f'https://codeload.github.com/oeis/oeisdata/tar.gz/{upstream}'}
    database = ensure_cache(cache, source)
    ids = np.asarray(frame_ids(database), dtype='<u4')
    frame = ids.tobytes()
    compressed = gzip.compress(frame, mtime=0)
    folder.mkdir(parents=True, exist_ok=True)
    (folder/'frame.u32.gz').write_bytes(compressed)
    con = sqlite3.connect(database)
    dead = con.execute("SELECT count(*) FROM entries WHERE ','||keywords||',' LIKE '%,dead,%'").fetchone()[0]
    export_time = con.execute("SELECT value FROM metadata WHERE key='export_time'").fetchone()[0]
    con.close()
    plan = {**source, 'run_id': 'oeis-fitting-v1', 'schema_version': 1,
        'frozen_at_utc': datetime.now(ZoneInfo('UTC')).isoformat(), 'upstream_export_time': export_time,
        'first_run_date': first_date, 'timezone': 'America/New_York',
        'frame_count': len(ids), 'withdrawn_entries': dead, 'fit_candidates': len(ids)-dead,
        'frame_file': 'runs/v1/frame.u32.gz', 'frame_sha256': hashlib.sha256(frame).hexdigest(),
        'frame_gzip_sha256': hashlib.sha256(compressed).hexdigest(),
        'protocol_sha256': hashlib.sha256(canonical(SPEC)).hexdigest(), 'implementation_sha256': module_hashes(),
        'daily_targets': [1100, 10000, 20000], 'first_chunk': 100, 'checkpoint_size': 1000,
        'task_runtime_budget_seconds': 2400,
        'source_limits': {'max_bfile_bytes': 8*1024*1024, 'http_timeout_seconds': 30,
                          'parallel_downloads': 4, 'lfs_batch_size': 20},
        'retry_limit': 3, 'retry_share_per_chunk': 100,
        'frame_policy': 'All positive accession IDs in the pinned export; withdrawn entries retained as status records and excluded from fit histograms.',
        'source_policy': 'Use pinned main-entry terms with offsets; if fewer than 128, acquire pinned LFS b-file, verify full object SHA256 and size, require compatible prefix and offset. Never substitute live pages.',
        'resource_policy': 'Objects exceeding 8 MiB use available pinned main terms and explicit source_resource_limit audit status. Missing windows are not mathematical gaps.',
        'failure_policy': 'Transient source errors remain in retry queue; after 3 actual attempts retain available pinned main terms with explicit source_failed status; no fabricated terms.',
        'storage': '308-byte records, shared manifests/histograms; temporary source cache is rebuildable from the immutable export.',
        'reporting': 'Short actual-progress report after each run; expanded coverage/histogram review every 7 days; no significance or mathematical-importance claims.',
        'no_changes_to': ['analytic-continuation survey', 'other existing schedules'],
        'license_attribution': 'OEIS Foundation Inc., oeis/oeisdata; CC BY-SA 4.0; no public posting authorized.'}
    save(folder/'frozen.json', plan)
    state = {'schema_version': 1, 'run_id': plan['run_id'], 'plan_sha256': hashlib.sha256(canonical(plan)).hexdigest(),
        'cursor': 0, 'emitted_records': 0, 'retry_queue': {}, 'checkpoint': 0,
        'daily': {'date': None, 'attempted': 0}, 'aggregates': initial_aggregates(),
        'shards': [], 'status': 'scheduled_not_started'}
    save(folder/'state.json', state)
    return plan, state


def verify(root, plan, state):
    if hashlib.sha256(canonical(plan)).hexdigest() != state['plan_sha256']:
        raise ValueError('Frozen plan/state mismatch')
    if hashlib.sha256(canonical(SPEC)).hexdigest() != plan['protocol_sha256'] or module_hashes() != plan['implementation_sha256']:
        raise ValueError('Frozen implementation/protocol changed; hydrate the pinned versions')
    data = (Path(root)/plan['frame_file']).read_bytes()
    if hashlib.sha256(data).hexdigest() != plan['frame_gzip_sha256']:
        raise ValueError('Frozen accession frame checksum mismatch')
    raw = gzip.decompress(data)
    if hashlib.sha256(raw).hexdigest() != plan['frame_sha256']:
        raise ValueError('Frozen accession frame changed')
    ids = np.frombuffer(raw, dtype='<u4')
    if len(ids) != plan['frame_count'] or len(np.unique(ids)) != len(ids):
        raise ValueError('Invalid frozen accession frame')
    if state['emitted_records']+len(state['retry_queue']) != state['cursor']:
        raise ValueError('Checkpoint coverage invariant failed')
    return ids


def daily_limit(plan, day):
    index = (date.fromisoformat(day)-date.fromisoformat(plan['first_run_date'])).days
    if index < 0:
        raise ValueError('Production run is scheduled to start tomorrow; do not start early')
    return plan['daily_targets'][min(index, 2)]


def selection(plan, state, count, day):
    quota = daily_limit(plan, day)
    used = state['daily']['attempted'] if state['daily']['date'] == day else 0
    limit = min(count, max(0, quota-used))
    if state['cursor'] == 0:
        limit = min(limit, plan['first_chunk'])
    retry_positions = sorted(map(int, state['retry_queue']))
    nretry = limit if state['cursor'] >= plan['frame_count'] else min(limit, plan['retry_share_per_chunk'])
    selected = retry_positions[:nretry]
    end = min(plan['frame_count'], state['cursor']+limit-len(selected))
    selected += list(range(state['cursor'], end))
    return selected, end


def prepare(root, cache, count=1000, seconds=600, day=None, resolver=resolve_sources):
    root = Path(root)
    plan = json.loads((root/'runs/v1/frozen.json').read_text())
    state = json.loads((root/'runs/v1/state.json').read_text())
    ids = verify(root, plan, state)
    day = day or datetime.now(ZoneInfo(plan['timezone'])).date().isoformat()
    positions, end = selection(plan, state, count, day)
    if not positions:
        return {'prepared': False, 'reason': 'daily_quota_reached_or_no_pending_accessions',
                'remaining': plan['frame_count']-state['emitted_records']}
    database = ensure_cache(cache, plan)
    if hashlib.sha256(np.asarray(frame_ids(database), dtype='<u4').tobytes()).hexdigest() != plan['frame_sha256']:
        raise ValueError('Cache accession list differs from frozen frame')
    seqs = [int(ids[i]) for i in positions]
    started = time.monotonic()
    sources, retry, audit = resolver(database, seqs, plan['source_limits'], started+seconds)
    previous_sha = hashlib.sha256(canonical(state)).hexdigest()
    details = []
    for pos, seq in zip(positions, seqs):
        prior = state['retry_queue'].pop(str(pos), {'attempts': 0})
        if seq not in retry:
            continue
        attempts = prior['attempts']+(retry[seq] != 'deadline_deferred')
        if attempts < plan['retry_limit']:
            state['retry_queue'][str(pos)] = {'attempts': attempts, 'reason': retry[seq]}
        else:
            fallback = source_rows(database, [seq])[seq]
            offset = fallback['offset']
            valid = offset is not None and -(2**31) <= offset < 2**31
            sources[seq] = {'sequence_id': f'A{seq:06d}', 'first_index': offset if valid else 0,
                            'terms': fallback['terms'] if valid else []}
            audit[seq] = 'source_failed'
            details.append({'sequence_id': seq, 'reason': retry[seq], 'attempts': attempts})
    ordered = [sources[s] for s in seqs if s in sources]
    checkpoint = state['checkpoint']
    relative = f'runs/v1/shards/{checkpoint:06d}'
    prefix = root/relative
    manifest = write_catalog(ordered, prefix, source_reference='pinned oeis/oeisdata '+plan['upstream_commit'])
    packed, _, _ = read_catalog(prefix)
    add_aggregates(state['aggregates'], packed, audit)
    state['cursor'] = end
    state['emitted_records'] += len(packed)
    state['checkpoint'] += 1
    state['daily'] = {'date': day, 'attempted': (state['daily']['attempted'] if state['daily']['date'] == day else 0)+len(positions)}
    state['status'] = 'complete' if end == plan['frame_count'] and not state['retry_queue'] else 'running'
    state['shards'].append({'prefix': relative, 'records': len(packed), 'catalog_sha256': manifest['catalog_sha256']})
    assert state['emitted_records']+len(state['retry_queue']) == state['cursor']
    unusual = [{'sequence_id': s, 'status': audit[s]} for s in sources if audit[s] not in ('main_complete', 'bfile_verified', 'withdrawn')]
    audit_file = prefix.with_suffix('.audit.json')
    save(audit_file, {'source_status_counts': dict(Counter(audit.values())), 'exceptions': unusual,
                     'exhausted_source_retries': details, 'retry_count': len(state['retry_queue'])})
    next_state = root/'runs/v1/prepared-state.json'
    save(next_state, state)
    bundle = {'prepared': True, 'base_state_sha256': previous_sha, 'checkpoint': checkpoint,
        'files': [relative+'.bin', relative+'.json', relative+'.audit.json', 'runs/v1/prepared-state.json'],
        'publish_state_as': 'runs/v1/state.json', 'records_added': len(packed), 'frame_examined': end,
        'emitted_records': state['emitted_records'], 'remaining': plan['frame_count']-state['emitted_records'],
        'retry_queue': len(state['retry_queue']), 'daily_attempted': state['daily']['attempted'],
        'elapsed_seconds': time.monotonic()-started,
        'stop_recommended': len(retry) > len(positions)/2 or time.monotonic()-started >= seconds,
        'status': state['status'],
        'publication_rule': 'Commit shard files and prepared-state as state.json atomically using a GitHub expected-head lease. Only then hydrate/copy committed state locally. Never advance on failed persistence.'}
    save(root/'runs/v1/prepared-bundle.json', bundle)
    return bundle


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=('freeze', 'prepare'))
    parser.add_argument('--root', default='.')
    parser.add_argument('--cache', required=True)
    parser.add_argument('--upstream')
    parser.add_argument('--archive-sha')
    parser.add_argument('--first-date')
    parser.add_argument('--count', type=int, default=1000)
    parser.add_argument('--seconds', type=int, default=600)
    args = parser.parse_args()
    if args.command == 'freeze':
        if not args.upstream or not args.archive_sha or not args.first_date:
            parser.error('freeze requires --upstream, --archive-sha and --first-date')
        plan, state = freeze(args.root, args.cache, args.upstream, args.archive_sha, args.first_date)
        print(json.dumps({'frame_count': plan['frame_count'], 'withdrawn': plan['withdrawn_entries'],
                          'first_run_date': plan['first_run_date'], 'plan_sha256': state['plan_sha256']}, indent=2))
    else:
        print(json.dumps(prepare(args.root, args.cache, args.count, args.seconds), indent=2))

if __name__ == '__main__':
    main()
