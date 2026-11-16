"""Versioned main-entry-only census with reusable least-squares projections.

No supporting-file lookup is performed, including from a populated LFS cache.
The numerical projections, eligibility rules and compact schema match v1.
"""
import argparse
from collections import Counter
from datetime import datetime
from functools import lru_cache
import gzip
import hashlib
import json
from pathlib import Path
import sqlite3
import time
from zoneinfo import ZoneInfo

import numpy as np

from . import batch
from .compact import SPEC, canonical, from_source, read_catalog, write_catalog
from .corpus import ensure_cache, frame_ids
from .pilot import CONDITION_LIMIT
from .smoke import design

RUN_DIR = Path('runs/v2')
MODULES = (*batch.MODULES, 'bulk.py', '__init__.py')


def module_hashes():
    return {name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
            for name in MODULES}


@lru_cache(maxsize=64)
def projection(n, family, k):
    """Cache only the fixed basis, never sequence values or fitted records."""
    a = design(n, family, k)
    if a is None:
        return None
    u, singular, _ = np.linalg.svd(a, full_matrices=False)
    rank = int(np.count_nonzero(singular > singular[0]*max(a.shape)*np.finfo(float).eps))
    q = u[:, :rank]
    u.setflags(write=False)
    q.setflags(write=False)
    condition = float(singular[0]/singular[-1]) if singular[-1] > 0 else None
    eligible = bool(rank == k and condition is not None and condition <= CONDITION_LIMIT)
    return q, rank, condition, eligible


def fit(n, family, k, y):
    try:
        cached = projection(n, family, k)
        if cached is None:
            return {'status': 'unsupported', 'k': k}
        if not np.all(np.isfinite(y)):
            return {'status': 'unrepresentable_target', 'k': k}
        q, rank, condition, eligible = cached
        # Retain the original residual evaluation, including its rounding order.
        residual = y - q @ (q.T @ y)
        norm = float(np.linalg.norm(y))
        error = float(np.linalg.norm(residual))/norm if norm else None
        return {'status': 'ok', 'k': k, 'rank': rank, 'condition_number': condition,
                'eligible': eligible, 'energy_error': error}
    except (np.linalg.LinAlgError, FloatingPointError):
        return {'status': 'solver_failure', 'k': k}


def record(source):
    return from_source(source, fit_function=fit)


def main_sources(database, ids):
    """Read main-entry terms directly; deliberately ignore bfiles/resolved tables."""
    sources, audit = {}, {}
    with sqlite3.connect(database) as con:
        for seq in ids:
            r = con.execute('SELECT offset,terms,keywords,error FROM entries WHERE id=?',
                            (int(seq),)).fetchone()
            if r is None:
                raise ValueError(f'Accession {seq} is not in the frozen cache')
            offset, text, keywords, error = r
            terms = json.loads(text)[:128]
            if 'dead' in keywords.split(','):
                offset, terms, status = 0, [], 'withdrawn'
            elif offset is None or not -(2**31) <= offset < 2**31:
                offset, terms, status = 0, [], 'invalid_or_out_of_range_offset'
            elif error:
                terms, status = [], 'invalid_main_entry'
            else:
                status = 'main_complete' if len(terms) >= 128 else 'main_short'
            sources[int(seq)] = {'sequence_id': f'A{seq:06d}', 'first_index': offset,
                                 'terms': terms}
            audit[int(seq)] = status
    return sources, audit


def freeze(root, first_date):
    """Create a separate census; never mix enriched v1 records into its counts."""
    root = Path(root)
    folder = root/RUN_DIR
    if (folder/'frozen.json').exists() or (folder/'state.json').exists():
        raise ValueError('Bulk census already frozen; never replace its plan/state')
    old = json.loads((root/'runs/v1/frozen.json').read_text())
    plan = {key: old[key] for key in ('upstream_commit', 'archive_sha256', 'archive_url',
        'upstream_export_time', 'timezone', 'frame_count', 'withdrawn_entries', 'fit_candidates',
        'frame_file', 'frame_sha256', 'frame_gzip_sha256', 'protocol_sha256', 'license_attribution')}
    plan.update({'run_id': 'oeis-fitting-v2-main-only', 'schema_version': 2,
        'frozen_at_utc': datetime.now(ZoneInfo('UTC')).isoformat(),
        'first_run_date': first_date, 'source_mode': 'pinned_main_only',
        'implementation_sha256': module_hashes(),
        'daily_targets': [20000, 20000, 20000], 'checkpoint_size': 1000,
        'task_runtime_budget_seconds': 2400,
        'source_policy': 'Use only main-entry terms from the same pinned export. Never query LFS, download b-files, or use previously enriched cached terms. Missing windows remain missing; enrichment is a separate future pass.',
        'fit_policy': 'Same seven bases, windows, two budgets, iterated logs, identity scaling, SVD projection and eligibility/tie rules as v1. Cache fixed basis decompositions once per process.',
        'coverage_policy': 'Restart the fixed frame at zero in separate v2 shards and histograms. Existing v1 results and retries remain historical; do not add their counts to v2.',
        'supersedes_execution': 'runs/v1; historical setup commit 882ead000f160756bb0a0d280e8a9d348e0b7fa9',
        'storage': '308-byte records, shared manifests and aggregate audits; no per-series term dumps',
        'no_changes_to': ['analytic-continuation survey', 'other existing schedules']})
    state = {'schema_version': 2, 'run_id': plan['run_id'],
        'plan_sha256': hashlib.sha256(canonical(plan)).hexdigest(),
        'cursor': 0, 'emitted_records': 0, 'retry_queue': {}, 'checkpoint': 0,
        'daily': {'date': None, 'attempted': 0}, 'aggregates': batch.initial_aggregates(),
        'shards': [], 'status': 'scheduled_not_started'}
    verify(root, plan, state)
    batch.save(folder/'frozen.json', plan)
    batch.save(folder/'state.json', state)
    return plan, state


def verify(root, plan, state):
    if (plan['run_id'] != 'oeis-fitting-v2-main-only' or state['run_id'] != plan['run_id']
            or plan['source_mode'] != 'pinned_main_only'):
        raise ValueError('Wrong bulk census identity/source policy')
    if hashlib.sha256(canonical(plan)).hexdigest() != state['plan_sha256']:
        raise ValueError('Frozen plan/state mismatch')
    if (hashlib.sha256(canonical(SPEC)).hexdigest() != plan['protocol_sha256']
            or module_hashes() != plan['implementation_sha256']):
        raise ValueError('Frozen bulk implementation/protocol changed')
    data = (Path(root)/plan['frame_file']).read_bytes()
    raw = gzip.decompress(data)
    if (hashlib.sha256(data).hexdigest() != plan['frame_gzip_sha256']
            or hashlib.sha256(raw).hexdigest() != plan['frame_sha256']):
        raise ValueError('Frozen accession frame changed')
    ids = np.frombuffer(raw, dtype='<u4')
    if len(ids) != plan['frame_count'] or np.any(ids[1:] <= ids[:-1]):
        raise ValueError('Invalid frozen accession frame')
    if (state['retry_queue'] or state['emitted_records'] != state['cursor']
            or not 0 <= state['cursor'] <= len(ids)):
        raise ValueError('Bulk checkpoint coverage invariant failed')
    return ids


def prepare(root, cache, count=1000, seconds=600, day=None):
    if count <= 0 or seconds <= 0:
        raise ValueError('Positive count and time budget required')
    started = time.monotonic()
    root = Path(root)
    folder = root/RUN_DIR
    plan = json.loads((folder/'frozen.json').read_text())
    state = json.loads((folder/'state.json').read_text())
    ids = verify(root, plan, state)
    day = day or datetime.now(ZoneInfo(plan['timezone'])).date().isoformat()
    quota = batch.daily_limit(plan, day)
    used = state['daily']['attempted'] if state['daily']['date'] == day else 0
    size = min(count, plan['checkpoint_size'], max(0, quota-used), len(ids)-state['cursor'])
    if not size:
        return {'prepared': False, 'reason': 'daily_quota_reached_or_frame_complete',
                'remaining': len(ids)-state['emitted_records']}
    database = ensure_cache(cache, plan)
    if hashlib.sha256(np.asarray(frame_ids(database), dtype='<u4').tobytes()).hexdigest() != plan['frame_sha256']:
        raise ValueError('Cache accession list differs from frozen frame')
    if time.monotonic()-started >= seconds:
        return {'prepared': False, 'reason': 'setup_deadline', 'remaining': len(ids)-state['emitted_records']}
    selected = [int(s) for s in ids[state['cursor']:state['cursor']+size]]
    sources, audit = main_sources(database, selected)
    consumed = []
    def stream():
        for seq in selected:
            if time.monotonic()-started >= seconds:
                break
            consumed.append(seq)
            yield sources[seq]
    relative = f'{RUN_DIR.as_posix()}/shards/{state["checkpoint"]:06d}'
    prefix = root/relative
    meta = write_catalog(stream(), prefix,
        source_reference='pinned main-entry-only oeis/oeisdata '+plan['upstream_commit'],
        record_factory=record)
    if not consumed:
        for suffix in ('.bin', '.json', '.exceptions.bin'):
            prefix.with_suffix(suffix).unlink(missing_ok=True)
        return {'prepared': False, 'reason': 'checkpoint_deadline', 'remaining': len(ids)-state['emitted_records']}
    meta.update({'run_id': plan['run_id'], 'source_mode': plan['source_mode'],
                 'plan_sha256': state['plan_sha256'], 'execution_sha256': module_hashes()})
    batch.save(prefix.with_suffix('.json'), meta)
    packed, _, _ = read_catalog(prefix)
    assert len(packed) == len(consumed)
    base_sha = hashlib.sha256(canonical(state)).hexdigest()
    actual_audit = {seq: audit[seq] for seq in consumed}
    batch.add_aggregates(state['aggregates'], packed, actual_audit)
    state['cursor'] += len(packed)
    state['emitted_records'] += len(packed)
    state['checkpoint'] += 1
    state['daily'] = {'date': day, 'attempted': used+len(packed)}
    state['status'] = 'complete' if state['cursor'] == len(ids) else 'running'
    state['shards'].append({'prefix': relative, 'records': len(packed),
                            'catalog_sha256': meta['catalog_sha256']})
    batch.save(prefix.with_suffix('.audit.json'), {'run_id': plan['run_id'],
        'source_mode': plan['source_mode'], 'source_status_counts': dict(Counter(actual_audit.values())),
        'supporting_file_requests': 0, 'retry_count': 0})
    batch.save(folder/'prepared-state.json', state)
    files = [relative+s for s in ('.bin', '.json', '.audit.json')]
    if meta['exceptions_count']:
        files.append(relative+'.exceptions.bin')
    files.append(f'{RUN_DIR.as_posix()}/prepared-state.json')
    bundle = {'prepared': True, 'run_id': plan['run_id'], 'source_mode': plan['source_mode'],
        'base_state_sha256': base_sha, 'checkpoint': state['checkpoint']-1,
        'files': files, 'publish_state_as': f'{RUN_DIR.as_posix()}/state.json',
        'records_added': len(packed), 'emitted_records': state['emitted_records'],
        'frame_examined': state['cursor'], 'remaining': len(ids)-state['emitted_records'],
        'retry_queue': 0, 'daily_attempted': state['daily']['attempted'],
        'elapsed_seconds': time.monotonic()-started,
        'checkpoint_deadline_reached': len(packed) < size,
        'status': state['status'], 'projection_cache': projection.cache_info()._asdict(),
        'publication_rule': 'Commit shard files and prepared state as state.json atomically using an expected-head lease. Only then copy verified committed state locally.'}
    batch.save(folder/'prepared-bundle.json', bundle)
    return bundle


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=('freeze', 'prepare'))
    parser.add_argument('--root', default='.')
    parser.add_argument('--cache')
    parser.add_argument('--first-date')
    parser.add_argument('--count', type=int, default=1000)
    parser.add_argument('--seconds', type=int, default=600)
    args = parser.parse_args()
    if args.command == 'freeze':
        if not args.first_date:
            parser.error('freeze requires --first-date')
        plan, state = freeze(args.root, args.first_date)
        result = {'run_id': plan['run_id'], 'frame_count': plan['frame_count'],
                  'plan_sha256': state['plan_sha256']}
    else:
        if not args.cache:
            parser.error('prepare requires --cache')
        result = prepare(args.root, args.cache, args.count, args.seconds)
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
