"""Pinned OEIS export and content-addressed b-file acquisition."""
import concurrent.futures
import gzip
import hashlib
import json
from pathlib import Path
import re
import sqlite3
import tarfile
import time
import urllib.request

from .compact import integer_value

USER_AGENT = 'OEIS fitting-profile empirical survey; pinned snapshot, bounded acquisition'
LFS_URL = 'https://oeis.org/lfs/objects/batch'


def request(url, data=None, headers=None, timeout=45):
    h = {'User-Agent': USER_AGENT, **(headers or {})}
    return urllib.request.urlopen(urllib.request.Request(url, data=data, headers=h), timeout=timeout)


def file_sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def parse_entry(raw, seq):
    text = raw.decode('utf-8-sig', errors='replace')
    offset = None
    terms = []
    keywords = ''
    error = None
    for line in text.splitlines():
        parts = line.split(' ', 2)
        if len(parts) != 3 or parts[1] != seq:
            continue
        tag, _, value = parts
        if tag in ('%S', '%T', '%U'):
            terms.extend(v.strip() for v in value.strip(', ').split(',') if v.strip())
        elif tag == '%O':
            try:
                offset = int(value.split(',')[0])
            except ValueError:
                error = 'invalid_offset'
        elif tag == '%K':
            keywords = value
    terms = terms[:128]
    if any(re.fullmatch(r'[+-]?[0-9]+', v) is None for v in terms):
        terms, error = [], 'noninteger_main_terms'
    if offset is None:
        error = error or 'missing_offset'
    return offset, terms, keywords, error


def build_cache(archive, database, commit, archive_sha):
    archive, database = Path(archive), Path(database)
    if file_sha(archive) != archive_sha:
        raise ValueError('Pinned archive checksum mismatch')
    temporary = database.with_suffix('.sqlite.tmp')
    if temporary.exists():
        temporary.unlink()
    connection = sqlite3.connect(temporary)
    connection.executescript('''
        PRAGMA journal_mode=OFF;
        CREATE TABLE entries(id INTEGER PRIMARY KEY, offset INTEGER, terms TEXT, keywords TEXT, error TEXT);
        CREATE TABLE bfiles(id INTEGER PRIMARY KEY, oid TEXT, size INTEGER);
        CREATE TABLE resolved(id INTEGER PRIMARY KEY, offset INTEGER, terms TEXT, status TEXT);
        CREATE TABLE metadata(key TEXT PRIMARY KEY, value TEXT);
    ''')
    entries, pointers, n = [], [], 0
    export_time = None
    with tarfile.open(archive, 'r|gz') as tar:
        for member in tar:
            if not member.isfile():
                continue
            parts = member.name.split('/', 1)
            relative = parts[1] if len(parts) == 2 else ''
            m = re.fullmatch(r'seq/A\d{3}/(A\d{6})\.seq', relative)
            b = re.fullmatch(r'files/A\d{3}/b(\d{6})\.txt', relative)
            if m:
                seq = m[1]
                if int(seq[1:]) == 0:
                    continue
                offset, terms, keywords, error = parse_entry(tar.extractfile(member).read(), seq)
                entries.append((int(seq[1:]), offset, json.dumps(terms, separators=(',', ':')), keywords, error))
            elif b:
                raw = tar.extractfile(member).read().decode('ascii')
                oid = re.search(r'^oid sha256:([a-f0-9]{64})$', raw, re.M)
                size = re.search(r'^size (\d+)$', raw, re.M)
                if oid and size:
                    pointers.append((int(b[1]), oid[1], int(size[1])))
            elif relative == 'time.txt':
                export_time = tar.extractfile(member).read().decode().strip()
            n += 1
            if len(entries)+len(pointers) >= 5000:
                connection.executemany('INSERT INTO entries VALUES(?,?,?,?,?)', entries)
                connection.executemany('INSERT INTO bfiles VALUES(?,?,?)', pointers)
                entries, pointers = [], []
    connection.executemany('INSERT INTO entries VALUES(?,?,?,?,?)', entries)
    connection.executemany('INSERT INTO bfiles VALUES(?,?,?)', pointers)
    connection.executemany('INSERT INTO metadata VALUES(?,?)',
        [('commit', commit), ('archive_sha256', archive_sha), ('export_time', export_time or '')])
    connection.commit()
    total = connection.execute('SELECT count(*) FROM entries').fetchone()[0]
    dead = connection.execute("SELECT count(*) FROM entries WHERE ','||keywords||',' LIKE '%,dead,%'").fetchone()[0]
    connection.close()
    temporary.replace(database)
    return {'entries': total, 'dead_excluded': dead, 'export_time': export_time}


def ensure_cache(cache, plan):
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    database = cache/'source.sqlite'
    if database.exists():
        con = sqlite3.connect(database)
        metadata = dict(con.execute('SELECT key,value FROM metadata'))
        con.close()
        if metadata.get('commit') == plan['upstream_commit'] and metadata.get('archive_sha256') == plan['archive_sha256']:
            return database
        raise ValueError('Source cache belongs to a different snapshot')
    archive = cache/'source.tar.gz'
    if not archive.exists():
        temp = archive.with_suffix('.gz.tmp')
        with request(plan['archive_url'], timeout=60) as response, temp.open('wb') as out:
            while True:
                block = response.read(1024*1024)
                if not block:
                    break
                out.write(block)
        temp.replace(archive)
    build_cache(archive, database, plan['upstream_commit'], plan['archive_sha256'])
    return database


def frame_ids(database):
    con = sqlite3.connect(database)
    result = [r[0] for r in con.execute("SELECT id FROM entries ORDER BY id")]
    con.close()
    return result


def parse_bfile(raw):
    pairs = []
    for line in raw.decode('utf-8-sig').splitlines():
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        fields = line.split()
        if len(fields) != 2 or not all(re.fullmatch(r'[+-]?[0-9]+', x) for x in fields):
            raise ValueError('Invalid b-file prefix')
        pairs.append((int(fields[0]), fields[1]))
        if len(pairs) == 128:
            break
    if not pairs or any(b[0] != a[0]+1 for a, b in zip(pairs, pairs[1:])):
        raise ValueError('Empty/nonconsecutive b-file prefix')
    return pairs[0][0], [v for _, v in pairs]


def source_rows(database, ids):
    con = sqlite3.connect(database)
    rows = {}
    for seq in ids:
        r = con.execute('SELECT e.offset,e.terms,e.error,b.oid,b.size,r.offset,r.terms,r.status,e.keywords FROM entries e LEFT JOIN bfiles b ON e.id=b.id LEFT JOIN resolved r ON e.id=r.id WHERE e.id=?', (int(seq),)).fetchone()
        if r is None:
            raise ValueError(f'Accession {seq} is not in the frozen cache')
        rows[int(seq)] = {'id': int(seq), 'offset': r[0], 'terms': json.loads(r[1]), 'error': r[2],
                         'oid': r[3], 'size': r[4], 'keywords': r[8], 'resolved': None if r[6] is None else (r[5], json.loads(r[6]), r[7])}
    con.close()
    return rows


def resolve_sources(database, ids, limits, deadline=None):
    rows = source_rows(database, ids)
    resolved, retry, audit, wanted = {}, {}, {}, []
    def accept(seq, offset, terms, status):
        if offset is None or not -(2**31) <= offset < 2**31:
            offset, terms, status = 0, [], 'invalid_or_out_of_range_offset'
        resolved[seq] = {'sequence_id': f'A{seq:06d}', 'first_index': offset, 'terms': terms[:128]}
        audit[seq] = status
    for seq in ids:
        r = rows[int(seq)]
        if 'dead' in r['keywords'].split(','):
            accept(seq, 0, [], 'withdrawn')
        elif r['resolved'] is not None:
            accept(seq, *r['resolved'])
        elif len(r['terms']) >= 128 and r['offset'] is not None and not r['error']:
            accept(seq, r['offset'], r['terms'], 'main_complete')
        elif not r['oid']:
            accept(seq, r['offset'], r['terms'], 'main_only_no_bfile')
        elif r['size'] > limits['max_bfile_bytes']:
            accept(seq, r['offset'], r['terms'], 'source_resource_limit')
        else:
            wanted.append(r)
    def download(r, action):
        if deadline is not None and time.monotonic() >= deadline:
            return r['id'], None, 'deadline_deferred'
        try:
            with request(action['href'], headers=action.get('header', {}), timeout=limits['http_timeout_seconds']) as response:
                raw = response.read(limits['max_bfile_bytes']+1)
            if len(raw) != r['size'] or hashlib.sha256(raw).hexdigest() != r['oid']:
                raise ValueError('Pinned LFS object checksum/size mismatch')
            offset, terms = parse_bfile(raw)
            if r['offset'] is not None and offset != r['offset']:
                raise ValueError('Main/b-file starting-index conflict')
            if any(integer_value(a) != integer_value(b) for a, b in zip(r['terms'], terms)):
                raise ValueError('Main/b-file term conflict')
            return r['id'], (offset, terms), None
        except Exception as exc:
            return r['id'], None, type(exc).__name__+': '+str(exc)[:160]
    for start in range(0, len(wanted), limits['lfs_batch_size']):
        group = wanted[start:start+limits['lfs_batch_size']]
        if deadline is not None and time.monotonic() >= deadline:
            retry.update({r['id']: 'deadline_deferred' for r in group})
            continue
        try:
            payload = {'operation': 'download', 'transfers': ['basic'],
                       'objects': [{'oid': r['oid'], 'size': r['size']} for r in group]}
            with request(LFS_URL, data=json.dumps(payload).encode(),
                         headers={'Content-Type': 'application/vnd.git-lfs+json', 'Accept': 'application/vnd.git-lfs+json'},
                         timeout=limits['http_timeout_seconds']) as response:
                actions = {o['oid']: o for o in json.load(response)['objects']}
            jobs = []
            for r in group:
                obj = actions.get(r['oid'], {})
                if 'download' not in obj.get('actions', {}):
                    retry[r['id']] = 'LFS_object_unavailable'
                else:
                    jobs.append((r, obj['actions']['download']))
            with concurrent.futures.ThreadPoolExecutor(max_workers=limits['parallel_downloads']) as executor:
                outputs = list(executor.map(lambda x: download(*x), jobs))
            con = sqlite3.connect(database)
            for seq, prefix, error in outputs:
                if error:
                    retry[seq] = error
                else:
                    offset, terms = prefix
                    accept(seq, offset, terms, 'bfile_verified')
                    con.execute('INSERT OR REPLACE INTO resolved VALUES(?,?,?,?)', (seq, offset, json.dumps(terms), 'bfile_verified'))
            con.commit()
            con.close()
        except Exception as exc:
            for r in group:
                if r['id'] not in resolved:
                    retry[r['id']] = type(exc).__name__+': '+str(exc)[:160]
    return resolved, retry, audit
