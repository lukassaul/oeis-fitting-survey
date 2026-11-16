"""Fixed-width production records: native small/large-k descriptors only."""
import argparse
import hashlib
import json
import math
import re
from decimal import Decimal
from pathlib import Path
import struct

import numpy as np

from .pilot import CONDITION_LIMIT, FAMILIES, solve, winners
from .smoke import WINDOWS, classify, design, preprocess

VERSION = 1
MAGIC = b'OEISFP01'
HEADER = struct.Struct('<8sHHI32s32s')
EXCEPTION = struct.Struct('<IBIdd')
DTYPE = np.dtype([
    ('sequence_id', '<u4'), ('first_index', '<i4'),
    ('winner_mask', 'u1', (2, 4)),
    ('direction', 'u1', (4,)), ('growth', 'u1', (4,)),
    ('log_depth', 'u1', (4,)), ('scaling_code', 'u1', (4,)),
    ('window_flags', 'u1', (4,)), ('fit_quality', '<u2', (2, 4)),
    ('family_error', '<f4', (2, 4, 7)), ('winner_margin', '<f4', (2, 4)),
], align=False)
assert DTYPE.itemsize == 308
DIRECTION = {'unknown': 0, 'constant': 1, 'strict_increasing': 2,
             'nondecreasing': 3, 'strict_decreasing': 4, 'nonincreasing': 5, 'mixed': 6}
GROWTH = {'unresolved': 0, 'constant': 1}
AVAILABLE, UNREPRESENTABLE, ZERO_ENERGY, NONPOSITIVE, SCALED, DEPTH_ESCAPE, FIT_FAILURE = (1, 2, 4, 8, 16, 32, 64)
GOOD, UNSUPPORTED, UNRELIABLE, UNDEFINED = range(4)
SPEC = {
    'name': 'oeis-fitting-compact', 'version': VERSION, 'byte_order': 'little',
    'record_bytes': DTYPE.itemsize, 'header_bytes': HEADER.size,
    'header_struct': HEADER.format, 'header_fields': ['magic', 'version', 'record_bytes', 'record_count', 'protocol_sha256', 'source_snapshot_sha256'],
    'fields': [{'name': n, 'offset': DTYPE.fields[n][1],
                'dtype': DTYPE.fields[n][0].base.str, 'shape': list(DTYPE.fields[n][0].shape)} for n in DTYPE.names],
    'windows': list(WINDOWS), 'criteria': ['small_k_2', 'large_k_min_16_floor_N_over_4'],
    'basis_ids': {f: i+1 for i, f in enumerate(FAMILIES)},
    'winner_mask': 'bit (basis_id-1); 0 means no eligible winner; ties computed in float64 before storage',
    'fit_quality': {'packing': 'two bits per basis, in basis-ID order; upper two bits reserved',
                    'codes': {'eligible': GOOD, 'unsupported_budget': UNSUPPORTED,
                              'rank_or_condition_excluded': UNRELIABLE, 'undefined_or_failed': UNDEFINED}},
    'direction_codes': DIRECTION, 'growth_codes': GROWTH,
    'growth_policy': 'Only exact constants are assigned; other growth classes remain unresolved pending calibration.',
    'window_flag_bits': {'terms_available': AVAILABLE, 'unrepresentable_target': UNREPRESENTABLE,
                         'zero_energy': ZERO_ENERGY, 'nonpositive_original': NONPOSITIVE,
                         'affine_scaling': SCALED, 'log_depth_in_exception_table': DEPTH_ESCAPE, 'solver_failure': FIT_FAILURE},
    'error': 'energy-normalized reconstruction residual, float32; NaN means unavailable/undefined; finite excluded-model errors retained with quality flags',
    'winning_error': 'derive min(family_error for bits in winner_mask); not stored twice',
    'winner_margin': 'runner-up minus best eligible error, computed in float64 then stored float32; 0 for tied winners; NaN if fewer than two eligible families',
    'ties': {'relative': 1e-10, 'absolute': 1e-12},
    'rank_cutoff': 'max(matrix.shape)*float64.eps*largest_singular_value',
    'condition_number_limit': CONDITION_LIMIT, 'error_evaluation': 'orthonormal_SVD_projection',
    'preprocessing': 'uncapped natural logs; first when all raw >0, repeat while all current >1; no dropping or shifting terms',
    'log_depth': '0..254 inline; 255 uses exception table uint32 depth',
    'scaling_codes': {'identity': 0, 'affine': 1},
    'affine_convention': 'fitted_target = (log-transformed_target + offset) * multiplier',
    'coordinate_mapping': {'chebyshev_hermite_spline': 'u=2*i/(N-1)-1',
                           'real_fourier': 'q=i/N', 'dct2': 'q=(i+0.5)/N',
                           'walsh_haar': 'local discrete index; normalized basis',
                           'basis_design_protocol': '1.0.0-pilot'},
    'production_amplitude_scaling': 'identity',
    'exceptions': {'struct': EXCEPTION.format, 'bytes': EXCEPTION.size,
                   'fields': ['sequence_id', 'window_index', 'log_depth', 'offset', 'multiplier'],
                   'policy': 'one row per window needing nonidentity scaling or an escaped depth; omitted if none'},
    'source_snapshot_hash': 'SHA256 of concatenated canonical JSON source records (numeric ID, first_index, consumed exact integer strings), each followed by newline, in catalog order',
    'limits': {'sequence_id': 'uint32; 1..4294967295', 'first_index': 'int32; overflow rejected'},
    'not_stored': ['coefficients', 'all intermediate budgets', 'controlled-mode fits', 'perturbation runs',
                   'raw term arrays', 'repeated curves and curve summaries'],
}


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()


def source_id(value):
    if isinstance(value, str):
        if not value.startswith('A') or not value[1:].isdigit():
            raise ValueError('Expected OEIS A-number or numeric source ID')
        value = int(value[1:])
    if not isinstance(value, int) or not 0 < value < 2**32:
        raise ValueError('Source ID outside uint32 range')
    return value


def empty_record(seq, first_index):
    seq = source_id(seq)
    if not -(2**31) <= first_index < 2**31:
        raise ValueError('Starting index outside int32 range')
    row = np.zeros((), dtype=DTYPE)
    row['sequence_id'], row['first_index'] = seq, first_index
    row['family_error'] = np.nan
    row['winner_margin'] = np.nan
    row['fit_quality'] = sum(UNDEFINED << (2*i) for i in range(7))
    return row


def fits_at_budget(fits, k):
    return {name: next((f for f in fits.get(name, []) if f.get('k') == k),
                       {'status': 'unsupported', 'k': k}) for name in FAMILIES}


def fill_window(row, wi, depth, direction, growth, fits_by_criterion, zero_energy,
                nonpositive=False, offset=0., multiplier=1.):
    if not isinstance(depth, int) or not 0 <= depth < 2**32:
        raise ValueError('Log depth outside exception-table uint32 range')
    if not math.isfinite(offset) or not math.isfinite(multiplier) or multiplier == 0:
        raise ValueError('Invalid affine scaling parameters')
    scaled = offset != 0 or multiplier != 1
    flags = AVAILABLE | (ZERO_ENERGY if zero_energy else 0) | (NONPOSITIVE if nonpositive else 0)
    flags |= SCALED if scaled else 0
    flags |= DEPTH_ESCAPE if depth >= 255 else 0
    flags |= FIT_FAILURE if any(f['status'] not in ('ok', 'unsupported')
                                for fits in fits_by_criterion for f in fits.values()) else 0
    row['window_flags'][wi] = flags
    row['direction'][wi] = DIRECTION[direction]
    row['growth'][wi] = GROWTH[growth]
    row['log_depth'][wi] = min(depth, 255)
    row['scaling_code'][wi] = int(scaled)
    for ci, fits in enumerate(fits_by_criterion):
        quality = 0
        eligible_errors = []
        for fi, name in enumerate(FAMILIES):
            f = fits[name]
            e = f.get('energy_error')
            if e is not None and math.isfinite(e):
                row['family_error'][ci, wi, fi] = e
            if f['status'] == 'unsupported':
                state = UNSUPPORTED
            elif f['status'] != 'ok' or e is None or not math.isfinite(e):
                state = UNDEFINED
            elif not f.get('eligible', False):
                state = UNRELIABLE
            else:
                state = GOOD
                eligible_errors.append(e)
            quality |= state << (2*fi)
        row['fit_quality'][ci, wi] = quality
        chosen = winners(fits)['families']
        mask = sum(1 << FAMILIES.index(name) for name in chosen)
        row['winner_mask'][ci, wi] = mask
        if len(eligible_errors) >= 2:
            best, second = sorted(eligible_errors)[:2]
            row['winner_margin'][ci, wi] = 0. if mask.bit_count() > 1 else second-best
    if scaled or depth >= 255:
        return (int(row['sequence_id']), wi, depth, float(offset), float(multiplier))
    return None


def from_analysis(record):
    """Export a full pilot record without re-fitting."""
    row = empty_record(record['sequence_id'], record['first_index'])
    exceptions = []
    for wi, n in enumerate(WINDOWS):
        w = next((w for w in record['windows'] if w['N'] == n), None)
        if not w or not w['available']:
            continue
        p = w['preprocessing']
        mode = w['modes']['native']
        affine = p['amplitude_scaling']
        exception = fill_window(row, wi, int(w['preprocessing']['compression']['log_depth']),
            w['diagnostics']['raw_direction'],
            'constant' if p['raw_scale']['constant'] else 'unresolved',
            [fits_at_budget(mode['fits'], k) for k in (2, min(16, n//4))],
            mode['error_normalization']['energy_denominator'] == 0,
            nonpositive=w['preprocessing']['compression']['stop_reason'] == 'nonpositive_original',
            offset=affine['offset'], multiplier=affine['multiplier'])
        if exception:
            exceptions.append(exception)
    return row, exceptions


def integer_value(value):
    if isinstance(value, int):
        return value
    if not isinstance(value, str) or re.fullmatch(r'[+-]?[0-9]+', value) is None:
        raise ValueError('Source terms must be exact integers')
    try:
        return int(value)
    except ValueError:
        return int(Decimal(value))


def safe_solve(a, y, k):
    try:
        return solve(a, y, k)
    except (np.linalg.LinAlgError, FloatingPointError):
        return {'status': 'solver_failure', 'k': k}


def from_source(source, fit_function=None):
    """Production path: only selected budgets; no detailed per-sequence archive."""
    row = empty_record(source['sequence_id'], source['first_index'])
    text = source['terms'][:max(WINDOWS)]
    raw = [integer_value(v) for v in text]
    exceptions = []
    for wi, n in enumerate(WINDOWS):
        if len(raw) < n:
            continue
        values = raw[:n]
        direction = classify(values)['direction']
        row['direction'][wi] = DIRECTION[direction]
        row['growth'][wi] = int(min(values) == max(values))
        row['window_flags'][wi] = AVAILABLE | (NONPOSITIVE if min(values) <= 0 else 0)
        try:
            depth, reason, _, y = preprocess(values)
            with np.errstate(over='ignore', invalid='ignore'):
                norm = float(np.linalg.norm(y))
                representable = np.all(np.isfinite(y)) and math.isfinite(norm) and np.isfinite(np.ptp(y))
            if not representable:
                raise OverflowError('Unrepresentable target scale')
            budgets = (2, min(16, n//4))
            by_k = {k: {f: (fit_function(n, f, k, y) if fit_function is not None
                            else safe_solve(design(n, f, k), y, k))
                        for f in FAMILIES} for k in set(budgets)}
            exception = fill_window(row, wi, depth, direction,
                'constant' if min(values) == max(values) else 'unresolved',
                [by_k[k] for k in budgets], norm == 0, nonpositive=reason == 'nonpositive_original')
            if exception:
                exceptions.append(exception)
        except (OverflowError, FloatingPointError, np.linalg.LinAlgError):
            row['window_flags'][wi] |= UNREPRESENTABLE
    return row, exceptions


def winning_error(row, criterion, window):
    mask = int(row['winner_mask'][criterion, window])
    values = [float(row['family_error'][criterion, window, i]) for i in range(7) if mask & (1 << i)]
    return min(values) if values else None


def write_catalog(sources, prefix, source_reference=None, record_factory=None):
    """Stream records to a fixed-width file; hash only consumed source terms."""
    prefix = Path(prefix)
    record_factory = record_factory or from_source
    prefix.parent.mkdir(parents=True, exist_ok=True)
    binary = prefix.with_suffix('.bin')
    exception_path = prefix.with_suffix('.exceptions.bin')
    protocol_sha = hashlib.sha256(canonical(SPEC)).digest()
    snapshot = hashlib.sha256()
    seen, exception_rows, count = set(), [], 0
    # Write to a sibling temporary file so a failed source cannot replace a catalog.
    temporary = binary.with_suffix('.bin.tmp')
    try:
        with temporary.open('wb') as out:
            out.write(b'\0'*HEADER.size)
            for source in sources:
                seq = source_id(source['sequence_id'])
                if seq in seen:
                    raise ValueError(f'Duplicate source ID {seq}')
                seen.add(seq)
                row, extra = record_factory(source)
                snapshot.update(canonical({'sequence_id': seq, 'first_index': source['first_index'],
                                            'terms': source['terms'][:max(WINDOWS)]})+b'\n')
                out.write(row.tobytes())
                exception_rows.extend(extra)
                count += 1
            source_sha = snapshot.digest()
            out.seek(0)
            out.write(HEADER.pack(MAGIC, VERSION, DTYPE.itemsize, count, protocol_sha, source_sha))
        temporary.replace(binary)
    finally:
        if temporary.exists():
            temporary.unlink()
    if exception_rows:
        exception_path.write_bytes(b''.join(EXCEPTION.pack(*r) for r in exception_rows))
    elif exception_path.exists():
        exception_path.unlink()
    implementation = {name: hashlib.sha256(Path(__file__).with_name(name+'.py').read_bytes()).hexdigest()
                      for name in ('compact', 'pilot', 'smoke')}
    meta = {'format': SPEC, 'implementation_sha256': implementation, 'protocol_sha256': protocol_sha.hex(),
            'source_snapshot_sha256': source_sha.hex(), 'source_reference': source_reference,
            'record_count': count, 'record_bytes': DTYPE.itemsize, 'catalog_bytes': binary.stat().st_size,
            'catalog_sha256': hashlib.sha256(binary.read_bytes()).hexdigest(),
            'exceptions_count': len(exception_rows),
            'exceptions_sha256': hashlib.sha256(exception_path.read_bytes()).hexdigest() if exception_rows else None,
            'storage_policy': 'compact native descriptors only; detailed calibration artifacts are separate historical fixtures'}
    prefix.with_suffix('.json').write_text(json.dumps(meta, indent=2, allow_nan=False)+'\n')
    return meta


def read_catalog(prefix):
    prefix = Path(prefix)
    data = prefix.with_suffix('.bin').read_bytes()
    meta = json.loads(prefix.with_suffix('.json').read_text())
    if hashlib.sha256(data).hexdigest() != meta['catalog_sha256']:
        raise ValueError('Catalog checksum mismatch')
    if len(data) < HEADER.size:
        raise ValueError('Truncated catalog header')
    magic, version, size, count, protocol, snapshot = HEADER.unpack_from(data)
    if (magic, version, size) != (MAGIC, VERSION, DTYPE.itemsize):
        raise ValueError('Unsupported compact format')
    if (protocol.hex() != meta['protocol_sha256']
            or protocol != hashlib.sha256(canonical(meta['format'])).digest()
            or protocol != hashlib.sha256(canonical(SPEC)).digest()):
        raise ValueError('Protocol checksum mismatch')
    if snapshot.hex() != meta['source_snapshot_sha256'] or count != meta['record_count']:
        raise ValueError('Snapshot/count mismatch')
    if len(data) != HEADER.size+count*size:
        raise ValueError('Catalog size mismatch')
    exceptions = []
    if meta['exceptions_count']:
        extra = prefix.with_suffix('.exceptions.bin').read_bytes()
        if hashlib.sha256(extra).hexdigest() != meta['exceptions_sha256'] or len(extra) != meta['exceptions_count']*EXCEPTION.size:
            raise ValueError('Exception-table checksum/size mismatch')
        exceptions = list(EXCEPTION.iter_unpack(extra))
    return np.frombuffer(data, dtype=DTYPE, offset=HEADER.size).copy(), exceptions, meta


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', default='results/first-three.json', help='Captured source-record JSON; no network fetch')
    parser.add_argument('--output', default='results/compact/first-three', help='Output prefix for .bin and shared .json manifest')
    args = parser.parse_args()
    previous = json.loads(Path(args.input).read_text())
    sources = [r['source'] for r in previous['records']]
    meta = write_catalog(sources, args.output, source_reference=args.input)
    print(json.dumps({k: meta[k] for k in ('record_count', 'record_bytes', 'catalog_bytes', 'exceptions_count')}, indent=2))

if __name__ == '__main__':
    main()
