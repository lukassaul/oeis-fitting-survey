import copy
import json
import math
from pathlib import Path
import tempfile
from unittest.mock import patch

import numpy as np

from oeis_fp.compact import (DTYPE, EXCEPTION, HEADER, FAMILIES, AVAILABLE, UNREPRESENTABLE,
    ZERO_ENERGY, DEPTH_ESCAPE, FIT_FAILURE, UNSUPPORTED, UNRELIABLE, empty_record, fill_window,
    from_analysis, from_source, integer_value, read_catalog, winning_error, write_catalog)
from oeis_fp.pilot import analyze, integer_text


def source(values, seq='A000001', first=0):
    return {'sequence_id': seq, 'first_index': first, 'terms': [integer_text(v) for v in values]}


def test_compact_layout_and_precision():
    assert DTYPE.itemsize == 308 and HEADER.size == 80 and EXCEPTION.size == 25
    s = source(list(range(1, 129)), first=5)
    row, extras = from_source(s)
    detailed = analyze('A000001', list(range(1, 129)), start_index=5)
    expected, _ = from_analysis(detailed)
    assert row.tobytes() == expected.tobytes() and not extras
    assert int(row['first_index']) == 5
    for wi, w in enumerate(detailed['windows']):
        for ci, k in enumerate((2, min(16, w['N']//4))):
            for fi, family in enumerate(FAMILIES):
                f = next(f for f in w['modes']['native']['fits'][family] if f['k'] == k)
                packed = float(row['family_error'][ci, wi, fi])
                if f.get('energy_error') is not None:
                    assert math.isclose(packed, f['energy_error'], rel_tol=6e-8, abs_tol=1e-40)
                else:
                    assert math.isnan(packed)
            assert winning_error(row, ci, wi) is not None
    # k=2 is both small and large at N=8, so all stored values must agree.
    np.testing.assert_array_equal(row['family_error'][0, 0], row['family_error'][1, 0])


def test_compact_ties_before_float32_rounding():
    fits = {f: {'status': 'ok', 'eligible': True, 'energy_error': .5+i*.01} for i, f in enumerate(FAMILIES)}
    # Distinct float64 errors that collapse to the same float32 value.
    fits[FAMILIES[0]]['energy_error'] = .5
    fits[FAMILIES[1]]['energy_error'] = .5+1e-9
    row = empty_record(1, 0)
    fill_window(row, 0, 0, 'mixed', 'unresolved', [fits, fits], False)
    assert int(row['winner_mask'][0, 0]) == 1
    assert row['family_error'][0, 0, 0] == row['family_error'][0, 0, 1]
    assert math.isclose(float(row['winner_margin'][0, 0]), 1e-9, rel_tol=1e-6)
    fits[FAMILIES[1]]['energy_error'] = .5+1e-13
    fill_window(row, 0, 0, 'mixed', 'unresolved', [fits, fits], False)
    assert int(row['winner_mask'][0, 0]) == 3
    assert row['winner_margin'][0, 0] == 0
    fits[FAMILIES[1]]['eligible'] = False
    fill_window(row, 0, 0, 'mixed', 'unresolved', [fits, fits], False)
    assert int(row['winner_mask'][0, 0]) == 1
    assert (int(row['fit_quality'][0, 0]) >> 2) & 3 == UNRELIABLE


def test_compact_missing_zero_and_huge():
    short, _ = from_source(source([1]*7))
    assert not short['window_flags'].any() and not short['winner_mask'].any()
    zero, _ = from_source(source([0]*8))
    assert int(zero['window_flags'][0]) & ZERO_ENERGY
    assert not zero['winner_mask'].any() and np.isnan(zero['family_error']).all()
    assert int(zero['window_flags'][1]) == 0
    for values in ([-(2**20000), 1]*4, [-10**300, 10**300]*4):
        huge, _ = from_source(source(values))
        assert int(huge['window_flags'][0]) & UNREPRESENTABLE
        assert not huge['winner_mask'].any()
    positive, _ = from_source(source([2**20000]*8))
    assert int(positive['window_flags'][0]) & AVAILABLE
    assert not (int(positive['window_flags'][0]) & UNREPRESENTABLE)
    assert integer_value(integer_text(2**20000)) == 2**20000
    try:
        integer_value('3.5')
    except ValueError:
        pass
    else:
        raise AssertionError('Fractional source term accepted')


def test_compact_roundtrip_and_corruption():
    sources = [source(list(range(1, 129))), source([3, 4]*64, 'A000002', first=1)]
    with tempfile.TemporaryDirectory() as directory:
        prefix = Path(directory)/'catalog'
        first = write_catalog(sources, prefix)
        rows, extras, meta = read_catalog(prefix)
        assert len(rows) == 2 and not extras
        assert meta['catalog_bytes'] == 80+2*308
        original = prefix.with_suffix('.bin').read_bytes()
        write_catalog(sources, prefix)
        assert original == prefix.with_suffix('.bin').read_bytes()
        changed = copy.deepcopy(sources)
        changed[0]['terms'][-1] = '999'
        write_catalog(changed, prefix)
        assert first['source_snapshot_sha256'] != read_catalog(prefix)[2]['source_snapshot_sha256']
        bad = bytearray(prefix.with_suffix('.bin').read_bytes())
        bad[-1] ^= 1
        prefix.with_suffix('.bin').write_bytes(bad)
        try:
            read_catalog(prefix)
        except ValueError as e:
            assert 'checksum' in str(e)
        else:
            raise AssertionError('Corruption was accepted')


def test_compact_sparse_scaling_and_depth():
    fits = {f: {'status': 'ok', 'eligible': True, 'energy_error': .1+i*.01} for i, f in enumerate(FAMILIES)}
    row = empty_record(1, 0)
    extra = fill_window(row, 0, 300, 'mixed', 'unresolved', [fits, fits], False,
                        offset=-7.125, multiplier=.000123456789)
    assert int(row['log_depth'][0]) == 255
    assert int(row['window_flags'][0]) & DEPTH_ESCAPE
    assert EXCEPTION.unpack(EXCEPTION.pack(*extra)) == extra
    with tempfile.TemporaryDirectory() as directory:
        prefix = Path(directory)/'exceptions'
        with patch('oeis_fp.compact.from_source', return_value=(row, [extra])):
            write_catalog([source([1]*8)], prefix)
        decoded, extras, _ = read_catalog(prefix)
        assert decoded.tobytes() == row.tobytes() and extras == [extra]
        bad = bytearray(prefix.with_suffix('.exceptions.bin').read_bytes())
        bad[-1] ^= 1
        prefix.with_suffix('.exceptions.bin').write_bytes(bad)
        try:
            read_catalog(prefix)
        except ValueError:
            pass
        else:
            raise AssertionError('Exception corruption accepted')


def test_compact_duplicate_rejected_atomically():
    with tempfile.TemporaryDirectory() as directory:
        prefix = Path(directory)/'catalog'
        s = source([1]*8)
        write_catalog([s], prefix)
        original = prefix.with_suffix('.bin').read_bytes()
        try:
            write_catalog([s, s], prefix)
        except ValueError:
            pass
        else:
            raise AssertionError('Duplicate IDs accepted')
        assert original == prefix.with_suffix('.bin').read_bytes()
        assert not prefix.with_suffix('.bin.tmp').exists()

def test_compact_solver_failure_isolated():
    from oeis_fp.compact import solve
    calls = 0
    def occasionally_fail(*args):
        nonlocal calls
        calls += 1
        if calls == 1:
            raise np.linalg.LinAlgError('injected convergence failure')
        return solve(*args)
    with patch('oeis_fp.compact.solve', side_effect=occasionally_fail):
        row, _ = from_source(source(list(range(1, 129))))
    assert int(row['window_flags'][0]) & FIT_FAILURE
    assert not int(row['window_flags'][0]) & UNREPRESENTABLE
    assert int(row['fit_quality'][0, 0]) & 3 == 3
    assert int(row['winner_mask'][0, 0]) != 0
