import math
import numpy as np

from oeis_fp.pilot import (analyze, curve_summary, design, histogram, occupancy,
                           solve, winners, integer_text, MODES, WINDOWS)


def test_independent_projection():
    # Independent orthogonal projector; expected residual removes alternating signal.
    y = np.array([2., 0., 2., 0., 2., 0., 2., 0.])
    a = np.ones((8, 1))
    r = solve(a, y, 1)
    assert math.isclose(r['energy_error'], 1/math.sqrt(2))
    assert math.isclose(r['centered_error'], 1)
    assert math.isclose(r['rms_error'], 1)
    assert solve(a, np.zeros(8), 1)['energy_error'] is None
    assert solve(a, np.ones(8), 1)['centered_error'] is None
    assert math.isclose(solve(a, 37*y, 1)['energy_error'], r['energy_error'])
    assert solve(np.ones((8, 2)), y, 2)['eligible'] is False


def test_curve_metrics_and_missingness():
    points = [{'N': n, 'error': 1/n, 'log_depth': 1, 'families': ['haar', 'walsh']} for n in WINDOWS]
    s = curve_summary(points)
    assert s['complete'] and math.isclose(s['endpoint_log_log_slope'], -1)
    assert s['largest_adjacent_increase'] == 0
    assert s['definite_winner_switches'] == 0
    # Independent trapezoidal sum: log2 widths are 2, 1, 1.
    expected = ((1/8+1/32) + (1/32+1/64)/2 + (1/64+1/128)/2)/4
    assert math.isclose(s['log2_N_weighted_mean_error'], expected)
    points[1]['error'] = None
    s = curve_summary(points)
    assert not s['complete'] and s['log2_N_weighted_mean_error'] is None
    assert len(s['adjacent_transitions']) == 1
    assert histogram([None, 0, .1, 1])['counts'][0] == 1
    assert histogram([None, 0, .1, 1])['undefined'] == 1


def test_depth_control_and_coverage():
    raw = [16]*8+[1]*24
    r = analyze('depth_change', raw)
    assert r['status'] == 'ok'
    w8, w32, w64, w128 = r['windows']
    assert w8['modes']['native']['log_depth'] == 3
    assert w8['modes']['fixed_depth']['log_depth'] == 1
    assert math.isclose(w8['modes']['fixed_depth']['error_normalization']['energy_denominator'], math.sqrt(8)*math.log(16))
    assert w32['modes']['native']['log_depth'] == 1
    assert not w64['available'] and not w128['available']
    cs = [c for c in r['curves'] if c['budget'] == 2 and c['mode'] == 'native']
    assert all(not c['summary']['complete'] for c in cs)
    counts = occupancy([r])
    assert all(sum(b['error']['counts'])+b['error']['undefined'] == 1 for b in counts.values())
    assert analyze('short', [1]*7)['status'] == 'insufficient_terms'
    zero = analyze('zero', [0]*8)
    assert all(p['winner_overlap'] is None for p in zero['perturbations'])
    assert analyze('overflowing_scale', [-10**300, 10**300]*64)['status'] == 'unrepresentable_target'
    assert analyze('huge_signed', [-(2**20000), 1]*64)['status'] == 'unrepresentable_target'


def test_ties_and_control_coordinates():
    y = np.arange(8.)**2
    tied = {f: solve(design(8, f, 2), y, 2) for f in ('walsh', 'haar')}
    assert set(winners(tied)['families']) == {'walsh', 'haar'}
    # A fixed-grid Haar column is identically zero on the short prefix: exclude it.
    assert not solve(design(128, 'haar', 2)[:8], y, 2)['eligible']
    # Polynomial restriction has the same span as local coordinates at k=2.
    a, b = solve(design(128, 'chebyshev', 2)[:8], y, 2), solve(design(8, 'chebyshev', 2), y, 2)
    assert math.isclose(a['energy_error'], b['energy_error'], rel_tol=1e-12)

def test_huge_exact_source_text():
    from decimal import Decimal
    value = 2**20000
    text = integer_text(value)
    assert len(text) > 4300 and Decimal(text) == Decimal(value)
    record = analyze('huge_positive', [value]*8)
    assert record['status'] == 'ok'
    assert record['windows'][0]['preprocessing']['raw_scale']['minimum'] == text
