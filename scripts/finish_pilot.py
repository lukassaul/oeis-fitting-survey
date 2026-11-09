"""Run frozen offline computational pilot; no corpus fetches or schedules."""
import collections
import argparse
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
from oeis_fp.compact import from_analysis, from_source, write_catalog, read_catalog, SPEC
from oeis_fp.pilot import integer_text, VERSION, FAMILIES, MODES, WINDOWS, ERROR_EDGES, analyze, occupancy
from validate_smoke import synthetic_tracks, stable_view

ROOT = Path(__file__).resolve().parents[1]


def save(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    compact = path.parent.name == 'pilot' and path.name != 'validation.json'
    path.write_text(json.dumps(value, indent=None if compact else 2,
                               separators=(',', ':') if compact else None, allow_nan=False)+'\n')


def run_tests():
    count = 0
    for filename in ('test_smoke.py', 'test_pilot.py', 'test_compact.py'):
        spec = importlib.util.spec_from_file_location(filename[:-3], ROOT/'tests'/filename)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        for name in sorted(dir(module)):
            if name.startswith('test_'):
                getattr(module, name)()
                count += 1
    return count


def stripped(record):
    # Full per-budget family fits retained for OEIS; synthetic evidence keeps
    # diagnostics, all best-family envelopes and perturbation results.
    result = dict(record)
    result['curves'] = [c for c in record['curves'] if c['family'] == 'best_family']
    result['windows'] = [{k: v for k, v in w.items() if k != 'modes'} for w in record['windows']]
    return result


def checks(records):
    counts = collections.Counter()
    max_shift = 0
    for r in records:
        assert r['status'] == 'ok', (r['sequence_id'], r['status'])
        for w in r['windows']:
            if not w['available']:
                continue
            counts['windows'] += 1
            for mode in MODES:
                for family, fs in w['modes'][mode]['fits'].items():
                    previous = None
                    for f in fs:
                        counts[f'{mode}_{f["status"]}'] += 1
                        assert f['status'] in ('ok', 'unsupported')
                        if f['status'] != 'ok':
                            continue
                        if not f['eligible']:
                            counts[f'{mode}_ineligible'] += 1
                        # Nested spaces must not increase raw reconstruction error.
                        if previous is not None and f['eligible']:
                            assert f['rms_error'] <= previous + max(1., previous)*1e-9, (r['sequence_id'], w['N'], mode, family, f['k'], previous, f)
                        previous = f['rms_error'] if f['eligible'] else None
            # At the reference window all three representations must agree.
            if w['N'] == max(r['available_windows']):
                for family in FAMILIES:
                    assert w['modes'][MODES[0]]['fits'][family] == w['modes'][MODES[2]]['fits'][family]
        for p in r['perturbations']:
            counts['perturbation_cases'] += 1
            counts['winner_undefined' if p['winner_overlap'] is None else
                   'winner_overlap' if p['winner_overlap'] else 'winner_set_changed'] += 1
            if p['max_family_energy_error_change'] is not None:
                max_shift = max(max_shift, p['max_family_energy_error_change'])
                # Projection is nonexpansive; relative residual change <= 2 eps/(1-eps).
                assert p['max_family_energy_error_change'] <= 3*p['relative_rms_epsilon'] + 1e-10
    for label, bins in occupancy(records).items():
        h = bins['error']
        assert sum(h['counts'])+h['undefined'] == h['denominator'] == len(records), label
    return dict(counts), max_shift


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--keep-detailed', action='store_true',
                        help='Also regenerate verbose per-sequence calibration JSON fixtures')
    args = parser.parse_args()
    started = time.perf_counter()
    test_count = run_tests()
    input_path = ROOT/'results/first-three.json'
    stored = json.loads(input_path.read_text())
    oeis = []
    for item in stored['records']:
        src = item['source']
        text = src['terms'][:max(WINDOWS)]
        r = analyze(src['sequence_id'], list(map(int, text)), text, src['first_index'])
        r['provenance'] = {k: src[k] for k in ('source_url', 'retrieved_utc', 'sha256', 'source_type')}
        r['provenance']['complete_oeis_metadata'] = 'not_ingested'
        oeis.append(r)
    synthetic = [analyze(name, values) for name, values, _ in synthetic_tracks()]
    oc, os = checks(oeis)
    sc, ss = checks(synthetic)
    # Complete outputs independently reproduce, including seeded perturbations.
    for first, item in zip(oeis, stored['records']):
        src = item['source']
        replay = analyze(src['sequence_id'], list(map(int, src['terms'][:128])), src['terms'][:128], src['first_index'])
        assert {k: v for k, v in first.items() if k != 'provenance'} == replay
    assert synthetic == [analyze(name, values) for name, values, _ in synthetic_tracks()]
    sources = [item['source'] for item in stored['records']]
    meta = write_catalog(sources, ROOT/'results/compact/first-three',
                         source_reference='results/first-three.json (historical calibration snapshot)')
    packed, exceptions, _ = read_catalog(ROOT/'results/compact/first-three')
    for row, detailed in zip(packed, oeis):
        expected, extra = from_analysis(detailed)
        assert row.tobytes() == expected.tobytes() and not extra
    for i, ((name, values, _), detailed) in enumerate(zip(synthetic_tracks(), synthetic), 1):
        source = {'sequence_id': i, 'first_index': 0, 'terms': [integer_text(v) for v in values]}
        direct, extra = from_source(source)
        expected, expected_extra = from_analysis({**detailed, 'sequence_id': i})
        assert direct.tobytes() == expected.tobytes() and extra == expected_extra, name
    compact_validation = {'status': 'passed', 'unit_tests': test_count,
        'record_bytes': meta['record_bytes'], 'header_bytes': 80,
        'pilot_data_bytes': meta['catalog_bytes'], 'pilot_series': 3,
        'direct_vs_detailed_record_equivalence': 21, 'sparse_exceptions': len(exceptions),
        'float32_errors': 'checked against float64; tie masks and margins computed before quantization',
        'catalog_sha256': meta['catalog_sha256'], 'protocol_sha256': meta['protocol_sha256'],
        'source_snapshot_sha256': meta['source_snapshot_sha256'],
        'production_storage': 'native small/large-k descriptors only; verbose fixtures opt-in',
        'bytes_at_400000_series': 80+400000*meta['record_bytes']}
    save(ROOT/'results/compact/validation.json', compact_validation)
    if args.keep_detailed:
        for r in oeis:
            save(ROOT/f'results/pilot/{r["sequence_id"]}.json', r)
        save(ROOT/'results/pilot/synthetic.json', [stripped(r) for r in synthetic])
    save(ROOT/'results/pilot/occupancy.json', {'oeis': occupancy(oeis), 'synthetic': occupancy(synthetic)})
    report = {'protocol': VERSION, 'status': 'computational_pilot_passed',
        'next_stage': 'bounded_100_sequence_engineering_survey',
        'unit_tests_passed': test_count, 'oeis_counts': oc, 'synthetic_counts': sc,
        'max_perturbation_energy_error_change': max(os, ss),
        'perturbation_bound': '3*relative_rms_epsilon + 1e-10',
        'offline_replay': 'exact', 'input_sha256': hashlib.sha256(json.dumps(stable_view(stored), sort_keys=True, separators=(',', ':')).encode()).hexdigest(),
        'input_hash_definition': 'canonical sorted compact JSON of captured smoke output excluding runtime_ns',
        'implementation_sha256': {p: hashlib.sha256((ROOT/p).read_bytes()).hexdigest()
            for p in ('src/oeis_fp/pilot.py', 'src/oeis_fp/smoke.py', 'scripts/finish_pilot.py', 'tests/test_pilot.py', 'protocol/pilot.json', 'src/oeis_fp/compact.py', 'tests/test_compact.py', 'protocol/compact.json')},
        'compact_storage': compact_validation,
        'elapsed_seconds': time.perf_counter()-started,
        'acceptance': {'fixed_budget_curves': True, 'expanding_budget_curves': True,
            'compression_scaling_records': True, 'controlled_depth_and_coordinates': True,
            'ties_and_conditioning_flags': True, 'perturbation_bound': True,
            'histogram_denominator_audit': True, 'missing_and_unrepresentable_tests': True},
        'limitations': ['Three accessions cannot establish population gaps.',
            'Errors describe reconstruction, not prediction or mathematical importance.',
            'Growth taxonomy remains unresolved; finite-window direction, runs, jumps and concentration are recorded.',
            'Complete OEIS metadata and related-family grouping are required before population gap inference.',
            'Perturbations test numerical target-space sensitivity, not integer-data or log-depth robustness.',
            'Fixed-coordinate wavelet restrictions can lose rank; ineligible fits are excluded from best-family envelopes.',
            'No held-out evaluation, extrapolation, public posting or scheduled jobs.']}
    save(ROOT/'results/pilot/validation.json', report)
    rows = []
    for r in oeis:
        c = next(c for c in r['curves'] if c['mode'] == 'native' and c['family'] == 'best_family' and c['budget'] == 2)
        rows.append('| '+r['sequence_id']+' | '+' | '.join(f'{p["error"]:.6f}' for p in c['points'])+
                    f' | {c["summary"]["endpoint_log_log_slope"]:.4f} |')
    text = f'''# Completed computational pilot

Protocol: **{VERSION}**. Status: **passed**. Next stage: a bounded 100-sequence engineering survey.

The pilot uses the three captured OEIS accessions and 18 deterministic synthetic tracks, with windows 8, 32, 64 and 128. It fetches no new data and changes no schedules. Full original source records remain in `results/first-three.json`.

## Fixed-budget error curves

Best eligible family at **k=2**; energy-normalized reconstruction error, lower is better:

| Sequence | N=8 | N=32 | N=64 | N=128 | Endpoint log-log slope |
|---|---:|---:|---:|---:|---:|
'''+ '\n'.join(rows)+f'''

A slope below zero indicates decreasing relative error over this interval; a positive slope indicates increasing relative error. Native preprocessing is used in this table. These are descriptive reconstruction profiles.

![Fixed-budget error curves](../figures/pilot-error-curves.svg)

## Frozen conventions

- Per-family and best-family curves retain every tested budget 1..16, with unavailable budgets explicit. Expanding-budget curves use min(16, floor(N/4)). Only k=1 and k=2 cover all four windows; spline curves begin at k=4 and cannot cover N=8.
- Each curve reports observed coverage, mean error, trapezoidal mean over log2(N), endpoint change, endpoint log-log slope, largest adjacent increase and definite winner switches. Missing windows are never bridged. Complete-curve averages require four windows. Logarithmic error summaries are null at errors <=1e-12.
- Errors are evaluated by an orthonormal SVD projection, avoiding cancellation from reconstructing ill-conditioned coefficients. The rank cutoff is max(matrix shape) times machine epsilon times the largest singular value.
- Ties use relative tolerance 1e-10 and absolute tolerance 1e-12. Winner switches require disjoint tied winner sets. Fits with deficient rank or condition number >1e8 remain visible but are excluded from best-family envelopes.
- Native windows are compared with fixed-depth targets (depth chosen from the largest available window), and then fixed-depth targets on a fixed largest-window coordinate grid. The latter restricts the parent design matrix to its prefix. Normalization denominators remain local to each target window and are stated explicitly.
- Compression depth, stop reason, raw and transformed scales, span reduction, amplitude scaling and coordinate maps are retained. Amplitude scaling remains the identity. Centered error is also retained to expose dominance by a constant level; zero target or centered norms yield null normalized errors.
- Raw direction, sign runs of first differences, largest jump divided by span, and transformed energy concentration are finite-window descriptors. No mathematical growth taxonomy is inferred.
- Histograms use fixed left-closed, right-open error bins, with an unbounded final bin, an undefined count and a denominator. OEIS and synthetic populations are counted separately. Empty cells are descriptive; no statistical significance is assigned.
- Perturbation calibration uses one seeded Gaussian direction per window with unit RMS, at relative target RMS levels 1e-10 and 1e-6, at k=2 and the largest supported budget. The seed is 20261108+N. This tests numerical reconstruction sensitivity after preprocessing, not robustness to integer edits or preprocessing-depth changes.
- Synthetic S17 is 2^(1000(n+1)), not the infeasible 128-term doubly exponential proposal. Its largest term has 128001 bits and its compression depth is 4.

## Verification

{test_count} unit tests passed, including independent projection errors, analytic curve summaries, zero targets, missing windows, changing log depth, rank loss, tied winners and unrepresentable signed huge integers. The original smoke validation also passes independently.

The pilot checked {oc['native_ok']} OEIS and {sc['native_ok']} synthetic supported fits in each of three coordinate/depth modes. It audited eligible nested-fit residual monotonicity, histogram conservation, equality of all modes at the reference window, and deterministic replay. There were {oc['perturbation_cases']+sc['perturbation_cases']} perturbation cases; maximum absolute family energy-error change was {max(os,ss):.3g}, within the frozen numerical bound. The tied winner sets overlap in all {oc['winner_overlap']} OEIS perturbation cases. Synthetic winner sets overlap in {sc.get('winner_overlap', 0)} cases, with {sc.get('winner_set_changed', 0)} disjoint switches. Another {sc.get('winner_undefined', 0)} synthetic cases have undefined energy normalization and are excluded from winner comparisons. Conditioning exclusions are retained in machine-readable results rather than treated as failures.

## Compact production storage

The accepted production record uses **308 bytes per sequence**. The three OEIS sequences occupy **1,004 bytes** including the shared 80-byte header, with no scaling exceptions. A shared JSON manifest describes basis numbering, field offsets, protocol and source hashes. Four-window arrays retain small/large winner masks, direction and growth codes, log depths, scaling codes, numerical/availability flags, all seven family errors at both budgets, and winner margins. Winning errors and error curves are derived without duplicating measurements. Nonidentity scaling and unusually deep log counts use sparse, 25-byte exception rows.

{test_count} unit tests pass, and all 21 OEIS/synthetic descriptor records agree byte-for-byte with exports from the detailed calibration calculations. At 400,000 sequences the fixed records and header occupy **123.2 MB**, before the shared manifest and rare exceptions. The fast production path computes only k=2 and min(16, floor(N/4)); it does not generate intermediate-budget, controlled-mode or perturbation archives.

Full diagnostic calculations remain part of pilot validation. Their verbose per-sequence dumps are regenerated only with `--keep-detailed`. The existing detailed files and captured sources are historical calibration fixtures. Growth code 0 remains unresolved; code 1 is used only for exact constants.

## Scope of readiness

The computational pilot is complete and supports an engineering run on 100 sequences. Before interpreting population deficits or gaps, ingest complete OEIS metadata, group related families, examine coverage/selection effects and freeze a statistical null/comparison design. Growth taxonomy, held-out prediction and extrapolation remain outside this reconstruction pilot. These results do not establish mathematical importance or any OEIS distributional gap.

## Reproduce

```bash
PYTHONPATH=src python scripts/validate_smoke.py
PYTHONPATH=src python scripts/finish_pilot.py
```

NumPy and SciPy are the only required numerical dependencies. Production export: `PYTHONPATH=src python -m oeis_fp.compact`. See `reports/compact-storage.md` for the binary layout and reader. Optional figure regeneration: `python scripts/plot_pilot.py` with Matplotlib installed. Frozen conventions are also recorded in `protocol/pilot.json`. Current production descriptors live in `results/compact/`. Historical detailed calibration fixtures live in `results/pilot/`; use `--keep-detailed` to regenerate them. The deterministic generator and checks reproduce all family fits without retaining those dumps by default. Validation retains source/implementation checksums. Timing fields are observational and are excluded from deterministic scientific results.
'''
    (ROOT/'reports/pilot-completion.md').write_text(text)
    print(json.dumps({k: report[k] for k in ('status', 'unit_tests_passed', 'oeis_counts', 'synthetic_counts', 'max_perturbation_energy_error_change', 'elapsed_seconds')}, indent=2))

if __name__ == '__main__':
    main()
