"""Deterministic initial calibration and three-sequence output audit.
Run: PYTHONPATH=src python scripts/validate_smoke.py
No live data is fetched and no scheduling or publishing is performed.
"""
import collections
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import platform
import sys

import numpy as np
import scipy
from oeis_fp.smoke import WINDOWS, IDS, classify, design, fit, preprocess, run

FAMILIES = ('chebyshev','real_fourier','dct2','walsh','haar','hermite','cubic_spline')
ROOT = Path(__file__).resolve().parents[1]


def synthetic_tracks():
    n=range(128)
    return [
        ('S01',[7 for i in n],2), ('S02',[0 for i in n],0),
        ('S03',[i+1 for i in n],1), ('S04',[(i+1)**2 for i in n],1),
        ('S05',[math.isqrt(i+1) for i in n],1), ('S06',[2**i for i in n],1),
        ('S07',[2**(i*i) for i in n],1), ('S08',[math.factorial(i) for i in n],1),
        ('S09',[(-1)**i for i in n],0), ('S10',[i%3 for i in n],0),
        ('S11',[10+(-1)**i for i in n],2), ('S12',[(-1)**i*(i+1)**2 for i in n],0),
        ('S13',[1 if i<64 else 10**6 for i in n],1),
        ('S14',[i//8 for i in n],0), ('S15',[i+2+int(i%7==0) for i in n],2),
        ('S16',[sum((-1)**j*(j+1) for j in range(i+1)) for i in n],0),
        # Correct the infeasible original 128-term 2**(2**n) proposal.
        ('S17',[2**(1000*(i+1)) for i in n],4),
        ('S18',[3**(i+1)+(-1)**i for i in n],2),
    ]


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def stable_view(obj):
    if isinstance(obj,dict):
        return {k:stable_view(v) for k,v in obj.items() if k!='runtime_ns'}
    if isinstance(obj,list):
        return [stable_view(v) for v in obj]
    return obj


def main():
    # Existing starter tests run directly, with no third-party test runner needed.
    spec=importlib.util.spec_from_file_location('starter_tests',ROOT/'tests/test_smoke.py')
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    for name in ('test_depth','test_uncapped_depth','test_log_blockers','test_preprocessing_profile','test_period','test_design'):
        getattr(module,name)()

    stats=collections.Counter()
    warnings=[]
    reference=[]
    for n in WINDOWS:
        # Independent orthogonality and spline partition checks.
        for family in ('dct2','walsh','haar'):
            a=design(n,family,n)
            check(np.allclose(a.T@a,np.eye(n),atol=5e-14),f'{family} orthogonality N={n}')
        h=design(n,'walsh',n)
        check(np.array_equal(np.count_nonzero(np.diff(h,axis=0),axis=0),np.arange(n)),f'Walsh ordering N={n}')
        check(np.allclose(design(n,'cubic_spline',4).sum(axis=1),1),f'spline partition N={n}')
        for family in FAMILIES:
            for k in range(1,min(16,n//4)+1):
                a=design(n,family,k)
                if a is None:
                    stats['unsupported_reference_budgets']+=1
                    continue
                check(a.shape==(n,k),f'parameter count {n}/{family}/{k}')
                c=np.array([(-1)**j/(j+1) for j in range(k)])
                y=a@c
                result=fit(y,n,family,k)
                residual=result['rms_error']*math.sqrt(n)/max(np.linalg.norm(y),1)
                check(result['numerical_rank']==k,f'rank {n}/{family}/{k}')
                check(residual<1e-10,f'reconstruction {n}/{family}/{k}: {residual}')
                if result['condition_number']<1e6:
                    check(np.allclose(result['coefficients'],c,atol=1e-8,rtol=1e-8),f'coefficient recovery {n}/{family}/{k}')
                if result['condition_number']>1e8:
                    warnings.append({'N':n,'family':family,'k':k,'condition_number':result['condition_number']})
                reference.append({'N':n,'family':family,'k':k,'relative_residual':residual,'condition_number':result['condition_number']})
                stats['reference_fits']+=1

    # 18 exact-integer tracks, every window and every supported budget.
    for name,values,expected_depth in synthetic_tracks():
        for n in WINDOWS:
            depth,reason,blockers,y=preprocess(values[:n])
            check(depth==expected_depth,f'log depth {name}/{n}')
            stats['synthetic_windows']+=1
            for family in FAMILIES:
                for k in range(1,min(16,n//4)+1):
                    r=fit(y,n,family,k)
                    check(r['status'] in ('ok','unsupported'),f'synthetic failure {name}/{n}/{family}/{k}')
                    stats['synthetic_'+r['status']]+=1
                    json.dumps(r,allow_nan=False)
    check(classify([1,2]*4)['exact_period']==2,'period two')
    check(classify([1,2,3]*10+[1,2])['exact_period']==3,'period three')
    check(classify([1,2,3,1,2,3,1,2])['exact_period'] is None,'four-repeat restriction')

    path=ROOT/'results/first-three.json'
    original=json.loads(path.read_text())
    sources={r['source']['sequence_id']:r['source'] for r in original['records']}
    replay=run(sources)
    replay2=run(sources)
    check(stable_view(original)==stable_view(replay),'original versus offline replay')
    check(stable_view(replay)==stable_view(replay2),'offline repeat agreement')
    summary=[]
    transitions=[]
    occupancy={}
    for record in original['records']:
        source=record['source']
        seq=source['sequence_id']
        check(seq in IDS,'sequence ID')
        row={'sequence_id':seq,'start_index':source['first_index'],'source_term_count':len(source['terms']),'windows':[]}
        for w in record['windows']:
            check(w['available'],'missing expected smoke window')
            check(w['raw_terms']==source['terms'][:w['N']],'nested exact terms')
            counts=collections.Counter(r['status'] for fs in w['fits'].values() for r in fs)
            stats.update({'oeis_'+status:count for status,count in counts.items()})
            row['windows'].append({'N':w['N'],'log_depth':w['log_depth'],'direction':w['classification']['direction'],'period':w['classification']['exact_period'],'fits':dict(counts)})
            key=str(w['N'])
            bins=occupancy.setdefault(key,{'denominator':0,'log_depth':{},'direction':{},'growth_status':{}})
            bins['denominator']+=1
            for axis,value in [('log_depth',str(w['log_depth'])),('direction',w['classification']['direction']),('growth_status',w['classification']['growth_status'])]:
                bins[axis][value]=bins[axis].get(value,0)+1
        # Adjacent transitions plus overall 8->128, never including unsupported budgets.
        pairs=list(zip(record['windows'],record['windows'][1:]))+[(record['windows'][0],record['windows'][-1])]
        for a,b in pairs:
            t={'sequence_id':seq,'from_N':a['N'],'to_N':b['N'],'coverage':'complete','log_depth_from':a['log_depth'],'log_depth_to':b['log_depth'],'direction_from':a['classification']['direction'],'direction_to':b['classification']['direction'],'evaluation_type':'native_window_reconstruction','error_changes':[]}
            for family in FAMILIES:
                for x,y in zip(a['fits'][family],b['fits'][family]):
                    if x['status']!='ok' or y['status']!='ok': continue
                    ea,eb=x['energy_normalized_error'],y['energy_normalized_error']
                    delta=None if ea is None or eb is None or ea<=0 or eb<=0 else math.log(eb)-math.log(ea)
                    t['error_changes'].append({'family':family,'k':x['budget_k'],'energy_error_from':ea,'energy_error_to':eb,'log_error_ratio':delta,'same_log_depth':a['log_depth']==b['log_depth']})
            transitions.append(t)
        summary.append(row)

    report={'status':'initial_smoke_pass_not_corpus_ready','protocol':'0.4.0-dev','counts':dict(stats),'starter_tests_passed':6,'reference_max_relative_residual':max(r['relative_residual'] for r in reference),'conditioning_warnings_above_1e8':warnings,'offline_replay':'exact match excluding runtime, two repeats','environment':{'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'platform':platform.platform()},'implementation_sha256':hashlib.sha256((ROOT/'src/oeis_fp/smoke.py').read_bytes()).hexdigest(),'sequences':summary,'pilot_amendment':'S17 replaced infeasible 128-term 2**(2**n) with 2**(1000*(n+1)); largest integer 128001 bits.','limitations':['Growth labels remain unresolved/not_yet_calibrated.','Post-transform classification, runs/jumps and concentration diagnostics not implemented.','Full OEIS metadata and related-family grouping not yet ingested.','Only native-window transitions computed; no controlled-coordinate experiment.','No held-out evaluation or extrapolation.','No perturbation calibration yet.','Observed histogram counts describe only these three accessions, not corpus frequencies.']}
    for filename,data in [('validation.json',report),('occupancy.json',occupancy),('transitions.json',transitions)]:
        (ROOT/'results'/filename).write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'status':report['status'],'counts':report['counts'],'reference_max_relative_residual':report['reference_max_relative_residual'],'conditioning_warnings':len(warnings),'transitions':len(transitions),'offline_replay':report['offline_replay']},indent=2))

if __name__=='__main__': main()
