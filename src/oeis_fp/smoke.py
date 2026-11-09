"""Small OEIS smoke test; not a calibrated corpus pipeline."""
import argparse
import hashlib
import json
import math
import time
import urllib.request
from datetime import datetime, timezone

import numpy as np
from scipy.interpolate import BSpline
from scipy.special import eval_hermite, gammaln
from scipy.linalg import hadamard

WINDOWS = (8, 32, 64, 128)
IDS = ("A000001", "A000002", "A000003")


def fetch(seq):
    url = f"https://oeis.org/{seq}/b{seq[1:]}.txt"
    request = urllib.request.Request(url, headers={"User-Agent": "OEIS-FP-FAST research smoke test (noncommercial)"})
    with urllib.request.urlopen(request, timeout=25) as response:
        raw = response.read()
    pairs = []
    for line in raw.decode("utf-8-sig").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) != 2:
            raise ValueError(f"Unexpected b-file line: {line[:100]}")
        pairs.append((int(fields[0]), int(fields[1])))
    if not pairs or any(b[0] != a[0] + 1 for a,b in zip(pairs,pairs[1:])):
        raise ValueError("Missing or nonconsecutive indices")
    return {"sequence_id":seq,"source_url":url,"retrieved_utc":datetime.now(timezone.utc).isoformat(),
            "sha256":hashlib.sha256(raw).hexdigest(),"first_index":pairs[0][0],
            "terms":[str(v) for _,v in pairs], "source_type":"ordinary_or_unverified"}


def preprocess(values):
    blockers = [i for i,v in enumerate(values) if v <= 0]
    if blockers:
        return 0, "nonpositive_original", blockers, np.array(values,dtype=float)
    # math.log handles arbitrary-size Python integers without a float cast.
    current = np.array([math.log(v) for v in values], dtype=float)
    depth = 1
    while True:
        blockers = np.flatnonzero(current <= 1).tolist()
        if blockers:
            return depth, "transformed_not_above_one", blockers, current
        current = np.log(current)
        depth += 1


def preprocessing_profile(raw, raw_text, y, depth, reason, blockers, start_index):
    """Describe compression and actual fitting scales without fitting a model.

    Raw extrema stay exact strings. Log10 scale measures avoid casting huge
    integers to floats; ratios involving a zero span are explicitly undefined.
    """
    low, high = min(raw), max(raw)
    raw_span = high - low
    max_abs = max(abs(v) for v in raw)
    raw_span_log10 = math.log10(raw_span) if raw_span else None
    span = float(np.ptp(y))
    span_log10 = math.log10(span) if span > 0 else None
    return {
        "compression": {"transform": "iterated_natural_log", "log_depth": depth,
            "stop_reason": reason,
            "blocking_indices": [start_index + i for i in blockers],
            "dropped_terms": 0, "additive_shift": 0},
        "raw_scale": {"minimum": raw_text[raw.index(low)],
            "maximum": raw_text[raw.index(high)],
            "max_abs_log10": math.log10(max_abs) if max_abs else None,
            "span_log10": raw_span_log10, "constant": raw_span == 0},
        "transformed_scale": {"minimum": float(np.min(y)),
            "maximum": float(np.max(y)), "mean": float(np.mean(y)),
            "standard_deviation": float(np.std(y)), "span": span,
            "l2_norm": float(np.linalg.norm(y)),
            "rms": float(np.linalg.norm(y) / np.sqrt(len(y)))},
        "span_reduction_log10": (raw_span_log10 - span_log10
            if raw_span_log10 is not None and span_log10 is not None else None),
        "amplitude_scaling": {"operation": "identity", "offset": 0, "multiplier": 1},
        "coordinates": {"original_first_index": start_index,
            "original_last_index": start_index + len(raw) - 1,
            "sample_spacing": 1, "local_index": "i = original_index - first_index",
            "polynomial_hermite_spline": {"formula": "u = 2*i/(N-1) - 1",
                "offset": -1, "multiplier": 2 / (len(raw) - 1)},
            "real_fourier": {"formula": "q = i/N", "offset": 0,
                "multiplier": 1 / len(raw)},
            "dct2": {"formula": "q = (i+0.5)/N", "offset": 0.5 / len(raw),
                "multiplier": 1 / len(raw)},
            "walsh_haar": "discrete sample index i; basis normalized by N"},
        "error_normalization": {"energy_denominator": float(np.linalg.norm(y)),
            "range_denominator": span, "zero_denominator_policy": "null"},
    }


def classify(values):
    diffs = [b-a for a,b in zip(values,values[1:])]
    if not diffs or all(d == 0 for d in diffs): direction="constant"
    elif all(d>0 for d in diffs): direction="strict_increasing"
    elif all(d>=0 for d in diffs): direction="nondecreasing"
    elif all(d<0 for d in diffs): direction="strict_decreasing"
    elif all(d<=0 for d in diffs): direction="nonincreasing"
    else: direction="mixed"
    n=len(values)
    periods=[p for p in range(1,n//4+1) if all(values[i]==values[i-p] for i in range(p,n))]
    return {"direction":direction,"zeros":sum(v==0 for v in values),
            "positive":sum(v>0 for v in values),"negative":sum(v<0 for v in values),
            "exact_period":min(periods) if periods else None,
            "growth_class":"unresolved", "growth_status":"not_yet_calibrated"}


def design(n, family, k):
    i=np.arange(n,dtype=float)
    u=2*i/(n-1)-1
    if family=="chebyshev": return np.polynomial.chebyshev.chebvander(u,k-1)
    if family=="real_fourier":
        q=i/n
        cols=[np.ones(n)]
        for j in range(1,k):
            h=(j+1)//2
            cols.append(np.cos(2*np.pi*h*q) if j%2 else np.sin(2*np.pi*h*q))
        return np.column_stack(cols)
    if family=="dct2":
        return np.column_stack([(np.ones(n)/np.sqrt(n)) if j==0 else np.sqrt(2/n)*np.cos(np.pi*(i+.5)*j/n) for j in range(k)])
    if family=="walsh":
        h=hadamard(n).astype(float)/np.sqrt(n)
        changes=np.count_nonzero(np.diff(h,axis=0),axis=0)
        return h[:,np.argsort(changes,kind="stable")[:k]]
    if family=="haar":
        cols=[np.ones(n)/np.sqrt(n)]
        for level in range(int(math.log2(n))):
            blocks=2**level
            size=n//blocks
            for b in range(blocks):
                v=np.zeros(n)
                v[b*size:b*size+size//2]=1/np.sqrt(size)
                v[b*size+size//2:(b+1)*size]=-1/np.sqrt(size)
                cols.append(v)
        return np.column_stack(cols[:k])
    if family=="hermite":
        return np.column_stack([eval_hermite(j,u)*np.exp(-u*u/2 - .5*(j*np.log(2)+gammaln(j+1)+.5*np.log(np.pi))) for j in range(k)])
    if family=="cubic_spline":
        if k<4: return None
        order=[0.,-.5,.5,-.25,.25,-.75,.75,-.125,.125,-.375,.375,-.625,.625,-.875,.875]
        knots=np.array([-1.]*4+sorted(order[:k-4])+[1.]*4)
        return np.column_stack([BSpline(knots,np.eye(k)[j],3)(u) for j in range(k)])
    raise ValueError(family)


def fit(y, n, family, k):
    start=time.perf_counter_ns()
    a=design(n,family,k)
    if a is None: return {"status":"unsupported","budget_k":k}
    if not np.all(np.isfinite(y)):
        return {"status":"unrepresentable_target","budget_k":k}
    try:
        coef,_,rank,singular=np.linalg.lstsq(a,y,rcond=max(a.shape)*np.finfo(float).eps)
        r=y-a@coef
        rms=float(np.linalg.norm(r)/np.sqrt(n))
        maxerr=float(np.max(np.abs(r)))
        norm=float(np.linalg.norm(y))
        span=float(np.ptp(y))
        return {"status":"ok","budget_k":k,"coefficients":coef.tolist(),"rms_error":rms,
                "max_error":maxerr,"energy_normalized_error":float(np.linalg.norm(r)/norm) if norm else None,
                "range_normalized_error":rms/span if span else None,"numerical_rank":int(rank),
                "condition_number":float(singular[0]/singular[-1]) if singular[-1] else None,
                "runtime_ns":time.perf_counter_ns()-start}
    except (ValueError,np.linalg.LinAlgError,FloatingPointError) as exc:
        return {"status":"solver_failure","error":str(exc),"budget_k":k}


def run(sources=None):
    output={"protocol":"0.4.0-dev","evaluation_type":"reconstruction","records":[]}
    for seq in IDS:
        source=fetch(seq) if sources is None else sources[seq]
        record={"source":source,"windows":[]}
        for n in WINDOWS:
            if len(source["terms"])<n:
                record["windows"].append({"N":n,"available":False,"reason":"insufficient_terms"})
                continue
            raw=list(map(int,source["terms"][:n]))
            depth,reason,blockers,y=preprocess(raw)
            profile = preprocessing_profile(raw, source["terms"][:n], y, depth, reason, blockers, source["first_index"])
            fits={}
            for family in ("chebyshev","real_fourier","dct2","walsh","haar","hermite","cubic_spline"):
                fits[family]=[fit(y,n,family,k) for k in range(1,min(16,n//4)+1)]
            record["windows"].append({"N":n,"available":True,"start_index":source["first_index"],
                "raw_terms":source["terms"][:n],"classification":classify(raw),"log_depth":depth,
                "stop_reason":reason,"blocking_indices":[source["first_index"]+i for i in blockers],
                "preprocessing":profile,
                "transformed_classification_status":"pending_calibration","fits":fits})
        output["records"].append(record)
    return output


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--output",default="results/first-three.json")
    parser.add_argument("--input", help="Replay source records from an earlier result JSON without network access")
    args=parser.parse_args()
    from pathlib import Path
    p=Path(args.output)
    p.parent.mkdir(parents=True,exist_ok=True)
    sources = None
    if args.input:
        previous = json.loads(Path(args.input).read_text())
        sources = {r["source"]["sequence_id"]: r["source"] for r in previous["records"]}
    result=run(sources)
    p.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for rec in result["records"]:
        print(rec["source"]["sequence_id"],[(w["N"],w["available"],w.get("log_depth")) for w in rec["windows"]])
    print("Saved",p)

if __name__=="__main__": main()

