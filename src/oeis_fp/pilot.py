"""Frozen computational pilot: descriptive reconstruction, never extrapolation."""
import collections
import math
import itertools
from decimal import Decimal

import numpy as np

from .smoke import WINDOWS, classify, design, preprocess, preprocessing_profile

VERSION = "1.0.0-pilot"
FAMILIES = ("chebyshev", "real_fourier", "dct2", "walsh", "haar", "hermite", "cubic_spline")
MODES = ("native", "fixed_depth", "fixed_depth_and_coordinates")
ERROR_FLOOR = 1e-12
CONDITION_LIMIT = 1e8
ERROR_EDGES = [0, 1e-12, 1e-8, 1e-6, 1e-4, 1e-2, .1, .25, .5, .75, 1, None]


def solve(a, y, k):
    if a is None:
        return {"status": "unsupported", "k": k}
    if not np.all(np.isfinite(y)):
        return {"status": "unrepresentable_target", "k": k}
    # Evaluate the least-squares projection in an orthonormal SVD basis.
    # Reconstructing a@coef needlessly amplifies cancellation in Hermite columns.
    u, singular, _ = np.linalg.svd(a, full_matrices=False)
    rank = int(np.count_nonzero(singular > singular[0]*max(a.shape)*np.finfo(float).eps))
    q = u[:, :rank]
    residual = y - q @ (q.T @ y)
    norm = float(np.linalg.norm(y))
    centered = float(np.linalg.norm(y - np.mean(y))) if np.ptp(y) else 0.0
    residual_norm = float(np.linalg.norm(residual))
    condition = float(singular[0]/singular[-1]) if singular[-1] > 0 else None
    return {"status": "ok", "k": k, "rank": int(rank), "condition_number": condition,
            "eligible": bool(rank == k and condition is not None and condition <= CONDITION_LIMIT),
            "rms_error": residual_norm/math.sqrt(len(y)),
            "energy_error": residual_norm/norm if norm else None,
            "centered_error": residual_norm/centered if centered else None}


def winners(fits):
    eligible = [(name, r["energy_error"]) for name, r in fits.items()
                if r["status"] == "ok" and r["eligible"] and r["energy_error"] is not None]
    if not eligible:
        return {"error": None, "families": [], "status": "no_eligible_fit"}
    best = min(e for _, e in eligible)
    tied = [name for name, e in eligible if math.isclose(e, best, rel_tol=1e-10, abs_tol=1e-12)]
    return {"error": best, "families": tied, "status": "ok"}


def curve_summary(points):
    """Only adjacent observed WINDOWS count as transitions; never bridge a gap."""
    valid = [p for p in points if p.get("error") is not None]
    deltas = []
    changes = []
    for a, b in zip(points, points[1:]):
        ea, eb = a.get("error"), b.get("error")
        if ea is None or eb is None:
            continue
        da = {"from_N": a["N"], "to_N": b["N"], "error_delta": eb-ea,
              "log_error_ratio": math.log(eb/ea) if min(ea, eb) > ERROR_FLOOR else None,
              "log_depth_changed": a.get("log_depth") != b.get("log_depth")}
        deltas.append(da)
        if a.get("families") is not None and b.get("families") is not None:
            # Count a definite switch only when the tied winner sets are disjoint.
            changes.append(not bool(set(a["families"]) & set(b["families"])))
    # Trapezoidal mean on log2(N), defined only on a complete four-window curve.
    area = None
    if len(valid) == len(WINDOWS) and [p["N"] for p in points] == list(WINDOWS):
        x = np.log2(WINDOWS)
        area = float(np.trapezoid([p["error"] for p in points], x)/(x[-1]-x[0]))
    first, last = points[0], points[-1]
    endpoints = first.get("error") is not None and last.get("error") is not None
    e0, e1 = first.get("error"), last.get("error")
    slope = (math.log(e1/e0)/math.log(last["N"]/first["N"])
             if endpoints and min(e0, e1) > ERROR_FLOOR else None)
    return {"observed_windows": len(valid), "complete": len(valid) == len(WINDOWS),
            "mean_error": float(np.mean([p["error"] for p in valid])) if valid else None,
            "log2_N_weighted_mean_error": area,
            "endpoint_error_delta": e1-e0 if endpoints else None,
            "endpoint_log_log_slope": slope,
            "largest_adjacent_increase": max((max(0, t["error_delta"]) for t in deltas), default=None),
            "definite_winner_switches": sum(changes) if changes else None,
            "adjacent_transitions": deltas}


def diagnostics(raw, y):
    differences = [b-a for a, b in zip(raw, raw[1:])]
    signs = [int(d > 0)-int(d < 0) for d in differences]
    runs = [len(list(g)) for _, g in itertools.groupby(signs)]
    span = max(raw)-min(raw)
    # Integer division avoids an intermediate float cast for enormous terms.
    jumps = [abs(d)/span for d in differences] if span else []
    scale = float(np.max(np.abs(y)))
    weights = (y/scale)**2 if scale else np.zeros(len(y))
    total = float(np.sum(weights))
    return {"raw_direction": classify(raw)["direction"],
            "raw_zero_count": sum(v == 0 for v in raw),
            "raw_difference_sign_runs": len(runs), "longest_difference_sign_run": max(runs, default=0),
            "raw_largest_jump_over_span": max(jumps) if jumps else None,
            "transformed_direction": classify(y.tolist())["direction"],
            "transformed_top_one_energy_fraction": float(max(weights)/total) if total else None,
            "transformed_top_ten_percent_energy_fraction":
                float(sum(sorted(weights, reverse=True)[:math.ceil(len(y)/10)])/total) if total else None,
            "growth_class": "unresolved", "interpretation": "finite_window_descriptors_only"}


def integer_text(value):
    try:
        return str(value)
    except ValueError:
        # Decimal(int) is exact and does not change the process-wide int limit.
        return str(Decimal(value))


def analyze(sequence_id, raw, raw_text=None, start_index=0):
    """Keep one compact record per family/budget/window/mode plus curves."""
    available = [n for n in WINDOWS if len(raw) >= n]
    result = {"sequence_id": sequence_id, "first_index": start_index,
              "available_windows": available, "windows": [], "curves": [], "perturbations": []}
    if not available:
        result["status"] = "insufficient_terms"
        return result
    reference_n = max(available)
    try:
        reference_depth, _, _, reference_y = preprocess(raw[:reference_n])
    except (OverflowError, ValueError, FloatingPointError) as exc:
        result.update(status="unrepresentable_target", reason=type(exc).__name__)
        return result
    if not np.all(np.isfinite(reference_y)):
        result.update(status="unrepresentable_target", reason="nonfinite_target")
        return result
    with np.errstate(over="ignore", invalid="ignore"):
        finite_scale = np.isfinite(np.linalg.norm(reference_y)) and np.isfinite(np.ptp(reference_y))
    if not finite_scale:
        result.update(status="unrepresentable_target", reason="nonfinite_target_scale")
        return result
    if raw_text is None:
        raw_text = [integer_text(v) for v in raw[:reference_n]]
    cache = {}
    for n in WINDOWS:
        if n not in available:
            result["windows"].append({"N": n, "available": False, "reason": "insufficient_terms"})
            continue
        depth, reason, blockers, native_y = preprocess(raw[:n])
        w = {"N": n, "available": True,
             "preprocessing": preprocessing_profile(raw[:n], raw_text[:n], native_y, depth, reason, blockers, start_index),
             "diagnostics": diagnostics(raw[:n], native_y), "modes": {}}
        for mode in MODES:
            y = native_y if mode == "native" else reference_y[:n]
            target_depth = depth if mode == "native" else reference_depth
            w["modes"][mode] = {"log_depth": target_depth, "reference_N": reference_n,
                                  "coordinate_reference_N": reference_n if mode == MODES[2] else n,
                                  "target_scale": {"minimum": float(np.min(y)), "maximum": float(np.max(y)),
                                      "mean": float(np.mean(y)), "rms": float(np.linalg.norm(y)/math.sqrt(n))},
                                  "error_normalization": {"energy_denominator": float(np.linalg.norm(y)),
                                      "range_denominator": float(np.ptp(y)),
                                      "centered_denominator": float(np.linalg.norm(y-np.mean(y))) if np.ptp(y) else 0.0},
                                  "amplitude_scaling": {"offset": 0, "multiplier": 1},
                                  "fits": {}}
            for family in FAMILIES:
                fs = []
                for k in range(1, min(16, n//4)+1):
                    a = design(reference_n if mode == MODES[2] else n, family, k)
                    a = a[:n] if a is not None else None
                    r = solve(a, y, k)
                    fs.append(r)
                    cache[mode, family, n, k] = r
                w["modes"][mode]["fits"][family] = fs
        # Deterministic target-space perturbation, with local RMS as the scale.
        rng = np.random.default_rng(20261108+n)
        noise = rng.standard_normal(n)
        noise /= np.linalg.norm(noise)/math.sqrt(n)
        rms = float(np.linalg.norm(native_y)/math.sqrt(n))
        for k in sorted({2, min(16, n//4)}):
            for epsilon in (1e-10, 1e-6):
                perturbed = native_y + epsilon*rms*noise
                original_fits = {f: cache["native", f, n, k] for f in FAMILIES}
                changed = {f: solve(design(n, f, k), perturbed, k) for f in FAMILIES}
                baseline, altered = winners(original_fits), winners(changed)
                shifts = [abs(changed[f]["energy_error"]-r["energy_error"])
                          for f, r in original_fits.items()
                          if r["status"] == "ok" and r["energy_error"] is not None]
                result["perturbations"].append({"N": n, "k": k, "relative_rms_epsilon": epsilon,
                    "seed": 20261108+n, "target_scale_rms": rms,
                    "max_family_energy_error_change": max(shifts, default=None),
                    "baseline_winners": baseline["families"], "perturbed_winners": altered["families"],
                    "winner_overlap": (bool(set(baseline["families"]) & set(altered["families"]))
                                       if baseline["families"] and altered["families"] else None),
                    "status": "zero_target_no_perturbation" if rms == 0 else "ok"})
        result["windows"].append(w)
    for mode in MODES:
        for family in (*FAMILIES, "best_family"):
            for budget in (*range(1, 17), "expanding"):
                points = []
                for n in WINDOWS:
                    k = min(16, n//4) if budget == "expanding" else budget
                    point = {"N": n, "k": k, "error": None, "status": "unavailable_budget_or_window"}
                    if (mode, "chebyshev", n, k) in cache:
                        w = next(w for w in result["windows"] if w["N"] == n)
                        point["log_depth"] = w["modes"][mode]["log_depth"]
                        if family == "best_family":
                            point.update(winners({f: cache[mode, f, n, k] for f in FAMILIES}))
                        else:
                            r = cache[mode, family, n, k]
                            point["status"] = r["status"]
                            point["error"] = r.get("energy_error") if r.get("eligible") else None
                            point["eligible"] = r.get("eligible", False)
                    points.append(point)
                result["curves"].append({"mode": mode, "family": family, "budget": budget,
                                          "points": points, "summary": curve_summary(points)})
    result["status"] = "ok"
    return result


def histogram(values):
    counts = [0]*(len(ERROR_EDGES)-1)
    undefined = 0
    for value in values:
        if value is None:
            undefined += 1
            continue
        for i, (left, right) in enumerate(zip(ERROR_EDGES, ERROR_EDGES[1:])):
            if value >= left and (right is None or value < right):
                counts[i] += 1
                break
        else:
            raise ValueError(f"Invalid error: {value}")
    return {"edges": ERROR_EDGES, "intervals": "left_closed_right_open; last right unbounded",
            "counts": counts, "undefined": undefined, "denominator": len(values)}


def occupancy(records):
    result = {}
    for mode in MODES:
        for budget in (1, 2, "expanding"):
            for n in WINDOWS:
                points = []
                depths = collections.Counter()
                for r in records:
                    curves = [c for c in r["curves"] if c["mode"] == mode and c["family"] == "best_family" and c["budget"] == budget]
                    p = next((p for c in curves for p in c["points"] if p["N"] == n), {})
                    points.append(p.get("error"))
                    depths[str(p.get("log_depth", "unavailable"))] += 1
                result[f"{mode}/k={budget}/N={n}"] = {"error": histogram(points), "log_depth": dict(depths)}
    return result
