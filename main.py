"""Vibration trend classification and onset estimation.

Reads a UTF-8 JSON line {timestamps, values} from a .in file in
MAKEFUN_INPUT_DIR (default /input) and writes a UTF-8 JSON line
{label, onset_time} to the matching .out file in MAKEFUN_OUTPUT_DIR
(default /output). Python 3.13 standard library only.

Approach: split off low inactive floor readings; apply insufficient-data
rules A/B; drop isolated glitches (a run of >=2 elevated readings is a
spike, not a glitch); find the departure in 5-reading window medians
(log scale) against a robust baseline; classify the post-onset shape
into sustained_rise / step_stable / spike_recovery; refine onset from
the reading-level transition (breakpoint fit for rises); gate the
result with the confirmation rules and rule C.
"""

import json
import math
import os
import statistics

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")


def _median(xs):
    return statistics.median(xs)


def _pct(xs, q):
    s = sorted(xs)
    if not s:
        return 0.0
    i = q * (len(s) - 1)
    lo = int(i)
    hi = min(lo + 1, len(s) - 1)
    f = i - lo
    return s[lo] * (1.0 - f) + s[hi] * f


def _flat_p90p10(vals):
    """p90-p10 of 5-reading window medians (log) -- flatness of a cluster."""
    if len(vals) < 10:
        return 0.0
    y = [math.log(v) for v in vals]
    ws = 5
    w = max(1, len(y) // ws)
    meds = []
    for k in range(w):
        seg = y[k * ws:(k + 1) * ws]
        if seg:
            meds.append(_median(seg))
    if len(meds) < 2:
        return 0.0
    return _pct(meds, 0.9) - _pct(meds, 0.1)


def _floor_split(t, v):
    """Return the floor threshold, or None when there is no floor level.

    The floor is the largest multiplicative gap in the sorted values whose
    lower end sits well below the active level (98th percentile). Guards
    stop a real step or spike from being mistaken for a floor.
    """
    sv = sorted(v)
    ref = _pct(sv, 0.98)
    best_gap = 0.0
    best_thr = None
    for a, b in zip(sv, sv[1:]):
        if a > 0 and a < 0.5 * ref and b / a > best_gap:
            best_gap = b / a
            best_thr = a
    if best_gap < 1.4 or best_thr is None:
        return None
    act = [(t[j], v[j]) for j in range(len(t)) if v[j] > best_thr]
    low = [(t[j], v[j]) for j in range(len(t)) if v[j] <= best_thr]
    if not act or not low:
        return None
    # A floor must be a substantial share, and the active cluster real.
    if len(low) < 0.10 * len(t) or len(act) < 5:
        return None
    # Step guard: the low cluster may be a pre-step active level when it
    # never recurs after the first high reading, the high cluster spans
    # >=14 days with >=7 readings, is at least half as numerous as the
    # low cluster, and is internally flat (no second jump inside it).
    t_first_high = act[0][0]
    t_last_low = low[-1][0]
    span = act[-1][0] - act[0][0]
    if (t_last_low <= t_first_high + 1.0 and span >= 14.0 and len(act) >= 7
            and len(act) >= 0.5 * len(low)
            and _flat_p90p10([x[1] for x in act]) < 0.60):
        return None
    # Bump guard: a contiguous high block with low readings after it is a
    # spike/bump, not the active level above a floor. Scattered active
    # readings (few actives among many floor readings) are not contiguous,
    # so the floor split stands for them (rule A cases).
    t_last_high = act[-1][0]
    low_after = any(x[0] > t_last_high for x in low)
    if low_after:
        in_block = [x for x in low if t_first_high <= x[0] <= t_last_high]
        if len(in_block) <= 0.35 * len(act):
            return None
    return best_thr


def _glitch_clean(act):
    """Drop isolated glitches. A reading is a glitch only when BOTH
    immediate neighbours sit near the local level while it jumps far
    away; a run of >=2 elevated readings is a spike, not a glitch."""
    av = [x[1] for x in act]
    out = []
    for j in range(len(av)):
        nb = []
        if j > 0:
            nb.append(av[j - 1])
        if j < len(av) - 1:
            nb.append(av[j + 1])
        if not nb:
            out.append(act[j])
            continue
        m = _median(nb)
        if av[j] > 2.5 * m or av[j] < 0.4 * m:
            continue
        out.append(act[j])
    return out


def _windows(ta, y, ws):
    """Window medians (log) and centres; the last window takes the
    remainder so no trailing readings are dropped."""
    n = len(ta)
    if n == 0:
        return [], []
    w = max(1, (n + ws - 1) // ws)
    meds = []
    centers = []
    for k in range(w):
        a = k * ws
        b = min(n, (k + 1) * ws)
        if b - a < 1:
            continue
        meds.append(_median(y[a:b]))
        centers.append(_median(ta[a:b]))
    return meds, centers


def _rule_c(ta, y, b0, meds):
    """Rule C: a clear upward departure only at the very end with 2-5
    elevated active readings and under 7 days from the midpoint between
    the last pre-departure reading and the first elevated tail reading.
    Returns a reason string, or None."""
    n = len(ta)
    j = n - 1
    while j >= 0 and y[j] > b0 + 0.15:
        j -= 1
    tail = y[j + 1:]
    if not (2 <= len(tail) <= 5):
        return None
    if not all(z > b0 + 0.20 for z in tail):
        return None
    if _median(tail) <= b0 + 0.35:
        return None
    pre_ts = ta[j] if j >= 0 else ta[0]
    first_ts = ta[j + 1]
    span_c = ta[-1] - (pre_ts + first_ts) / 2.0
    if span_c >= 7.0:
        return None
    # Not a decaying restart transient: the last tail reading is still up.
    if len(tail) >= 3 and tail[-1] < 0.7 * max(tail):
        return None
    # Not a return to an earlier high regime.
    if len(meds) > 1:
        pre_max = max(meds[:-1])
        if pre_max > b0 + 0.25 and abs(pre_max - _median(tail)) < 0.25:
            return None
    return "tail K=%d span_c=%.1f" % (len(tail), span_c)


def _refine_onset(ta, y, b0, wstar, ws, centers, search_back=False):
    """Onset from the departure window: blend its centre with the
    reading-level midpoint (boundary between the last sub-threshold and
    first supra-threshold reading). A window spanning a large sampling
    gap trusts the midpoint alone; for steps the search reaches one
    window back at a higher threshold (pre-step readings are flat, so
    there is no drift false-trigger risk)."""
    n = len(ta)
    center = centers[wstar] if wstar < len(centers) else ta[-1]
    start = max(0, (wstar - 1) * ws) if search_back else wstar * ws
    thr = b0 + 0.18 if search_back else b0 + 0.12
    mid = None
    for i in range(start, min(n, (wstar + 1) * ws)):
        if y[i] > thr:
            nxt = y[i:min(n, i + 5)]
            if len(nxt) >= 3 and _median(nxt) > thr:
                mid = (ta[i - 1] + ta[i]) / 2.0 if i > 0 else ta[0]
                break
    if mid is None:
        return center
    seg = ta[wstar * ws:min(n, (wstar + 1) * ws)]
    maxgap = max((seg[k + 1] - seg[k] for k in range(len(seg) - 1)),
                 default=0.0)
    if maxgap > 3.0:
        return mid
    return 0.35 * center + 0.65 * mid


def _breakpoint_readings(ta, y, b0, latest):
    """Best flat-then-linear breakpoint (reading level) at or before
    `latest`. Candidates and fit points are subsampled so large series
    stay fast. Returns the onset time, or None."""
    n = len(ta)
    cand = [ta[k] for k in range(n) if ta[0] + 5.0 <= ta[k] <= latest]
    if not cand:
        return None
    if len(cand) > 100:
        step = len(cand) / 100.0
        cand = [cand[int(i * step)] for i in range(100)]
    # Subsample the fit points (at most 400) for speed.
    if n > 400:
        step = n / 400.0
        idx = [int(i * step) for i in range(400)]
        pts = [(ta[k], y[k] - b0) for k in idx]
    else:
        pts = [(ta[k], y[k] - b0) for k in range(n)]
    best = None
    for o in cand:
        post = [(t - o, q) for (t, q) in pts if t >= o]
        pre = [q for (t, q) in pts if t < o]
        if len(post) < 8 or len(pre) < 5:
            continue
        den = sum(p * p for p, _ in post)
        if den <= 0:
            continue
        s2 = sum(p * q for p, q in post) / den
        if s2 <= 0.001:
            continue
        sse = sum((q - s2 * p) ** 2 for p, q in post)
        sse += sum(q * q for q in pre)
        if best is None or sse < best[0]:
            best = (sse, o)
    return best[1] if best else None


def _breakpoint_windows(meds, centers, b0, latest):
    """Best flat-then-linear breakpoint on window medians at or before
    `latest`. Candidates are subsampled so large series stay fast."""
    w = len(meds)
    if w < 4:
        return None
    cand = [k for k in range(1, w)
            if centers[0] + 5.0 <= centers[k] <= latest]
    if not cand:
        return None
    if len(cand) > 100:
        step = len(cand) / 100.0
        cand = [cand[int(i * step)] for i in range(100)]
    best = None
    for wi in cand:
        o = centers[wi]
        pre = [m - b0 for m in meds[:wi]]
        post = [(centers[k] - o, meds[k] - b0) for k in range(wi, w)]
        if len(post) < 3 or len(pre) < 2:
            continue
        den = sum(p * p for p, _ in post)
        if den <= 0:
            continue
        s2 = sum(p * q for p, q in post) / den
        if s2 <= 0.001:
            continue
        sse = sum((q - s2 * p) ** 2 for p, q in post)
        sse += sum(q * q for q in pre)
        if best is None or sse < best[0]:
            best = (sse, o)
    return best[1] if best else None


def classify(t, v):
    """Return (label, onset_time or None)."""
    n_in = len(t)
    if n_in < 4:
        return ("insufficient_data", None)
    thr = _floor_split(t, v)
    act = [(t[j], v[j]) for j in range(n_in) if thr is None or v[j] > thr]
    # Rule A: fewer than 15 active readings.
    if len(act) < 15:
        return ("insufficient_data", None)
    # Rule B: active span under 14 days (full active timestamps).
    if act[-1][0] - act[0][0] < 14.0:
        return ("insufficient_data", None)
    clean = _glitch_clean(act)
    ta = [x[0] for x in clean]
    va = [x[1] for x in clean]
    y = [math.log(x) for x in va]
    n = len(ta)
    if n < 15:
        return ("insufficient_data", None)
    ws = 5 if n >= 40 else 3
    meds, centers = _windows(ta, y, ws)
    W = len(meds)
    if W == 0:
        return ("no_change", None)
    b0 = _pct(meds, 0.25)
    d = [m - b0 for m in meds]
    # Departure: first window whose median departs and persists, or a
    # single very strong window; fall back to a strong reading-level
    # test for short spikes diluted across windows.
    wstar = None
    for w in range(W):
        nxt3 = d[w + 1:w + 4]
        if d[w] > 0.15 and (sum(1 for z in nxt3 if z > 0.15) >= 2
                            or (w >= W - 2 and d[w] > 0.25)
                            or d[w] > 0.50):
            wstar = w
            break
    if wstar is None:
        for i in range(n):
            if y[i] > b0 + 0.30:
                nxt = y[i:min(n, i + 8)]
                if sum(1 for z in nxt if z > b0 + 0.30) >= 3:
                    wstar = i // ws
                    break
    if wstar is None:
        c = _rule_c(ta, y, b0, meds)
        if c:
            return ("insufficient_data", None)
        return ("no_change", None)
    if wstar >= W:
        wstar = W - 1
    # Recurring-levels guard: pre-onset window medians vary too much for
    # a stable baseline, so the "change" is recurring operating levels.
    pre_meds = meds[:wstar]
    if len(pre_meds) >= 3 and (max(pre_meds) - min(pre_meds)) > 0.55:
        return ("no_change", None)
    post = meds[wstar:]

    def _m3(a):
        return _median(a) if a else b0

    E = _m3(post[:2])
    L = _m3(post[-2:])
    mid = post[len(post) // 3:2 * len(post) // 3 + 1] if len(post) >= 3 \
        else post
    M = _m3(mid)
    # Slope of the post-onset window medians (log per day).
    slope = 0.0
    if len(post) >= 3:
        xs = centers[wstar:]
        ys = post
        mx = sum(xs) / len(xs)
        my = sum(ys) / len(ys)
        den = sum((x - mx) ** 2 for x in xs)
        if den > 0:
            slope = sum((xs[k] - mx) * (ys[k] - my)
                        for k in range(len(xs))) / den
    onset = _refine_onset(ta, y, b0, wstar, ws, centers)
    label = None
    if ((L - E > 0.25 and L - b0 > 0.25)
            or (L - E > 0.12 and L - M > 0.04 and slope > 0.0015)):
        label = "sustained_rise"
    elif E - b0 > 0.25 and L - b0 < 0.40 and E - L > 0.20:
        label = "spike_recovery"
    elif abs(L - M) <= 0.25 and M - b0 > 0.10 and L - b0 > 0.10:
        label = "step_stable"
    if label is None:
        # Reading-level spike check: a short spike can be diluted in
        # window medians; look at the top consecutive readings early in
        # the post region against the late (recovered) level.
        post_idx = [k for k in range(n) if ta[k] >= centers[wstar]]
        if len(post_idx) >= 10:
            cut = post_idx[0] + int(0.67 * (post_idx[-1] - post_idx[0]))
            early = [k for k in post_idx if ta[k] <= cut]
            late = [k for k in post_idx if ta[k] > cut]
            if len(early) >= 5 and len(late) >= 3:
                top5 = sorted(early, key=lambda k: y[k], reverse=True)[:5]
                peak = _median([y[k] for k in top5])
                span5 = (max(ta[k] for k in top5)
                         - min(ta[k] for k in top5))
                end_level = _median([y[k] for k in late])
                if (peak - b0 > 0.30 and end_level - b0 < 0.35
                        and peak - end_level > 0.25 and span5 < 14.0):
                    label = "spike_recovery"
    if label is None:
        c = _rule_c(ta, y, b0, meds)
        if c:
            return ("insufficient_data", None)
        return ("no_change", None)
    if label == "step_stable":
        # Steps have flat pre-onset readings, so the transition can be
        # located one window earlier without the drift false-trigger
        # risk that rises carry.
        onset = _refine_onset(ta, y, b0, wstar, ws, centers,
                               search_back=True)
    if label == "sustained_rise" and slope < 0.015:
        # Slow rise: level-threshold detection lags badly; the
        # reading-level breakpoint fits the onset far better.
        bp = _breakpoint_readings(ta, y, b0, centers[wstar])
        if bp is not None:
            onset = bp
    elif label == "sustained_rise":
        # Fast rise: threshold detection still lags a few days; nudge
        # the onset earlier with a window-median breakpoint, lightly
        # weighted so pre-onset drift cannot drag it far.
        bp = _breakpoint_windows(meds, centers, b0, centers[wstar])
        if bp is not None:
            onset = 0.7 * onset + 0.3 * bp
    # Confirmation: >=6 readings strictly before onset spanning >=10
    # days, and >=7 at/after onset spanning >=14 days.
    pre_idx = [k for k in range(n) if ta[k] < onset]
    post_idx = [k for k in range(n) if ta[k] >= onset]
    ok_pre = len(pre_idx) >= 6 and (onset - ta[0] >= 10.0)
    ok_post = len(post_idx) >= 7 and (ta[-1] - onset >= 14.0)
    if not (ok_pre and ok_post):
        c = _rule_c(ta, y, b0, meds)
        if c:
            return ("insufficient_data", None)
        return ("no_change", None)
    onset = min(max(onset, ta[0]), ta[-1])
    return (label, onset)


def _process_one(in_path, out_path):
    """Read one .in file, classify, write the matching .out file."""
    try:
        with open(in_path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        t = [float(x) for x in data["timestamps"]]
        v = [float(x) for x in data["values"]]
    except Exception:
        label, onset = "insufficient_data", None
    else:
        try:
            label, onset = classify(t, v)
        except Exception:
            label, onset = "no_change", None
    if label not in LABELS:
        label, onset = "no_change", None
    if label in ("sustained_rise", "step_stable", "spike_recovery"):
        if onset is None:
            onset = float(t[0]) if t else 0.0
    else:
        onset = None
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    try:
        names = sorted(os.listdir(in_dir))
    except OSError:
        return
    for name in names:
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        _process_one(os.path.join(in_dir, name),
                     os.path.join(out_dir, stem + ".out"))


if __name__ == "__main__":
    main()
