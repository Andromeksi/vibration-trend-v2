"""Vibration trend classification and onset estimation (v2).

Design (linear space throughout -- no log transform, no value-gap split):
  1. A 70th-percentile filter (centred, 7 readings) tracks the upper
     operating level and suppresses isolated glitches.
  2. Floor (inactive) readings are masked where the filtered level falls
     below 12% of the series median, with a block-coherence check so a
     genuine low level between two different regimes is not masked.
  3. Rules A/B (active count / active span) are applied first.
  4. Change detection: a sliding two-window median-difference test
     (8 readings before vs 8 after, IQR scale, z >= 4 and >= 12%
     relative elevation). The strongest split wins.
  5. Onset: walk back from the split to the last reading at the early
     baseline level; the onset is the first elevated reading after it.
  6. Confirmation (6 pre / 10 days, 7 post / 14 days) else rule C ->
     insufficient_data. Shape from post-onset behaviour: still climbing
     -> sustained_rise; recovered most of the elevation -> spike_recovery;
     otherwise step_stable.
Deterministic: no randomness, no clock, no network, stdlib only.
"""

import json
import os
import sys
from bisect import insort

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")

# --- small robust helpers (linear space) -----------------------------------

def med_sorted(s):
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return float(s[m])
    return 0.5 * (s[m - 1] + s[m])


def med(vals):
    return med_sorted(sorted(vals))


def mad(vals, centre):
    return med([abs(x - centre) for x in vals])


def pct_filter(values, k=7, pct=0.70):
    """Centred percentile filter; suppresses isolated glitches and tracks
    the upper operating level when levels recur."""
    n = len(values)
    half = k // 2
    out = []
    for i in range(n):
        lo = i - half
        if lo < 0:
            lo = 0
        hi = i + half + 1
        if hi > n:
            hi = n
        w = sorted(values[lo:hi])
        idx = int(pct * len(w))
        if idx >= len(w):
            idx = len(w) - 1
        out.append(w[idx])
    return out


def pct_filter_active(values, mask, k=7, pct=0.70):
    """Percentile filter computed over ACTIVE readings only: for each
    unmasked reading, the pct-th percentile of the raw values of the k
    nearest unmasked readings. Floor readings never enter a window, so
    no edge dip appears where an active stretch resumes after a floor
    block. Returns a full-length list (None at masked positions)."""
    n = len(values)
    idx = [i for i in range(n) if not mask[i]]
    out = [None] * n
    m = len(idx)
    half = k // 2
    for pos, i in enumerate(idx):
        lo = pos - half
        if lo < 0:
            lo = 0
        hi = pos + half + 1
        if hi > m:
            hi = m
        w = sorted(values[idx[j]] for j in range(lo, hi))
        q = int(pct * len(w))
        if q >= len(w):
            q = len(w) - 1
        out[i] = w[q]
    return out


def floor_mask(raw, f):
    """True where the reading is floor (inactive). The mask is decided on
    RAW values (a filtered value smears floor-block edges and leaks floor
    readings into the active set); levels for the coherence check come
    from the filtered series. An interior run is unmasked when the levels
    on both sides differ a lot and the run itself is not far below the
    lower side (a real low level, not floor)."""
    n = len(raw)
    if n == 0:
        return []
    level = med(raw)
    thr = 0.12 * level
    cand = [x < thr for x in raw]
    mask = cand[:]
    # Gather runs, merging ones separated by gaps of <= 3 readings: a
    # lone glitch inside a floor block must not split it, or the
    # coherence check would read the block's own interior as the
    # "other side" and unmask the whole block.
    runs = []
    i = 0
    while i < n:
        if not cand[i]:
            i += 1
            continue
        j = i
        while j < n and cand[j]:
            j += 1
        if runs and i - runs[-1][1] <= 3:
            runs[-1][1] = j
        else:
            runs.append([i, j])
        i = j
    for a, b in runs:
        if a > 0 and b < n:
            before = med(f[max(0, a - 5):a])
            after = med(f[b:min(n, b + 5)])
            run = med(f[a:b])
            lo = before if before < after else after
            hi = after if before < after else before
            if lo > 0 and hi / lo > 2.5 and run > 0.10 * lo:
                for k in range(a, b):
                    mask[k] = False
    return mask


# --- change detection: sliding median-difference test ----------------------

def detect(f, w=8, z_min=4.0, rel_min=0.12):
    """Return (z, split_index) of the strongest upward departure, or None.
    Split s compares f[s-w:s] with f[s:s+w]. The scale is the robust
    noise from consecutive differences (insensitive to a trend inside
    the window, unlike a plain IQR)."""
    n = len(f)
    if n < 2 * w:
        return None
    before = sorted(f[0:w])
    after = sorted(f[w:2 * w])
    best = None
    for s in range(w, n - w + 1):
        mb = med_sorted(before)
        ma = med_sorted(after)
        if mb > 0:
            diffs = []
            for k in range(s - w, s + w - 1):
                diffs.append(abs(f[k + 1] - f[k]))
            sig = 1.4826 * med(diffs) / 1.41421356
            if sig < 0.02 * mb:
                sig = 0.02 * mb
            if sig < 1e-12:
                sig = 1e-12
            rel = (ma - mb) / mb
            z = (ma - mb) / sig
            if rel >= rel_min and z >= z_min:
                if best is None or z > best[0]:
                    best = (z, s)
        if s < n - w:
            before.remove(f[s - w])
            insort(before, f[s])
            after.remove(f[s])
            insort(after, f[s + w])
    return best


# --- one case ---------------------------------------------------------------

def classify(timestamps, values):
    n = len(values)
    f = pct_filter(values)
    mask = floor_mask(values, f)
    # detection series: percentile-filtered over active readings only
    fact = pct_filter_active(values, mask)
    ta = []
    fa = []
    for i in range(n):
        if not mask[i]:
            ta.append(timestamps[i])
            fa.append(fact[i])
    # rules A / B on active readings (glitches count: they are not floor)
    if len(ta) < 15:
        return ("insufficient_data", None)
    if ta[-1] - ta[0] < 14.0:
        return ("insufficient_data", None)

    # early baseline from the first quarter of active readings
    kbase = len(fa) // 4
    if kbase < 6:
        kbase = 6
    if kbase > len(fa):
        kbase = len(fa)
    base_vals = fa[:kbase]
    base = med(base_vals)
    sig = 1.4826 * mad(base_vals, base)
    if sig < 0.02 * abs(base):
        sig = 0.02 * abs(base)
    if sig < 1e-12:
        sig = 1e-12
    thresh = base + 2.0 * sig

    found = None
    if len(fa) > 200:
        # Dense series: thin to ~200 points for detection (an 8-reading
        # window would otherwise span minutes and see no level change),
        # then map the split time back onto the full series.
        step = len(fa) // 200
        thin_t = ta[::step]
        thin_f = fa[::step]
        got = detect(thin_f)
        if got is not None:
            _z, s_thin = got
            split_time = thin_t[s_thin]
            lo = 0
            hi = len(ta)
            while lo < hi:
                mid = (lo + hi) // 2
                if ta[mid] < split_time:
                    lo = mid + 1
                else:
                    hi = mid
            found = (_z, lo)
    else:
        found = detect(fa)
    if found is None:
        return ("no_change", None)
    _z, split = found

    # onset: walk back from the split on RAW values (the percentile
    # filter smears edges by a few readings) to the last reading at the
    # early baseline, then advance to the first SUSTAINED elevation
    # (the reading itself and the median of the next 3 raw readings
    # above the line -- a lone noisy reading is not an onset).
    raw_active = [values[i] for i in range(n) if not mask[i]]
    j = split
    while j > 0 and raw_active[j - 1] > thresh:
        j -= 1
    onset_idx = split
    limit = split + 200
    if limit > len(raw_active):
        limit = len(raw_active)
    while j < limit:
        if raw_active[j] > thresh and med(raw_active[j:j + 3]) > thresh:
            onset_idx = j
            break
        j += 1
    if onset_idx <= 0:
        onset_idx = split

    # confirmation, with fallback to the split point if the walk-back
    # landed too early to confirm
    def confirmed(idx):
        pre_t = [x for x in ta[:idx]]
        post_t = ta[idx:]
        if len(pre_t) < 6 or len(post_t) < 7:
            return False
        if pre_t[-1] - pre_t[0] < 10.0:
            return False
        if post_t[-1] - post_t[0] < 14.0:
            return False
        return True

    if not confirmed(onset_idx):
        if confirmed(split):
            onset_idx = split
        else:
            # unconfirmed change: a tail that returns to baseline is a
            # transient (no change); anything else is insufficient_data
            post = fa[onset_idx:]
            if len(post) >= 2 and post[-1] <= thresh and post[-2] <= thresh:
                return ("no_change", None)
            return ("insufficient_data", None)

    onset = ta[onset_idx]
    pre = fa[:onset_idx]
    post = fa[onset_idx:]
    # pre-change level: median of the 10 days before onset
    pre_level = base
    pre_win = [fa[i] for i in range(onset_idx)
               if ta[i] >= onset - 10.0]
    if len(pre_win) >= 4:
        pre_level = med(pre_win)

    m = len(post)
    # early level: second quarter of the post segment (past the
    # transition itself, so a finite ramp reads as a step); late level:
    # last quarter (still climbing -> rise).
    q1 = m // 4
    q2 = m // 2
    q3 = (3 * m) // 4
    early_post = med(post[q1:q2]) if q2 > q1 else med(post[:1])
    late_post = med(post[q3:]) if m - q3 >= 1 else med(post[-1:])
    srt = sorted(post)
    peak = srt[int(0.90 * (len(srt) - 1))]

    if late_post > 1.25 * early_post and late_post > 1.2 * pre_level:
        return ("sustained_rise", onset)
    if peak > pre_level and (peak - late_post) > 0.45 * (peak - pre_level):
        return ("spike_recovery", onset)
    return ("step_stable", onset)


# --- driver: every .in in MAKEFUN_INPUT_DIR -> matching .out ---------------

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(fn for fn in os.listdir(in_dir) if fn.endswith(".in"))
    for fn in names:
        stem = fn[:-3]
        with open(os.path.join(in_dir, fn), "r", encoding="utf-8") as fh:
            case = json.loads(fh.read())
        label, onset = classify(case["timestamps"], case["values"])
        out = {"label": label,
               "onset_time": (None if onset is None else round(float(onset), 4))}
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(json.dumps(out, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
