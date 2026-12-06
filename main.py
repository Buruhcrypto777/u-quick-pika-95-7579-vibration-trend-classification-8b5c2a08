"""Vibration trend classification and onset estimation.

Approach
--------
1. Floor detection: inactive periods log near-zero readings.  The largest
   gap in the sorted log10 values (lower 85%) marks a floor cluster, accepted
   only when it is a small fraction of the readings and clearly below the
   active median, so real low baselines are never mistaken for a floor.
2. Glitch removal: an interior active reading whose log value jumps away
   from *both* neighbours while the neighbours agree is a sensor glitch and
   is dropped (two passes).
3. Rules A / B first: fewer than 15 active readings, or an active span
   under 14 days, is insufficient_data no matter what the shape looks like.
4. Baseline: a rolling median (window 5) of the log values smooths noise
   while keeping step edges sharp.  L0 is the median of the trimmed first
   quarter; the trigger threshold is the 75th percentile of that trimmed
   window plus 0.06 dex.
5. Episodes are contiguous runs above the threshold lasting >= 2 days (or
   reaching the end).  Each episode is classified:
     * spike_recovery when the peak is well above L0, the tail has returned
       close to L0, and a sustained elevated run is followed by a sustained
       recovery run;
     * otherwise sustained_rise when the post-onset level keeps climbing
       (last third of the post-onset median well above the first third),
       else step_stable.
   An episode whose onset is too early to confirm (fewer than 6 pre-onset
   readings) is skipped in favour of a later episode.
6. Onset refinement: the smoothed series lags a step by a few readings, so
   from the episode start we walk back to the earliest reading whose raw
   value and the next two all exceed (max of the first three raw values of
   the episode) - 0.03 dex; this recovers the true start of a step or rise
   without overshooting into an earlier operating regime.
7. Confirmation: >= 6 pre-onset readings spanning >= 10 days and >= 7
   post-onset readings spanning >= 14 days, otherwise insufficient_data
   (a tail-only departure is rule C / ambiguous, never guessed).

Pure standard library, deterministic, O(n log n).
"""

import json
import math
import os
import sys


def median(a):
    a = sorted(a)
    n = len(a)
    return a[n // 2] if n % 2 else 0.5 * (a[n // 2 - 1] + a[n // 2])


def pct(a, p):
    a = sorted(a)
    n = len(a)
    if n == 1:
        return a[0]
    k = (n - 1) * p
    f = int(k)
    c = min(f + 1, n - 1)
    return a[f] + (a[c] - a[f]) * (k - f)


def roll_med(a, w):
    h = w // 2
    m = len(a)
    out = []
    for i in range(m):
        lo = max(0, i - h)
        hi = min(m, i + h + 1)
        out.append(median(a[lo:hi]))
    return out


def classify(t, v):
    n = len(t)
    if n < 4:
        return "insufficient_data", None
    lv = []
    for x in v:
        lv.append(math.log10(x) if x > 0 else math.log10(1e-12))
    order = sorted(range(n), key=lambda i: lv[i])
    slv = [lv[i] for i in order]
    lim = max(1, int(0.85 * n))
    best_gap, best_j = 0.0, -1
    for j in range(min(lim, n - 1)):
        g = slv[j + 1] - slv[j]
        if g > best_gap:
            best_gap, best_j = g, j
    floor = set()
    if best_gap >= 0.15 and best_j >= 0:
        cl = order[:best_j + 1]
        f = len(cl) / n
        r_med = median([v[i] for i in cl]) / median([v[i] for i in order[best_j + 1:]])
        t0, t1 = t[0], t[-1]
        in_first = any(t[i] <= t0 + (t1 - t0) / 3 for i in cl)
        in_last = any(t[i] >= t0 + 2 * (t1 - t0) / 3 for i in cl)
        if f <= 0.55 and (r_med <= 0.2 or (r_med <= 0.35 and in_first and in_last)):
            floor = set(cl)
    act = [i for i in range(n) if i not in floor]
    if len(act) < 15:
        return "insufficient_data", None
    if t[act[-1]] - t[act[0]] < 14:
        return "insufficient_data", None
    la = [lv[i] for i in act]
    gl = set()
    for _ in range(2):
        for k in range(1, len(act) - 1):
            if k in gl:
                continue
            a, b, c = la[k - 1], la[k], la[k + 1]
            if abs(b - a) > 0.45 and abs(b - c) > 0.45 and abs(a - c) < 0.25:
                gl.add(k)
    clean = [k for k in range(len(act)) if k not in gl]
    ta = [t[act[k]] for k in clean]
    va = [lv[act[k]] for k in clean]
    m = len(ta)
    if m < 10:
        return "insufficient_data", None
    sm = roll_med(va, 5)
    q = max(6, m // 4)
    pre = sorted(sm[:q])
    trim = pre[:max(1, int(len(pre) * 0.8))]
    L0 = median(trim)
    env = pct(trim, 0.75)
    thr = env + 0.06
    eps = []
    i = 0
    while i < m:
        if sm[i] > thr:
            j = i
            while j + 1 < m and sm[j + 1] > thr:
                j += 1
            eps.append((i, j))
            i = j + 1
        else:
            i += 1
    cands = [(a, b) for (a, b) in eps if (ta[b] - ta[a] >= 2.0 or b == m - 1)]
    if not cands:
        return "no_change", None
    L1 = median(sm[-q:])
    for ci, (a0, b0) in enumerate(cands):
        post_lev = max(va[a0:min(m, a0 + 3)])
        bar = post_lev - 0.03
        best_j = a0
        j = a0
        while j >= max(0, a0 - 15):
            if j + 2 < m and va[j] > bar and va[j + 1] > bar and va[j + 2] > bar:
                best_j = j
            j -= 1
        onset = ta[best_j]
        peak90 = pct(sm[a0:], 0.9)
        elev = []
        k = a0
        dips = 0
        while k < m:
            if sm[k] > L0 + 0.12:
                elev.append(k)
                dips = 0
            elif elev and dips == 0:
                dips = 1
            elif elev:
                break
            k += 1
        spike = False
        if peak90 > L0 + 0.12 and L1 <= L0 + 0.15 and peak90 > L1 + 0.08 and elev:
            e_span = ta[elev[-1]] - ta[elev[0]]
            rec = [k for k in range(elev[-1] + 1, m) if sm[k] <= L0 + 0.15]
            if len(elev) >= 5 and e_span >= 2.0 and len(rec) >= 5 and (ta[rec[-1]] - ta[rec[0]]) >= 2.0:
                spike = True
        if spike:
            label = "spike_recovery"
        elif L1 > L0 + 0.06:
            pn = m - a0
            P1 = median(sm[a0:a0 + max(1, pn // 3)])
            P3 = median(sm[m - max(1, pn // 3):])
            label = "sustained_rise" if (P3 - P1) > 0.05 else "step_stable"
        else:
            continue
        pre2 = [k for k in range(m) if ta[k] < onset]
        post = [k for k in range(m) if ta[k] >= onset]
        if len(pre2) < 6 or (ta[pre2[-1]] - ta[0]) < 10:
            if ci != len(cands) - 1:
                continue
            return "insufficient_data", None
        if len(post) < 7 or (ta[-1] - onset) < 14:
            return "insufficient_data", None
        # Safety: the onset must always lie inside the input time range.
        onset = min(max(onset, ta[0]), ta[-1])
        return label, onset
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            case = json.load(fh)
        label, onset = classify(case["timestamps"], case["values"])
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as fh:
            fh.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


if __name__ == "__main__":
    main()
