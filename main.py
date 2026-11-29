import sys, os, json, math
from statistics import median

def med(a):
    return median(a) if a else 0.0

def linfit_slope(xs, ys):
    n = len(xs)
    if n < 3:
        return 0.0
    mx = sum(xs) / n; my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs); sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    return sxy / sxx if sxx > 0 else 0.0

def _floor_ok(y, t, lo, hi):
    # is the low cluster a floor (inactive) rather than a pre-step level?
    if not lo or not hi:
        return False
    if 10 ** med([y[j] for j in lo]) >= 0.25:
        return False
    ratio = med([y[j] for j in hi]) - med([y[j] for j in lo])
    lspan = t[lo[-1]] - t[lo[0]] if len(lo) > 1 else 0.0
    ov = 0.0
    if lspan > 0:
        ov = (min(t[lo[-1]], t[hi[-1]]) - max(t[lo[0]], t[hi[0]])) / lspan
    return ratio >= 1.0 or ov >= 0.3

def classify(t, v):
    n = len(t)
    y = [math.log10(x) for x in v]
    # --- active vs floor: a large log-gap in the lower 55% of sorted values,
    # accepted only if it is a floor: either the upper cluster is >=10x the
    # lower one, or the low readings are interleaved in time with the high
    # ones (a plain step's low cluster is contiguous in time and <10x). ---
    s = sorted(y); thr = None
    cands = []
    for i in range(n - 1):
        if i + 1 <= 0.55 * n:
            g = s[i + 1] - s[i]
            if g >= 0.35:
                cands.append((g, (s[i] + s[i + 1]) / 2.0))
    cands.sort(reverse=True)
    for g, th in cands:
        lo = [j for j in range(n) if y[j] < th]; hi = [j for j in range(n) if y[j] >= th]
        if _floor_ok(y, t, lo, hi):
            thr = th
            break
    if thr is None:
        # 2-means on log values: catches a floor cluster with no clean gap
        # (values bridging the gap, as in dev-7)
        ys = sorted(y)
        c0, c1 = ys[n // 4], ys[3 * n // 4]
        for _ in range(20):
            a0 = [vv for vv in y if abs(vv - c0) <= abs(vv - c1)]
            a1 = [vv for vv in y if abs(vv - c0) > abs(vv - c1)]
            if not a0 or not a1:
                break
            n0, n1 = sum(a0) / len(a0), sum(a1) / len(a1)
            if abs(n0 - c0) < 1e-9 and abs(n1 - c1) < 1e-9:
                c0, c1 = n0, n1
                break
            c0, c1 = n0, n1
        if c1 - c0 >= 0.4:
            th = (c0 + c1) / 2.0
            lo = [j for j in range(n) if y[j] < th]; hi = [j for j in range(n) if y[j] >= th]
            if _floor_ok(y, t, lo, hi):
                thr = th
    if thr is None:
        act = list(range(n))
    else:
        act = [i for i in range(n) if y[i] >= thr]
    # an all-very-low series is floor only: no active baseline exists
    if max(v) < 0.2:
        return ('insufficient_data', None)
    ta = [t[i] for i in act]; ya = [y[i] for i in act]
    na = len(ta)
    if na < 15 or ta[-1] - ta[0] < 14.0:
        return ('insufficient_data', None)
    # --- glitch removal (keep timestamps in ta/ya for rules A/B/C) ---
    keep = [True] * na
    for i in range(na):
        if 0 < i < na - 1:
            if abs(ya[i - 1] - ya[i + 1]) < 0.25 and abs(ya[i] - med([ya[i - 1], ya[i + 1]])) > 0.45:
                keep[i] = False
        elif i == 0 and na > 2:
            if abs(ya[1] - ya[2]) < 0.25 and abs(ya[0] - med([ya[1], ya[2]])) > 0.5:
                keep[i] = False
        elif i == na - 1 and na > 2:
            if abs(ya[-2] - ya[-3]) < 0.25 and abs(ya[-1] - med([ya[-2], ya[-3]])) > 0.5:
                keep[i] = False
    tc = [ta[i] for i in range(na) if keep[i]]
    yc = [ya[i] for i in range(na) if keep[i]]
    nc = len(tc)
    if nc < 15:
        return ('insufficient_data', None)
    # --- spike scan (linear): runs of the rolling-median series above an
    # early baseline, followed by a recovery segment back near baseline.
    # Recovery points are screened on a coarse grid with prefix-sum means,
    # then verified with medians, so long runs stay linear-time. ---
    ps = [0.0]
    for vv in yc:
        ps.append(ps[-1] + vv)
    def seg_mean(a, b):
        return (ps[b] - ps[a]) / (b - a) if b > a else 0.0
    sm = []
    for i in range(nc):
        lo = max(0, i - 2); hi = min(nc, i + 3)
        sm.append(med(yc[lo:hi]))
    base0 = med(sm[:max(6, nc // 4)])
    spike = None  # (peak_excess, k, r)
    i = 0
    while i < nc:
        if sm[i] > base0 + 0.08:
            a = i
            while i < nc and sm[i] > base0 + 0.04:
                i += 1
            b = i  # run [a, b); recovery point r is scanned inside it
            if b - a >= 4 and tc[b - 1] - tc[a] >= 2.0 and a >= 6 and tc[a] - tc[0] >= 10.0:
                if tc[-1] - tc[a] >= 14.0:
                    pre = med(yc[:a])
                    step = max(1, (b - a - 6) // 150)
                    grid = list(range(a + 4, b - 2, step))
                    if b - 3 not in grid:
                        grid.append(b - 3)
                    screened = []
                    for r in grid:
                        if nc - r < 4 or tc[-1] - tc[r] < 5.0:
                            continue
                        if tc[r - 1] - tc[a] < 2.0:
                            continue
                        pe_m = seg_mean(a, r) - pre
                        le_m = seg_mean(r, nc) - pre
                        if pe_m >= 0.08 and le_m <= 0.45 * pe_m:
                            screened.append((pe_m, r))
                    screened.sort(reverse=True)
                    for pe_m, r in screened[:3]:
                        peak = med(yc[a:r]); late = med(yc[r:])
                        pe = peak - pre; le = late - pre
                        if pe >= 0.08 and le <= 0.45 * pe:
                            if spike is None or pe > spike[0]:
                                spike = (pe, a, r)
        else:
            i += 1
    if spike is not None:
        pe, k, r = spike
        pre = med(yc[:k])
        # refine k to the first clearly-elevated reading in the peak segment
        k2 = k
        for i in range(k, r):
            if yc[i] > pre + 0.5 * pe:
                k2 = i
                break
        onset = _onset(tc, yc, k2, pre, pe)
        return ('spike_recovery', onset)
    # --- best 2-segment split by SSE on prefix sums (linear) ---
    ps = [0.0]; ps2 = [0.0]
    for vv in yc:
        ps.append(ps[-1] + vv); ps2.append(ps2[-1] + vv * vv)
    def sse(a, b):
        s = ps[b] - ps[a]; q = ps2[b] - ps2[a]; m = b - a
        return q - s * s / m if m > 0 else 0.0
    cands = []
    for k in range(6, nc - 6):
        if tc[k] - tc[0] < 10.0 or tc[-1] - tc[k] < 14.0:
            continue
        cands.append((sse(0, k) + sse(k, nc), k))
    cands.sort()
    bestk = cands[0][1] if cands else None
    if bestk is None:
        return _tail_or_none(tc, yc, ta, ya)
    k = bestk
    pre0 = med(yc[:k])
    # departure index: walk back from the split against an early baseline
    # (the L1 split's pre-median can be contaminated by early rise readings
    # when the split lands late, and a split can land before the true
    # departure when the elevation only appears at the very end)
    base = med(yc[:max(6, k // 2)]) if k >= 12 else pre0
    exc0 = max(med(yc[k:]) - pre0, 0.0)
    j0 = _onset_idx(tc, yc, k, base, exc0)
    # move the departure forward to where the level is actually elevated and
    # stays elevated (a split can land before a tail-only elevation)
    j0 = _depart_idx(tc, yc, j0, base, exc0)
    # confirmed change must hold at the departure itself, not at the split
    if j0 < 6 or tc[j0] - tc[0] < 10.0 or nc - j0 < 7 or tc[-1] - tc[j0] < 14.0:
        return _tail_or_none(tc, yc, ta, ya)
    k = j0
    pre = med(yc[:k]); post = yc[k:]
    pm = med(post)
    D = pm - pre
    third = max(3, len(post) // 3)
    early = med(post[:third]); late = med(post[-third:])
    mid = med(post[third:2 * third]) if len(post) >= 9 else early
    ee = early - pre; le = late - pre; me = mid - pre
    slope = linfit_slope(tc[k + third:], post[third:])
    # confirmed-change evidence: the elevation must be present in the bulk
    # of the post segment, not only in its last third (that is a tail)
    if D >= 0.05 or (ee >= 0.05 and me >= 0.04):
        if le >= me + 0.04 and slope * (tc[-1] - tc[k + third]) >= 0.04:
            lab = 'sustained_rise'
        else:
            lab = 'step_stable'
        onset = (tc[k - 1] + tc[k]) / 2.0 if k > 0 else tc[0]
        return (lab, onset)
    return _tail_or_none(tc, yc, ta, ya)

def _depart_idx(tc, yc, j0, pre, exc):
    # first index from j0 whose next-3 rolling median is clearly above pre
    thr = max(0.03, min(0.08, 0.3 * exc))
    j = j0
    while j < len(yc) - 2 and med(yc[j:j + 3]) <= pre + thr:
        j += 1
    return j

def _onset_idx(tc, yc, k, pre, exc):
    # first clearly-elevated index walking back from k on raw values
    thr = max(0.03, min(0.08, 0.3 * exc))
    j = k
    while j > 0 and yc[j - 1] > pre + thr:
        j -= 1
    return j

def _onset(tc, yc, k, pre, exc):
    j = _onset_idx(tc, yc, k, pre, exc)
    if j <= 0:
        return tc[0]
    if j >= len(tc):
        return tc[-1]
    return (tc[j - 1] + tc[j]) / 2.0

def _tail_or_none(tc, yc, ta, ya):
    # Rule C: a clear upward departure ONLY at the very end, with 2..5
    # elevated active readings in total. Count the whole elevated run at
    # the end first: a longer run is the ambiguous band, not C.
    for m in range(2, 6):
        if len(yc) <= m:
            continue
        base = med(yc[:-m]); tail = yc[-m:]
        elev = med(tail) - base
        if elev < 0.06 or min(tail) - base < 0.02:
            continue
        # is the elevated run longer than m? (an earlier reading also elevated)
        if yc[-m - 1] > base + 0.04:
            continue
        # decaying transient? end well below the tail's peak -> not C
        if max(tail) - tail[-1] > 0.08:
            continue
        # return to an earlier high regime? many pre-tail readings at tail level
        tm = med(tail)
        hi = sum(1 for vv in yc[:-m] if vv >= tm - 0.05)
        if hi >= 3 and hi >= 0.25 * (len(yc) - m):
            continue
        mid = (tc[-m - 1] + tc[-m]) / 2.0 if len(tc) > m else tc[-m]
        if ta[-1] - mid < 7.0:
            return ('insufficient_data', None)
    return ('no_change', None)

def solve_one(data):
    t = data['timestamps']; v = data['values']
    try:
        lab, on = classify(t, v)
    except Exception:
        lab, on = 'no_change', None
    if lab not in ('sustained_rise', 'step_stable', 'spike_recovery'):
        on = None
    elif on is None:
        on = t[0]
    else:
        on = min(max(on, t[0]), t[-1])
    return {'label': lab, 'onset_time': on}

def main():
    indir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    outdir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    files = []
    if len(sys.argv) > 1 and sys.argv[1].endswith('.in'):
        files = [sys.argv[1]]
        indir = os.path.dirname(sys.argv[1]) or '.'
    else:
        files = sorted(f for f in os.listdir(indir) if f.endswith('.in'))
    os.makedirs(outdir, exist_ok=True)
    for f in files:
        p = f if os.path.isabs(f) else os.path.join(indir, f)
        with open(p, 'r', encoding='utf-8') as fh:
            data = json.loads(fh.read())
        out = solve_one(data)
        stem = os.path.splitext(os.path.basename(f))[0]
        op = sys.argv[2] if len(sys.argv) > 2 else os.path.join(outdir, stem + '.out')
        with open(op, 'w', encoding='utf-8') as fh:
            fh.write(json.dumps(out) + '\n')

if __name__ == '__main__':
    main()
