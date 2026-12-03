import json
import math
import os


def med(a):
    b = sorted(a)
    n = len(b)
    if not n:
        return 0.0
    return b[n >> 1] if n & 1 else 0.5 * (b[(n >> 1) - 1] + b[n >> 1])


def qtl(a, p):
    b = sorted(a)
    return b[min(len(b) - 1, int(p * (len(b) - 1) + 0.5))]


def solve(t, v):
    n = len(t)
    if n < 15:
        return 'insufficient_data', None
    L = [math.log(x) for x in v]

    # inactive floor readings: a wide empty stretch above the lowest cluster
    s = sorted(L)
    m = max(2, int(0.7 * n))
    gi, gg = -1, 0.0
    for i in range(1, m):
        g = s[i] - s[i - 1]
        if g > gg:
            gi, gg = i, g
    if gg >= 0.9:
        thr = 0.5 * (s[gi - 1] + s[gi])
        act = [i for i in range(n) if L[i] > thr]
    else:
        act = list(range(n))
    ta = [t[i] for i in act]
    ya = [L[i] for i in act]
    nA = len(ta)
    if nA < 15 or ta[-1] - ta[0] < 14.0:
        return 'insufficient_data', None

    d = [ya[i + 1] - ya[i] for i in range(nA - 1)]
    md = med(d)
    sig = min(max(1.4826 * med([abs(x - md) for x in d]) / math.sqrt(2.0), 0.02), 0.30)

    J = min(60, max(8, nA // 5))
    ch = [(j * nA // J, (j + 1) * nA // J) for j in range(J)]
    lev = [qtl(ya[s0:e0], 0.65) for s0, e0 in ch]
    tm = [med(ta[s0:e0]) for s0, e0 in ch]
    csz = [e0 - s0 for s0, e0 in ch]
    lsig = med([sig / math.sqrt(c) for c in csz])

    def ok_split(j):
        s0 = ch[j][0]
        return (s0 >= 6 and ta[s0 - 1] - ta[0] >= 10.0
                and nA - s0 >= 7 and ta[-1] - ta[s0] >= 14.0)

    spike = None
    for i in range(1, J - 2):
        for j in range(i, J - 2):
            if not ok_split(i):
                continue
            e0 = ch[j][1]
            if nA - e0 < 7 or ta[-1] - ta[e0] < 14.0:
                continue
            if e0 - ch[i][0] < 4 or ta[e0 - 1] - ta[ch[i][0]] < 2.0:
                continue
            pl = med(lev[:i])
            bl = med(lev[i:j + 1])
            ql = med(lev[j + 1:])
            elev = bl - max(pl, ql)
            if elev < max(0.20, 1.2 * sig):
                continue
            if abs(ql - pl) > 0.65 * (bl - pl):
                continue
            z = elev / (sig * math.sqrt(1.0 / (e0 - ch[i][0]) + 1.0 / ch[i][0]))
            if z >= 4.0 and (spike is None or z > spike[0]):
                spike = (z, ch[i][0], e0, pl, bl, ql)

    if spike is not None:
        z, s0, e0, pl, bl, ql = spike
        half = (e0 - s0) // 2
        if med(ya[s0 + half:e0]) >= med(ya[s0:s0 + half]) - 0.6 * (bl - pl):
            thr_o = pl + max(0.3 * (bl - pl), 2.0 * sig, 0.10)
            for k in range(max(0, s0 - 2), nA - 2):
                if med(ya[k:k + 3]) > thr_o:
                    return 'spike_recovery', ta[k]

    best = None
    for j in range(1, J):
        if not ok_split(j):
            continue
        a = med(lev[:j])
        b = med(lev[j:])
        dd = b - a
        if dd < 0.15:
            continue
        z = dd / (sig * math.sqrt(1.0 / ch[j][0] + 1.0 / (nA - ch[j][0])))
        if z >= 4.0 and (best is None or z * dd > best[0]):
            best = (z * dd, j, a, dd)

    if best is not None:
        _, j, a, dd = best
        margin = max(0.15, 2.0 * lsig)
        d0 = j
        for k in range(max(0, j - 3), J):
            if lev[k] > a + margin:
                d0 = k
                break
        p = lev[d0:]
        k2 = min(2, len(p) // 2)
        rise = (len(p) >= 3 and p[-1] >= max(p) - 0.10
                and med(p[-k2:]) - med(p[:k2]) > max(0.15, 2.5 * lsig))
        k3 = max(2, (nA - ch[d0][0]) // 4)
        if rise:
            base = a
            d_tot = med(ya[-k3:]) - base
            thr_o = base + max(0.18, 0.12 * d_tot)
            for k in range(max(0, ch[max(0, d0 - 2)][0] - 1), nA - 4):
                if med(ya[k:k + 5]) > thr_o:
                    return 'sustained_rise', ta[k]
        thr_o = a + max(0.25 * dd, 2.5 * sig, 0.08)
        for k in range(max(0, ch[max(0, d0 - 2)][0] - 1), nA - 2):
            if med(ya[k:k + 3]) > thr_o:
                return 'step_stable', ta[k]

    # rule C: a clear upward departure only at the very end
    if nA >= 10:
        base = med(ya[:-5])
        marg = max(0.25, 3.0 * sig)
        k = 0
        while k < nA - 2 and ya[nA - 1 - k] > base + marg:
            k += 1
        if 2 <= k <= 5 and ta[-1] - 0.5 * (ta[nA - k - 1] + ta[nA - k]) < 7.0:
            if med(ya[nA - k:]) - base >= marg and ya[-1] > ya[nA - k] - 0.5 * marg:
                return 'insufficient_data', None
    return 'no_change', None


def main():
    idir = os.environ.get('MAKEFUN_INPUT_DIR') or '/input'
    odir = os.environ.get('MAKEFUN_OUTPUT_DIR') or '/output'
    stem = None
    for f in sorted(os.listdir(idir)):
        if f.endswith('.in'):
            stem = f[:-3]
            break
    with open(os.path.join(idir, stem + '.in'), 'r', encoding='utf-8') as fh:
        data = json.loads(fh.readline())
    label, onset = solve(data['timestamps'], data['values'])
    if onset is not None:
        onset = round(onset, 6)
    with open(os.path.join(odir, stem + '.out'), 'w', encoding='utf-8') as fh:
        fh.write(json.dumps({'label': label, 'onset_time': onset}))


main()
