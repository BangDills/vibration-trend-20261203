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
        act = [i for i in range(n) if L[i] > 0.5 * (s[gi - 1] + s[gi])]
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
    lsig = med([sig / math.sqrt(e0 - s0) for s0, e0 in ch])
    base = min(med(lev[:max(2, J // 4)]), qtl(lev, 0.35))
    marg = max(0.20, 2.5 * lsig)

    # first chunk of a sustained upward departure
    d0 = None
    for k in range(1, J):
        if lev[k] > base + marg and (k + 1 >= J or lev[k + 1] > base + marg):
            d0 = k
            break

    def ok_pre(i):
        return ch[i][0] >= 6 and ta[ch[i][0] - 1] - ta[0] >= 10.0

    def out(label, k):
        if k >= 6 and ta[k - 1] - ta[0] >= 10.0 and nA - k >= 7 and ta[-1] - ta[k] >= 14.0:
            return label, ta[k]
        return 'insufficient_data', None

    spike = None
    for i in range(1, J - 2):
        if not ok_pre(i):
            continue
        for j in range(i, J - 2):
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
                spike = (z, ch[i][0], e0 + e0 - ch[j][0], pl, bl)

    if spike is not None:
        z, s0, e0, pl, bl = spike
        elev = bl - pl
        th = pl + 0.45 * elev
        hi = [k for k in range(s0, min(nA, e0)) if ya[k] > th]
        a, b = hi[0], hi[-1]
        if len(hi) >= 4 and ta[b] - ta[a] >= 2.0 and b < nA - 1:
            thr = pl + max(0.3 * elev, 2.0 * sig, 0.10)
            for k in range(a, b + 1):
                if med(ya[k:k + 3]) > thr:
                    return out('spike_recovery', k)

    best = None
    for j in range(1, J):
        if not ok_pre(j):
            continue
        s0 = ch[j][0]
        if nA - s0 < 7 or ta[-1] - ta[s0] < 14.0:
            continue
        a = med(lev[:j])
        dd = med(lev[j:]) - a
        if dd < 0.15:
            continue
        z = dd / (sig * math.sqrt(1.0 / s0 + 1.0 / (nA - s0)))
        if z >= 4.0 and (best is None or z * dd > best[0]):
            best = (z * dd, j, dd)

    if best is not None and d0 is not None:
        pre = ya[:ch[d0][0]]
        base = med(pre)
        spre = 1.4826 * med([abs(x - base) for x in pre])
        p = lev[d0:]
        q = ya[ch[d0][0]:]
        n2 = len(q)
        if n2 >= 4:
            mt = sum(ta[ch[d0][0]:]) / n2
            my = sum(q) / n2
            sxx = sum((x - mt) ** 2 for x in ta[ch[d0][0]:])
            sxy = sum((ta[ch[d0][0] + i] - mt) * (q[i] - my) for i in range(n2))
            res = [q[i] - my - sxy / sxx * (ta[ch[d0][0] + i] - mt) for i in range(n2)] if sxx > 0 else [0.0]
            sres = math.sqrt(sum(x * x for x in res) / max(1, n2 - 2))
            tstat = sxy / sxx / (sres / math.sqrt(sxx)) if sres > 0 and sxx > 0 else 0.0
        else:
            tstat = 0.0
        m3 = max(1, n2 // 3)
        q3 = med(q[-m3:])
        q2 = med(q[-2 * m3:-m3]) if n2 >= 2 * m3 else med(q[:m3])
        rise = (len(p) >= 3 and q3 >= max(p) - 0.45
                and q3 - q2 > max(0.10, 2.0 * lsig)
                and tstat > 2.0) or (len(p) >= 3 and p[-1] >= max(p) - 0.15
                and med(p[-2:]) - med(p[:2]) > max(0.12, 2.5 * lsig)
                and tstat > 2.5)
        start = max(0, ch[max(0, d0 - 2)][0] - 1)
        if rise:
            thr = base + max(0.10, 1.2 * spre, 0.08 * (med(ya[-max(3, nA // 6):]) - base))
            for k in range(start, nA - 4):
                if med(ya[k:k + 5]) > thr:
                    return out('sustained_rise', k)
        dd = med(p) - base
        thr = base + max(0.25 * dd, 2.5 * sig, 0.08)
        for k in range(start, nA - 2):
            if med(ya[k:k + 3]) > thr:
                return out('step_stable', k)

    # rule C: a clear upward departure only at the very end
    if nA >= 10:
        base_c = med(ya[:-5])
        marg_c = max(0.25, 3.0 * sig)
        k = 0
        while k < nA - 2 and ya[nA - 1 - k] > base_c + marg_c:
            k += 1
        if 2 <= k <= 5 and ta[-1] - 0.5 * (ta[nA - k - 1] + ta[nA - k]) < 7.0:
            if med(ya[nA - k:]) - base_c >= marg_c and ya[-1] > ya[nA - k] - 0.5 * marg_c:
                return 'insufficient_data', None
    # an evident but unconfirmable upward departure is ambiguous
    h = max(3, nA // 4)
    if med(ya[-h:]) - med(ya[:max(3, nA // 10)]) > 0.35:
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
