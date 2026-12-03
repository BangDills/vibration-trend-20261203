import json
import math
import os


def med(a):
    b = sorted(a)
    n = len(b)
    if not n:
        return 0.0
    return b[n >> 1] if n & 1 else 0.5 * (b[(n >> 1) - 1] + b[n >> 1])


def solve(t, v):
    n = len(t)
    if n < 15:
        return 'insufficient_data', None
    L = [math.log(x) for x in v]
    # floor / inactive readings sit well below the operating level
    thr = min(L) + math.log(3.5)
    low = [x for x in L if x <= thr]
    high = [x for x in L if x > thr]
    floor_ok = bool(high) and min(high) >= med(low) + math.log(1.8)
    if floor_ok:
        act = [i for i in range(n) if L[i] > thr]
    else:
        act = list(range(n))
    ta = [t[i] for i in act]
    ya = [L[i] for i in act]
    nA = len(ta)
    if nA < 15 or ta[-1] - ta[0] < 14.0:
        return 'insufficient_data', None

    d = [ya[i + 1] - ya[i] for i in range(nA - 1)]
    sig = 1.4826 * med([abs(x - med(d)) for x in d]) / math.sqrt(2.0)
    sig = min(max(sig, 0.02), 0.30)

    J = max(6, min(20, nA // 6))
    ch = []
    for j in range(J):
        s = j * nA // J
        e = (j + 1) * nA // J
        ch.append((s, e))
    lev = [med(ya[s:e]) for s, e in ch]

    def lvl(sub):
        return med(sub)

    best_spike = None
    for i in range(1, J - 2):
        for j in range(i, J - 2):
            s0 = ch[i][0]
            e0 = ch[j][1]
            n1 = s0
            n2 = nA - e0
            if n1 < 6 or ta[s0 - 1] - ta[0] < 10.0:
                continue
            if n2 < 7 or ta[-1] - ta[e0] < 14.0:
                continue
            if e0 - s0 < 4 or ta[e0 - 1] - ta[s0] < 2.0:
                continue
            pl = lvl(lev[:i])
            bl = lvl(lev[i:j + 1])
            ql = lvl(lev[j + 1:])
            elev = bl - max(pl, ql)
            if elev < max(0.22, 1.8 * sig):
                continue
            if abs(ql - pl) > 0.65 * (bl - pl):
                continue
            z = elev / (sig * math.sqrt(1.0 / (e0 - s0) + 1.0 / n1))
            if z < 4.0:
                continue
            if best_spike is None or z > best_spike[0]:
                best_spike = (z, s0, e0, pl, bl, ql)

    if best_spike is not None:
        z, s0, e0, pl, bl, ql = best_spike
        if med(ya[s0:e0][len(ya[s0:e0]) // 2:]) < med(ya[s0:e0][:len(ya[s0:e0]) // 2]) - 0.6 * (bl - pl):
            best_spike = None

    if best_spike is not None:
        z, s0, e0, pl, bl, ql = best_spike
        thr_o = pl + max(0.3 * (bl - pl), 2.0 * sig, 0.10)
        onset = None
        for k in range(max(0, s0 - 2), nA - 2):
            if med(ya[k:k + 3]) > thr_o:
                onset = ta[k]
                break
        if onset is not None:
            return 'spike_recovery', onset

    best2 = None
    for j in range(1, J):
        s0 = ch[j][0]
        n1 = s0
        n2 = nA - s0
        if n1 < 6 or ta[s0 - 1] - ta[0] < 10.0:
            continue
        if n2 < 7 or ta[-1] - ta[s0] < 14.0:
            continue
        a = lvl(lev[:j])
        b = lvl(lev[j:])
        dd = b - a
        if dd < 0.15:
            continue
        z = dd / (sig * math.sqrt(1.0 / n1 + 1.0 / n2))
        if z < 4.0:
            continue
        if best2 is None or z * dd > best2[0]:
            best2 = (z * dd, s0, a, dd)

    if best2 is not None:
        _, s0, a, dd = best2
        pT = ta[s0:]
        pY = ya[s0:]
        n2 = len(pT)
        mt = sum(pT) / n2
        my = sum(pY) / n2
        sxx = sum((x - mt) ** 2 for x in pT)
        sxy = sum((pT[k] - mt) * (pY[k] - my) for k in range(n2))
        slope = sxy / sxx if sxx > 0 else 0.0
        res = [pY[k] - (my + slope * (pT[k] - mt)) for k in range(n2)]
        sres = math.sqrt(sum(x * x for x in res) / max(1, n2 - 2))
        tstat = slope / (sres / math.sqrt(sxx)) if sres > 0 and sxx > 0 else 0.0
        k3 = max(2, n2 // 3)
        q_end = med(pY[-k3:])
        q_mid = med(pY[-2 * k3:-k3]) if n2 >= 2 * k3 + 1 else med(pY[:k3])
        jj = [k for k in range(J) if ch[k][0] == s0][0]
        rise = (tstat > 2.5 and q_end - q_mid > max(0.12, 2.0 * sig)
                and q_end > max(lev[jj:]) - 0.30)
        if rise:
            base = med(ya[:max(5, nA // 5)])
            d_tot = med(ya[-max(3, nA // 6):]) - base
            thr_o = base + max(0.25, 0.15 * d_tot)
            onset = None
            for k in range(0, nA - 4):
                if med(ya[k:k + 5]) > thr_o:
                    onset = ta[k]
                    break
            if onset is not None:
                return 'sustained_rise', onset
        base = a
        thr_o = base + max(0.2 * dd, 2.5 * sig, 0.10)
        jj = [k for k in range(J) if ch[k][0] == s0][0]
        onset = None
        for k in range(max(0, ch[max(0, jj - 1)][0] - 1), nA - 2):
            if med(ya[k:k + 3]) > thr_o:
                onset = ta[k]
                break
        if onset is not None:
            return 'step_stable', onset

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
