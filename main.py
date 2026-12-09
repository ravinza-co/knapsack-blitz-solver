import sys
import os
from bisect import bisect_right
from heapq import nlargest, nsmallest
from itertools import accumulate

_ONES_CACHE = {}
DP_WORK_LIMIT = 12_000_000
BNB_BUDGET = 8000
FRONTIER_CAP = 4000
BNB_MIN_SPREAD = 1.02


def _ones(B, fields):
    key = (B, fields)
    got = _ONES_CACHE.get(key)
    if got is not None:
        return got
    x = 1
    k = 1
    while k < fields:
        x |= x << (B * k)
        k <<= 1
    full = (1 << (B * fields)) - 1
    x &= full
    got = (x, full, x << (B - 1))
    _ONES_CACHE[key] = got
    return got


def _eff_order(ws, vs):
    """Indices sorted by value/weight descending, exact."""
    ratios = [v / w for w, v in zip(ws, vs)]
    idx = sorted(range(len(ws)), key=ratios.__getitem__, reverse=True)
    for a, b in zip(idx, idx[1:]):
        if vs[a] * ws[b] < vs[b] * ws[a]:
            from functools import cmp_to_key

            def cmp(x, y):
                lhs = vs[y] * ws[x]
                rhs = vs[x] * ws[y]
                return (lhs > rhs) - (lhs < rhs)

            idx.sort(key=cmp_to_key(cmp))
            break
    return idx


def core_reduce(ws, vs, W):
    """Fix items in/out by LP reduced costs; return (core_ws, core_vs, W', fixed_value)."""
    n = len(ws)
    idx = _eff_order(ws, vs)
    sw = [ws[i] for i in idx]
    sv = [vs[i] for i in idx]
    PW = [0]
    PW.extend(accumulate(sw))
    PV = [0]
    PV.extend(accumulate(sv))
    b = bisect_right(PW, W) - 1
    if b >= n:
        return ws, vs, W, 0
    vb = sv[b]
    wb = sw[b]
    cap = W
    zg = 0
    for w, v in zip(sw, sv):
        if w <= cap:
            cap -= w
            zg += v
    mv = max(sv)
    zstar = zg if zg >= mv else mv
    gw = (PV[b] - zstar) * wb + (W - PW[b]) * vb
    core_w = []
    core_v = []
    fixed_v = 0
    fixed_w = 0
    for k in range(n):
        w = sw[k]
        v = sv[k]
        if k < b:
            if v * wb - vb * w > gw:
                fixed_v += v
                fixed_w += w
            else:
                core_w.append(w)
                core_v.append(v)
        elif k == b:
            core_w.append(w)
            core_v.append(v)
        else:
            if vb * w - v * wb <= gw:
                core_w.append(w)
                core_v.append(v)
    return core_w, core_v, W - fixed_w, fixed_v


def frontier(ws, vs, W, S, cap=FRONTIER_CAP):
    """Pareto frontier over combined (w<<shift)|v keys; None if size exceeds cap."""
    shift = S.bit_length()
    M = (1 << shift) - 1
    K = [0]
    br = bisect_right
    for w, v in zip(ws, vs):
        add = (w << shift) | v
        cut = br(K, ((W - w + 1) << shift) - 1)
        K += [k + add for k in K[:cut]]
        K.sort()
        out = []
        ap = out.append
        best = -1
        lw = -1
        for k in K:
            v_ = k & M
            if v_ > best:
                w_ = k >> shift
                if w_ == lw:
                    out[-1] = k
                else:
                    ap(k)
                    lw = w_
                best = v_
        K = out
        if len(K) > cap:
            return None
    return K[-1] & M


def bnb(ws, vs, W, budget=BNB_BUDGET):
    """Branch and bound with LP bound; None if node budget exceeded."""
    n = len(ws)
    idx = _eff_order(ws, vs)
    sw = [ws[i] for i in idx]
    sv = [vs[i] for i in idx]
    PW = [0]
    PW.extend(accumulate(sw))
    PV = [0]
    PV.extend(accumulate(sv))
    lb = 0
    cw = 0
    for w, v in zip(sw, sv):
        if cw + w <= W:
            cw += w
            lb += v
    mv = max(sv)
    if mv > lb:
        lb = mv
    si = [0]
    scw = [0]
    scv = [0]
    nodes = 0
    br = bisect_right
    while si:
        i = si.pop()
        cw = scw.pop()
        cv = scv.pop()
        nodes += 1
        if nodes > budget:
            return None
        if i == n:
            if cv > lb:
                lb = cv
            continue
        rem = W - cw
        j = br(PW, PW[i] + rem, i, n + 1) - 1
        bound = cv + (PV[j] - PV[i])
        if j == n:
            if bound > lb:
                lb = bound
            continue
        bound += (rem - (PW[j] - PW[i])) * sv[j] // sw[j]
        if bound <= lb:
            continue
        si.append(i + 1)
        scw.append(cw)
        scv.append(cv)
        wi = sw[i]
        if cw + wi <= W:
            si.append(i + 1)
            scw.append(cw + wi)
            scv.append(cv + sv[i])
    return lb


def mitm(ws, vs, W, S):
    """Meet in the middle: Horowitz-Sahni sorted subset generation per half
    (Timsort merges the two sorted runs each level), Pareto envelope on the
    second half, two-pointer combine."""
    n = len(ws)
    n1 = n // 2
    shift = S.bit_length()
    M = (1 << shift) - 1

    def enum(wsl, vsl):
        K = [0]
        for w, v in zip(wsl, vsl):
            add = (w << shift) | v
            K += [k + add for k in K]
            K.sort()
        return K

    K2 = enum(ws[n1:], vs[n1:])
    ew = []
    ev = []
    ewa = ew.append
    eva = ev.append
    best = -1
    lw = -1
    for k in K2:
        w = k >> shift
        if w > W:
            break
        v = k & M
        if v > best:
            if w == lw:
                ev[-1] = v
            else:
                ewa(w)
                eva(v)
                lw = w
            best = v
    K1 = enum(ws[:n1], vs[:n1])
    ans = 0
    j = len(ew) - 1
    for k in K1:
        w = k >> shift
        if w > W:
            break
        lim = W - w
        while ew[j] > lim:
            j -= 1
        t = (k & M) + ev[j]
        if t > ans:
            ans = t
    return ans


def cap_dp(ws, vs, W):
    if len(ws) > 64:
        if W <= 5000:
            groups = [[] for _ in range(W + 1)]
            for w, v in zip(ws, vs):
                groups[w].append(v)
            ws2 = []
            vs2 = []
            for w in range(1, W + 1):
                g = groups[w]
                if g:
                    k = W // w
                    if len(g) > k:
                        g = nlargest(k, g)
                    ws2.extend([w] * len(g))
                    vs2.extend(g)
            ws = ws2
            vs = vs2
        elif W <= 200000:
            groups = [None] * (W + 1)
            for w, v in zip(ws, vs):
                g = groups[w]
                if g is None:
                    groups[w] = [v]
                else:
                    g.append(v)
            ws2 = []
            vs2 = []
            for w in range(1, W + 1):
                g = groups[w]
                if g:
                    k = W // w
                    if len(g) > k:
                        g = nlargest(k, g)
                    ws2.extend([w] * len(g))
                    vs2.extend(g)
            ws = ws2
            vs = vs2
        else:
            groups = {}
            for w, v in zip(ws, vs):
                g = groups.get(w)
                if g is None:
                    groups[w] = [v]
                else:
                    g.append(v)
            ws2 = []
            vs2 = []
            for w, g in groups.items():
                k = W // w
                if len(g) > k:
                    g = nlargest(k, g)
                ws2.extend([w] * len(g))
                vs2.extend(g)
            ws = ws2
            vs = vs2
    S = sum(vs)
    B = S.bit_length() + 2
    ONES, FULL, HI = _ones(B, W + 1)
    BM1 = B - 1
    dp = 0
    if len(ws) < 32:
        for w, v in zip(ws, vs):
            cand = ((dp + v * ONES) << (w * B)) & FULL
            t = (dp | HI) - cand
            f = t & HI
            mm = (f - (f >> BM1)) | f
            dp = cand ^ ((dp ^ cand) & mm)
    else:
        vcache = {}
        for w, v in zip(ws, vs):
            vo = vcache.get(v)
            if vo is None:
                vo = v * ONES
                vcache[v] = vo
            cand = ((dp + vo) << (w * B)) & FULL
            t = (dp | HI) - cand
            f = t & HI
            mm = (f - (f >> BM1)) | f
            dp = cand ^ ((dp ^ cand) & mm)
    return (dp >> (W * B)) & ((1 << B) - 1)


def val_dp(ws, vs, W, S):
    if len(ws) > 64:
        groups = {}
        for w, v in zip(ws, vs):
            g = groups.get(v)
            if g is None:
                groups[v] = [w]
            else:
                g.append(w)
        ws2 = []
        vs2 = []
        for v, g in groups.items():
            k = S // v
            if len(g) > k:
                g = nsmallest(k, g)
            vs2.extend([v] * len(g))
            ws2.extend(g)
        ws = ws2
        vs = vs2
        S = sum(vs)
    B = W.bit_length() + 2
    INF = 1 << (B - 2)
    ONES, FULL, HI = _ones(B, S + 1)
    BM1 = B - 1
    INFONES = INF * ONES
    dp = INFONES ^ INF
    imasks = {}
    wcache = {}
    for w, v in zip(ws, vs):
        im = imasks.get(v)
        if im is None:
            im = INFONES & ((1 << (v * B)) - 1)
            imasks[v] = im
        wo = wcache.get(w)
        if wo is None:
            wo = w * ONES
            wcache[w] = wo
        cand = (((dp + wo) << (v * B)) & FULL) | im
        t = (dp | HI) - cand
        f = t & HI
        mm = (f - (f >> BM1)) | f
        dp = dp ^ ((dp ^ cand) & mm)
    # SWAR extraction: highest field whose min-weight <= W.
    # Per-field test a <= W via guard bit: ((W*ONES) | HI) - dp keeps the
    # guard bit set exactly where dp_field <= W (INF fields exceed W).
    m = (((W * ONES) | HI) - dp) & HI
    if not m:
        return 0
    return ((m.bit_length() - 1) - BM1) // B


def solve_core(ws, vs, W, S):
    if ws and max(ws) > W:
        pairs = [(w, v) for w, v in zip(ws, vs) if w <= W]
        if not pairs:
            return 0
        ws = [w for w, _ in pairs]
        vs = [v for _, v in pairs]
        S = sum(vs)
    n = len(ws)
    if n == 0:
        return 0
    if sum(ws) <= W:
        return S
    Bc = S.bit_length() + 2
    Bv = W.bit_length() + 2
    cap_work = (W + 1) * Bc * n
    val_work = (S + 1) * Bv * n
    if n <= 34 and cap_work > DP_WORK_LIMIT and val_work > DP_WORK_LIMIT:
        # LP branch-and-bound only pays when densities differ enough for its
        # bound to bite; near-proportional cases go straight to frontier/MITM.
        dmin = min(v / w for w, v in zip(ws, vs))
        dmax = max(v / w for w, v in zip(ws, vs))
        spread = dmax / dmin
        if spread >= BNB_MIN_SPREAD:
            r = bnb(ws, vs, W, budget=3000 if spread < 1.1 else BNB_BUDGET)
            if r is not None:
                return r
        # Frontier fail-fast: near-proportional cases with many distinct
        # weights almost never keep a small frontier; cap the attempt low.
        fcap = FRONTIER_CAP
        if spread < BNB_MIN_SPREAD and len(set(ws)) > 10:
            fcap = 1500
        r = frontier(ws, vs, W, S, cap=fcap)
        if r is not None:
            return r
        return mitm(ws, vs, W, S)
    if cap_work <= val_work:
        return cap_dp(ws, vs, W)
    return val_dp(ws, vs, W, S)


def solve(ws, vs, W, S):
    n = len(ws)
    if n <= 24 and W <= 512:
        # Tiny cases: SWAR capacity DP directly, skipping dispatch scans.
        Bc = S.bit_length() + 2
        Bv = W.bit_length() + 2
        if (W + 1) * Bc <= (S + 1) * Bv:
            return cap_dp(ws, vs, W)
        return val_dp(ws, vs, W, S)
    if n >= 25 and W > 200 and S > 100:
        Bc = S.bit_length() + 2
        Bv = W.bit_length() + 2
        if (W + 1) * Bc * n > 400_000 and (S + 1) * Bv * n > 400_000:
            cws, cvs, cW, fixed = core_reduce(ws, vs, W)
            if len(cws) < n:
                if not cws:
                    return fixed
                return fixed + solve_core(cws, cvs, cW, sum(cvs))
    return solve_core(ws, vs, W, S)


def main():
    if len(sys.argv) > 2:
        inp = sys.argv[1]
        outp = sys.argv[2]
    else:
        names = os.listdir('/input')
        name = names[0]
        inp = '/input/' + name
        outp = '/output/' + name[:-3] + '.out'
    with open(inp, 'rb') as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    out = []
    ap = out.append
    T = nums[0]
    i = 1
    for _ in range(T):
        N = nums[i]
        W = nums[i + 1]
        i += 2
        seg_end = i + 2 * N
        # All-fit fast path: C-speed slice sums. sum(weights) <= W implies
        # no item exceeds W, so the answer is the plain value sum.
        if sum(nums[i:seg_end:2]) <= W:
            ap(str(sum(nums[i + 1:seg_end:2])))
            i = seg_end
            continue
        ws = []
        vs = []
        wa = ws.append
        va = vs.append
        sw = 0
        sv = 0
        for j in range(i, seg_end, 2):
            w = nums[j]
            v = nums[j + 1]
            if w <= W and v:
                wa(w)
                va(v)
                sw += w
                sv += v
        i = seg_end
        if sw <= W:
            ap(str(sv))
        else:
            ap(str(solve(ws, vs, W, sv)))
    with open(outp, 'w') as fh:
        fh.write('\n'.join(out) + '\n')


if __name__ == '__main__':
    main()
