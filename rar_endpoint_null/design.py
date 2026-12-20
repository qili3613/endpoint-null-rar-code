from fractions import Fraction as F
from math import comb, floor
from statistics import NormalDist

import numpy as np

N = 100
n = N // 2
ALPHA = 0.025
TOL = 1e-13
KS = np.arange(N // 5, 4 * N // 5 + 1)
NK = len(KS)
K0 = int(KS[0])
ND = NormalDist()
CRIT = ND.inv_cdf(1 - ALPHA)
MASS_CUT = 1e-10


def quota_exact(a, b):
    s = a + b + 1
    prob = 1 - F(sum(comb(n + 1, i) * comb(n + 1, s - i) for i in range(a + 1)), comb(N + 2, s))
    return round(N * (F(1, 5) + F(3, 5) * prob))


QUOTA = np.array([[quota_exact(a, b) for b in range(n + 1)] for a in range(n + 1)], dtype=np.int64)
CB = [np.array([float(comb(m, i)) for i in range(m + 1)]) for m in range(N + 1)]


def hyp_pmf(pop, succ, draws):
    tot = comb(pop, draws)
    return np.array([comb(succ, i) * comb(pop - succ, draws - i) / tot if i <= draws else 0.0 for i in range(N + 1)])


PMF2 = np.zeros((NK, N + 1, N + 1))
for ki, k in enumerate(KS):
    for z in range(N + 1):
        PMF2[ki, z] = hyp_pmf(N, z, int(k))
CDF2P = np.zeros((NK, N + 1, N + 2))
CDF2P[:, :, 1:] = np.cumsum(PMF2, axis=2)
PMF1 = np.array([hyp_pmf(N, d, n) for d in range(N + 1)])
CDF1 = np.cumsum(PMF1, axis=1)


def probit_upper(p):
    if p >= 1.0:
        return -np.inf
    if p <= 0.0:
        return np.inf
    return -ND.inv_cdf(p)


Q1 = np.vectorize(probit_upper)(np.minimum(CDF1, 1.0))
Q2 = np.vectorize(probit_upper)(np.minimum(CDF2P[:, :, 1:], 1.0))


def ustar_table(d):
    out = np.full((N + 1, NK), -1, dtype=np.int64)
    p1 = PMF1[d, : d + 1]
    for z in range(N + 1):
        for ki in range(NK):
            k = int(KS[ki])
            p2 = PMF2[ki, z, : min(z, k) + 1]
            cdf = np.cumsum(np.convolve(p1, p2))
            ok = np.nonzero(cdf <= ALPHA + TOL)[0]
            out[z, ki] = ok[-1] if len(ok) else -1
    return out


def schedule_matrix(d):
    surv = np.array([float(comb(N - d, n - x)) for x in range(d + 1)])
    tot = float(comb(N, n))
    toe = {}
    rows = []
    scheds = []
    for a in range(d + 1):
        for c in range(d - a + 1):
            for b in range(d - a - c + 1):
                l = d - a - c - b
                if l not in toe:
                    t = np.zeros((d + 1, d + 1))
                    for s in range(d + 1):
                        for v in range(l + 1):
                            if s + v <= d:
                                t[s, s + v] = CB[l][v] * surv[s + v]
                    toe[l] = t
                I, J, H = np.meshgrid(np.arange(b + 1), np.arange(a + 1), np.arange(c + 1), indexing="ij")
                w = CB[b][I] * CB[a][J] * CB[c][H]
                k = QUOTA[I + J, (b - I) + (c - H)]
                W = np.zeros((NK, d + 1))
                np.add.at(W, (k - K0, I + J + H), w)
                rows.append(((W @ toe[l]) / tot).ravel())
                scheds.append((b, a, c, l))
    M = np.vstack(rows)
    return M, scheds


class Cells:
    def __init__(self, d, z):
        self.d, self.z = d, z
        x = np.arange(d + 1)
        self.x = np.broadcast_to(x, (NK, d + 1))
        self.ki = np.broadcast_to(np.arange(NK)[:, None], (NK, d + 1))
        self.base = N * (d // 2 - self.x) + KS[:, None] * z + (d % 2) * n
        self.px = PMF1[d, : d + 1]
        vals = set()
        for ki, k in enumerate(KS):
            ys = np.nonzero(PMF2[ki, z] > 0)[0]
            xs = np.nonzero(self.px > 0)[0]
            g = (N * (d // 2 - xs) + int(k) * z + (d % 2) * n)[:, None] - N * ys[None, :]
            vals.update(np.unique(g).tolist())
        self.grid = np.array(sorted(vals), dtype=np.int64)

    def tail(self, g):
        ymax = np.clip(np.floor_divide(self.base - g, N), -1, N)
        return CDF2P[self.ki, self.z, ymax + 1]

    def eq(self, g):
        r = self.base - g
        y0 = np.floor_divide(r, N)
        okm = (np.mod(r, N) == 0) & (y0 >= 0) & (y0 <= N)
        y0c = np.clip(y0, 0, N)
        return np.where(okm, PMF2[self.ki, self.z, y0c], 0.0)


def calibrate(cells, size_fn):
    grid = cells.grid
    lo, hi = -1, len(grid)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if size_fn(cells.tail(grid[mid])) <= ALPHA + TOL:
            hi = mid
        else:
            lo = mid
    if hi == len(grid):
        return int(grid[-1]) + N, int(grid[-1]), -1, 0.0
    g = int(grid[hi])
    tl = int(grid[lo]) if lo >= 0 else g - N
    base_t = cells.tail(g)
    eqv = cells.eq(tl)
    mlo, mhi = -1, cells.d + 1
    while mhi - mlo > 1:
        mid = (mlo + mhi) // 2
        if size_fn(base_t + np.where(cells.x <= mid, eqv, 0.0)) <= ALPHA + TOL:
            mlo = mid
        else:
            mhi = mid
    m = mlo
    size = size_fn(base_t + np.where(cells.x <= m, eqv, 0.0))
    return g, tl, m, size


def exact_size_fn(M):
    def f(t):
        return float(np.max(M @ t.ravel()))
    return f


def bound_size_fn(cells):
    def f(t):
        return float(np.sum(cells.px * np.max(t, axis=0)))
    return f


def segments(eA, dA, eB, dB):
    cuts = sorted({0, eA, dA, eB, dB, N})
    segs = []
    for lo, hi in zip(cuts[:-1], cuts[1:]):
        if hi > lo:
            sa = 2 if lo < eA else (1 if lo < dA else 0)
            sb = 2 if lo < eB else (1 if lo < dB else 0)
            segs.append((hi - lo, sa, sb))
    return segs


def stage1(eA, dA, eB, dB):
    segs = segments(eA, dA, eB, dB)
    tot = comb(N, n)
    out = {}

    def rec(i, left, w, ea, eb, x, xb):
        if i == len(segs) - 1:
            size, sa, sb = segs[i]
            if left > size:
                return
            a = left
            ww = w * comb(size, a)
            ea2 = ea + (a if sa == 2 else 0)
            eb2 = eb + ((size - a) if sb == 2 else 0)
            x2 = x + (a if sa >= 1 else 0)
            xb2 = xb + ((size - a) if sb >= 1 else 0)
            key = (x2, xb2, int(QUOTA[ea2, eb2]))
            out[key] = out.get(key, 0) + ww
            return
        size, sa, sb = segs[i]
        for a in range(0, min(size, left) + 1):
            rec(i + 1, left - a, w * comb(size, a),
                ea + (a if sa == 2 else 0), eb + ((size - a) if sb == 2 else 0),
                x + (a if sa >= 1 else 0), xb + ((size - a) if sb >= 1 else 0))

    rec(0, n, 1, 0, 0, 0, 0)
    return {key: v / tot for key, v in out.items()}


def stage2(dA2, dB2):
    res = {}
    sd = dB2 - dA2
    ss = N - dB2
    for k in KS:
        k = int(k)
        tot = comb(N, k)
        ys, zs, ps = [], [], []
        for u in range(dA2 + 1):
            for w in range(sd + 1):
                r = k - u - w
                if 0 <= r <= ss:
                    ys.append(u)
                    zs.append(u + (dA2 - u) + (sd - w))
                    ps.append(comb(dA2, u) * comb(sd, w) * comb(ss, r) / tot)
        res[k] = (np.array(ys), np.array(zs), np.array(ps))
    return res


def ustar_single(d, z, ki):
    p1 = PMF1[d, : d + 1]
    k = int(KS[ki])
    cdf = np.cumsum(np.convolve(p1, PMF2[ki, z, : min(z, k) + 1]))
    ok = np.nonzero(cdf <= ALPHA + TOL)[0]
    return ok[-1] if len(ok) else -1
