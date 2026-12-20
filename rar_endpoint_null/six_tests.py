from math import comb, sqrt
from statistics import NormalDist

import numpy as np

from . import design as pc

ND = NormalDist()
CR = ND.inv_cdf(0.975)
UG = 4000


def e_avg(a, b):
    if b <= a:
        return 0.0
    u = a + (np.arange(UG) + 0.5) / UG * (b - a)
    return float(np.mean([ND.cdf(-ND.inv_cdf(v) - sqrt(2) * CR) for v in u]))


CE = {}

def ce_table(d):
    if d not in CE:
        F = np.concatenate([[0.0], pc.CDF1[d, : d + 1]])
        CE[d] = np.array([e_avg(F[x], min(F[x + 1], 1.0)) for x in range(d + 1)])
    return CE[d]


def stage1_segs(segs):
    tot = comb(pc.N, pc.n)
    out = {}
    def rec(i, left, w, ea, eb, x, xb):
        size, sa, sb = segs[i]
        rng = [left] if i == len(segs) - 1 else range(0, min(size, left) + 1)
        for a in rng:
            if a > size:
                continue
            ww = w * comb(size, a)
            e1 = ea + (a if sa == 2 else 0)
            e2 = eb + ((size - a) if sb == 2 else 0)
            x1 = x + (a if sa >= 1 else 0)
            x2 = xb + ((size - a) if sb >= 1 else 0)
            if i == len(segs) - 1:
                key = (x1, x2, int(pc.QUOTA[e1, e2]))
                out[key] = out.get(key, 0) + ww
            else:
                rec(i + 1, left - a, ww, e1, e2, x1, x2)
    rec(0, pc.n, 1, 0, 0, 0, 0)
    return {k: v / tot for k, v in out.items()}


def segs_from(benefit, both, aonly, bcommon, bprot, dB=30):
    dA = dB - benefit
    ll = dA - both - aonly - bcommon
    sl = benefit - bprot
    ss = pc.N - dB
    raw = [(both, 2, 2), (aonly, 2, 1), (bcommon, 1, 2), (ll, 1, 1), (bprot, 0, 2), (sl, 0, 1), (ss, 0, 0)]
    return [s for s in raw if s[0] > 0]


def ce_reject(x, d, ki, zs, ys):
    c = ce_table(d)[x]
    cdf = pc.CDF2P[ki, zs, :]
    p2 = cdf[np.arange(len(ys)), ys + 1]
    det = p2 <= c + 1e-13
    ok = cdf <= c + 1e-13
    ystar = ok.sum(axis=1) - 2
    pm = pc.PMF2[ki, zs, :]
    nxt = np.clip(ystar + 1, 0, pc.N)
    cstar = np.where(ystar >= 0, cdf[np.arange(len(ys)), np.clip(ystar + 1, 0, pc.N + 1)], 0.0)
    pn = pm[np.arange(len(ys)), nxt]
    gam = np.where(pn > 0, (c - cstar) / np.where(pn > 0, pn, 1), 0.0)
    rnd = np.where(ys <= ystar, 1.0, np.where(ys == ystar + 1, gam, 0.0))
    return det, rnd


def run(s1, s2):
    need = {}
    for (x, xb, k), p in s1.items():
        for z in set(s2[k][1].tolist()):
            need.setdefault(x + xb, set()).add(int(z))
    reg1, reg2, ust = {}, {}, {}
    for d in need:
        M, _ = pc.schedule_matrix(d)
        ust[d] = pc.ustar_table(d)
        for z in need[d]:
            cells = pc.Cells(d, z)
            reg1[(d, z)] = pc.calibrate(cells, pc.exact_size_fn(M))
            reg2[(d, z)] = pc.calibrate(cells, pc.bound_size_fn(cells))
    pw = np.zeros(6)
    for (x, xb, k), p in s1.items():
        d = x + xb
        ki = k - pc.K0
        ys, zs, ps = s2[k]
        G = 100 * (d // 2 - x - ys) + k * zs + (d % 2) * 50
        a1 = np.array([reg1[(d, int(z))] for z in zs])
        a2 = np.array([reg2[(d, int(z))] for z in zs])
        r1 = (G >= a1[:, 0]) | ((G == a1[:, 1]) & (x <= a1[:, 2]))
        r2 = (G >= a2[:, 0]) | ((G == a2[:, 1]) & (x <= a2[:, 2]))
        r3 = (pc.Q1[d, x] + pc.Q2[ki, zs, ys]) / np.sqrt(2) >= pc.CRIT
        r4 = (x + ys) <= ust[d][zs, ki]
        det, rnd = ce_reject(x, d, ki, zs, ys)
        for j, r in enumerate((r1, r2, r3, r4, det)):
            pw[j] += p * float(np.sum(ps[r]))
        pw[5] += p * float(np.sum(ps * rnd))
    return pw


def mean_quota(s1):
    return float(sum(p * k for (x, xb, k), p in s1.items()))


def null_vectors(d, z, M):
    ust = pc.ustar_table(d)
    cells = pc.Cells(d, z)
    out = {}
    for name, fn in (("T1", pc.exact_size_fn(M)), ("T2", pc.bound_size_fn(cells))):
        g, tl, m, _ = pc.calibrate(cells, fn)
        out[name] = cells.tail(g) + np.where(cells.x <= m, cells.eq(tl), 0.0)
    r3 = np.zeros((pc.NK, d + 1))
    r4 = np.zeros((pc.NK, d + 1))
    for ki in range(pc.NK):
        for x in range(d + 1):
            with np.errstate(invalid="ignore"):
                q = pc.Q1[d, x] + pc.Q2[ki, z, :]
            ok = np.isfinite(q) & ((q / np.sqrt(2)) >= pc.CRIT)
            r3[ki, x] = float(np.sum(pc.PMF2[ki, z][ok]))
            u = ust[z, ki] - x
            r4[ki, x] = pc.CDF2P[ki, z, u + 1] if u >= 0 else 0.0
    out["T3"] = r3
    out["T4"] = r4
    return out
