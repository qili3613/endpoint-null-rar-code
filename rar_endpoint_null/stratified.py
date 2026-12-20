from fractions import Fraction as F
from math import comb, sqrt, pi
from statistics import NormalDist
import numpy as np

ND = NormalDist()
C = ND.inv_cdf(0.975)


def limit(h, p, a):
    rho = sqrt(h * (1 - p) / (p * (1 - h)))
    vs = np.linspace(-9, 9, 200001)
    dv = vs[1] - vs[0]
    phi = np.exp(-vs ** 2 / 2) / sqrt(2 * pi)
    u = a + (1 - 2 * a) * np.array([ND.cdf(v) for v in vs])
    b = rho / np.sqrt(1 + 4 * u * (1 - u))
    arg = (C - b * vs) / np.sqrt(1 - b ** 2)
    return float(np.sum(phi * np.array([1 - ND.cdf(x) for x in arg])) * dv)


def hyp(pop, succ, draws):
    t = comb(pop, draws)
    return np.array([comb(succ, i) * comb(pop - succ, draws - i) / t if draws - i >= 0 else 0.0 for i in range(min(succ, draws) + 1)])


def quota(N, floor, ea, eb):
    n = N // 2
    s = ea + eb + 1
    q = 1 - F(sum(comb(n + 1, i) * comb(n + 1, s - i) for i in range(ea + 1)), comb(N + 2, s))
    return round(N * (F(floor) + (1 - 2 * F(floor)) * q))


def t4_size(N, E, Dd, Z, rule):
    n = N // 2
    pe = hyp(N, E, n)
    p1 = hyp(N, Dd, n)
    cache = {}

    def ustar(k):
        if k not in cache:
            cdf = np.cumsum(np.convolve(p1, hyp(N, Z, k)))
            ok = np.nonzero(cdf <= 0.025 + 1e-13)[0]
            cache[k] = ok[-1] if len(ok) else -1
        return cache[k]

    tot = 0.0
    for ea, w in enumerate(pe):
        if w < 1e-16:
            continue
        eb = E - ea
        if eb < 0 or eb > n:
            continue
        k = rule(ea, eb)
        late = hyp(N - E, Dd - E, n - ea)
        us = ustar(k)
        cy = np.cumsum(hyp(N, Z, k))
        for l, wl in enumerate(late):
            ymax = us - (ea + l)
            if ymax >= 0:
                tot += w * wl * cy[min(ymax, len(cy) - 1)]
    return tot


Phi = np.vectorize(ND.cdf)


def simpson(y, x):
    h = x[1] - x[0]
    return h / 3 * (y[0] + y[-1] + 4 * y[1:-1:2].sum() + 2 * y[2:-1:2].sum())


def limit_unequal(p1, p2, h, a=0.2, alpha=0.025):
    c = ND.inv_cdf(1 - alpha)
    rho = sqrt(h * (1 - p1) / (p1 * (1 - h)))
    kappa = p2 * (1 - p2) / (p1 * (1 - p1))
    v = np.linspace(-12, 12, 240001)
    phi = np.exp(-v ** 2 / 2) / sqrt(2 * np.pi)
    u = a + (1 - 2 * a) * Phi(v)
    r2 = 4 * kappa * u * (1 - u)
    direct = simpson(phi * (1 - Phi((c * np.sqrt(1 + r2) - rho * v) / np.sqrt(1 - rho ** 2 + r2))), v)
    w = v[v >= 0]
    uw = u[v >= 0]
    d = 1 + 4 * kappa * uw * (1 - uw)
    b = rho / np.sqrt(d)
    db = 2 * rho * kappa * (2 * uw - 1) * (1 - 2 * a) * np.exp(-w ** 2 / 2) / sqrt(2 * np.pi) / d ** 1.5
    dens = lambda x: np.exp(-(x * x - 2 * b * x * c + c * c) / (2 * (1 - b * b))) / (2 * np.pi * np.sqrt(1 - b * b))
    plackett = alpha + simpson(db * (dens(w) - dens(-w)), w)
    return 100 * direct, 100 * plackett


def threshold_rule(ea, eb):
    return 80 if eb - ea >= 6 else (20 if ea - eb >= 6 else 50)
