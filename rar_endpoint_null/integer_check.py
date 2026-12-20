from fractions import Fraction
from math import comb

SCALE = 10 ** 24


def floored_pmf(pop, succ, draws):
    lo, hi = max(0, draws - (pop - succ)), min(succ, draws)
    total = comb(pop, draws)
    term = comb(succ, lo) * comb(pop - succ, draws - lo)
    out = {}
    for i in range(lo, hi + 1):
        out[i] = term * SCALE // total
        if i < hi:
            term = term * (succ - i) * (draws - i) // ((i + 1) * (pop - succ - draws + i + 1))
    return out


def cumulative(pmf):
    keys = sorted(pmf)
    cum, run = {}, 0
    for k in keys:
        run += pmf[k]
        cum[k] = run
    return keys[0], keys[-1], cum


def cdf_at(c, u):
    lo, hi, cum = c
    if u < lo:
        return 0
    return cum[min(u, hi)]


def posterior_quota(N, a, ea, eb):
    n = N // 2
    s = ea + eb + 1
    lo = max(0, s - (n + 1))
    term = comb(n + 1, lo) * comb(n + 1, s - lo)
    acc = 0
    for i in range(lo, ea + 1):
        acc += term
        term = term * (n + 1 - i) * (s - i) // ((i + 1) * (n + 2 - s + i))
    q = 1 - Fraction(acc, comb(N + 2, s))
    return round(N * (Fraction(a) + (1 - 2 * Fraction(a)) * q))


def reference_cutoff(px, cy, d, z, alpha):
    lim = alpha * SCALE * SCALE
    slack = (d + z + 2) * SCALE + (d + 1) * (z + 1)

    def lower(u):
        return sum(p * cdf_at(cy, u - x) for x, p in px.items())
    lo, hi = -1, d + z + 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if lower(mid) + slack <= lim:
            lo = mid
        else:
            hi = mid
    assert lower(lo + 1) > lim
    return lo


def fixed_allocation_size(N=10000, H=1800, d=3000, z=3000, a=Fraction(1, 5), alpha=Fraction(1, 40)):
    n = N // 2
    pe = floored_pmf(N, H, n)
    pd = floored_pmf(N, d, n)
    cuts = {}
    lower = 0
    for e, fe in pe.items():
        if fe == 0:
            continue
        k = posterior_quota(N, a, e, H - e)
        if k not in cuts:
            cy = cumulative(floored_pmf(N, z, k))
            cuts[k] = (reference_cutoff(pd, cy, d, z, alpha), cy)
        ck, cy = cuts[k]
        late = floored_pmf(N - H, d - H, n - e)
        inner = sum(fv * cdf_at(cy, ck - e - v) for v, fv in late.items() if fv)
        lower += fe * inner
    low = Fraction(lower, SCALE ** 3)
    high = low + Fraction((H + 1) + (d - H + 1) + (z + 1), SCALE)
    return low, high, len(cuts)
