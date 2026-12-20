from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import comb, lcm
ALPHA = F(1, 40)
METHODS = ('freeze_RD', 'freeze_score', 'bound_RD', 'bound_score')

@lru_cache(None)
def quota(N, a, b, rule='mix'):
    n = N // 2
    s = a + b + 1
    prob = 1 - F(sum((comb(n + 1, i) * comb(n + 1, s - i) for i in range(a + 1))), comb(N + 2, s))
    if rule == 'mix':
        p = F(1, 5) + F(3, 5) * prob
    elif rule == 'clip':
        p = min(F(4, 5), max(F(1, 5), prob))
    else:
        raise ValueError(rule)
    return round(N * p)

def support(N, d, k):
    return range(max(0, k + d - N), min(k, d) + 1)

def hg_num(N, d, k, x):
    if x < 0 or x > d or k < x or (k - x > N - d):
        return 0
    return comb(d, x) * comb(N - d, k - x)

class Test:

    def __init__(self, N, d, z, rule='mix'):
        assert N >= 10 and N % 10 == 0 and (0 <= d <= N) and (0 <= z <= N)
        self.N, self.n, self.d, self.z, self.rule = (N, N // 2, d, z, rule)
        self.ks = range(N // 5, 4 * N // 5 + 1)
        self.xs = support(N, d, self.n)
        self.scale = lcm(*(comb(N, k) for k in self.ks))
        self.denom = comb(N, self.n) * self.scale
        self.xmass = {x: hg_num(N, d, self.n, x) for x in self.xs}
        self.y = {}
        self.cum = {}
        for k in self.ks:
            self.y[k] = [(y, hg_num(N, z, k, y) * (self.scale // comb(N, k))) for y in support(N, z, k)]
            assert sum((w for y, w in self.y[k])) == self.scale
            total = 0
            self.cum[k] = [0]
            for _, w in self.y[k]:
                total += w
                self.cum[k].append(total)
        self.risk = {(u, k): F(d + z - u, self.n + N - k) - F(u, self.n + k) for u in range(d + z + 1) for k in self.ks}
        self.freeze_cache = {}
        self.bounds = {}

    def stat(self, x, k, y, score):
        return self.N * (F(self.d, 2) - x - y) + k * self.z if score else self.risk[x + y, k]

    def tails(self, x, k, t, score):
        if score:
            num = self.N * (self.d // 2 - x) + k * self.z - t
            if self.d % 2:
                num += self.N // 2
            ymax = num // self.N
        else:
            a = self.n + self.N - k
            b = self.n + k
            ymax = ((self.d + self.z) * b * t.denominator - a * b * t.numerator) // ((a + b) * t.denominator) - x
        pos = max(0, min(len(self.y[k]), ymax - self.y[k][0][0] + 1))
        return self.cum[k][pos]

    def envelope(self, t, score):
        return sum((self.xmass[x] * max((self.tails(x, k, t, score) for k in self.ks)) for x in self.xs))

    def bound_cutoff(self, score):
        if score in self.bounds:
            return self.bounds[score]
        options = sorted({self.stat(x, k, y, score) for x in self.xs for k in self.ks for y, _ in self.y[k]})
        lo, hi = (-1, len(options))
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            if self.envelope(options[mid], score) * ALPHA.denominator <= ALPHA.numerator * self.denom:
                hi = mid
            else:
                lo = mid
        cutoff = options[hi] if hi < len(options) else options[-1] + 1
        self.bounds[score] = cutoff
        return cutoff

    def frozen_cutoffs(self, H):
        if H in self.freeze_cache:
            return self.freeze_cache[H]
        hist = [defaultdict(int), defaultdict(int)]
        for x in self.xs:
            for i in support(self.d, H, x):
                mult = hg_num(self.d, H, x, i) * comb(self.N - self.d, self.n - x)
                k = quota(self.N, i, H - i, self.rule)
                for y, w in self.y[k]:
                    hist[0][self.risk[x + y, k]] += mult * w
                    hist[1][self.N * (self.d // 2 - x - y) + k * self.z + self.d % 2 * self.n] += mult * w
        cuts = []
        for h in hist:
            assert sum(h.values()) == self.denom
            tail = 0
            cutoff = max(h) + 1
            for t in sorted(h, reverse=True):
                tail += h[t]
                if tail * ALPHA.denominator > ALPHA.numerator * self.denom:
                    break
                cutoff = t
            cuts.append(cutoff)
        self.freeze_cache[H] = cuts
        return cuts

    def rejection(self, both, Aonly, Bonly):
        neither = self.d - both - Aonly - Bonly
        assert min(both, Aonly, Bonly, neither) >= 0
        mass = defaultdict(int)
        for i in range(both + 1):
            for j in range(Aonly + 1):
                for h in range(Bonly + 1):
                    a, b = (i + j, both - i + Bonly - h)
                    k = quota(self.N, a, b, self.rule)
                    ways = comb(both, i) * comb(Aonly, j) * comb(Bonly, h)
                    for v in range(neither + 1):
                        x = i + j + h + v
                        if x in self.xs:
                            mass[x, k, a + b] += ways * comb(neither, v) * comb(self.N - self.d, self.n - x)
        assert sum(mass.values()) == comb(self.N, self.n)
        out = [0] * 4
        limit = [self.bound_cutoff(j) for j in range(2)]
        for (x, k, H), w in mass.items():
            cut = self.frozen_cutoffs(H) + limit
            for j, t in enumerate(cut):
                out[j] += w * self.tails(x, k, t, j % 2)
        rates = [F(s, self.denom) for s in out]
        for j in (0, 1):
            assert rates[j + 2] <= F(self.envelope(limit[j], j), self.denom) <= ALPHA
            if not Aonly + Bonly:
                assert rates[j] <= ALPHA
        return rates


def enumerate_patterns(N=100, d=30, z=40, budgets=(0, 1, 3, 5, 9, 30), wanted=((18, 0, 0, 12), (18, 9, 0, 3))):
    ex = Test(N, d, z, 'mix')
    n = ex.n
    width = N + 1
    size = (d + 1) * width
    survive = [comb(N - d, n - x) for x in range(d + 1)]
    choose = [[comb(l, i) for i in range(l + 1)] for l in range(d + 1)]

    def kernel(t, score):
        arr = [0] * size
        for x in range(d + 1):
            for k in ex.ks:
                arr[x * width + k] = survive[x] * ex.tails(x, k, t, score)
        return arr
    frozen = [[kernel(t, j) for j, t in enumerate(ex.frozen_cutoffs(h))] for h in range(d + 1)]
    table = []
    curves = []
    for aa in range(d + 1):
        for bb in range(d - aa + 1):
            for both in range(d - aa - bb + 1):
                neither = d - both - aa - bb
                row = defaultdict(int)
                rd = sc = 0
                for i, ci in enumerate(choose[both]):
                    for j, cj in enumerate(choose[aa]):
                        for l, cl in enumerate(choose[bb]):
                            ea, eb = (i + j, both - i + bb - l)
                            k = quota(N, ea, eb, 'mix')
                            base = (i + j + l) * width + k
                            w = ci * cj * cl
                            f, g = frozen[ea + eb]
                            for v, cv in enumerate(choose[neither]):
                                ix = base + v * width
                                weight = w * cv
                                row[ix] += weight
                                rd += weight * f[ix]
                                sc += weight * g[ix]
                assert sum((w * survive[idx // width] for idx, w in row.items())) == comb(N, n)
                table.append((list(row.keys()), list(row.values())))
                curves.append(((both, aa, bb, neither), rd, sc))
    assert len(table) == comb(d + 3, 3)

    def pct(v):
        return float(F(100 * v, ex.denom))

    def over_patterns(wt):
        return [sum((wt[k] * v for k, v in zip(keys, values))) for keys, values in table]
    support_s = sorted({int(ex.stat(x, k, y, True)) for x in ex.xs for k in ex.ks for y, _ in ex.y[k]})
    lo = -1
    hi = support_s.index(ex.bound_cutoff(True))
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if max(over_patterns(kernel(support_s[mid], True))) * 40 <= ex.denom:
            hi = mid
        else:
            lo = mid
    high = kernel(support_s[hi], True)
    low = kernel(support_s[lo], True)

    def tied(max_x):
        return over_patterns([u if ix // width <= max_x else v for ix, (u, v) in enumerate(zip(low, high))])
    low_x, high_x = (-1, d)
    while low_x + 1 < high_x:
        mid = (low_x + high_x) // 2
        if max(tied(mid)) * 40 <= ex.denom:
            low_x = mid
        else:
            high_x = mid
    calibrated = tied(low_x)
    assert max(calibrated) * 40 <= ex.denom < max(tied(high_x)) * 40
    rows = []
    for h in budgets:
        use = [i for i, r in enumerate(curves) if sum(r[0][1:3]) <= h]
        rows.append(dict(largest_switches=h,
                         frozen_pooled=max(pct(curves[i][1]) for i in use),
                         frozen_score=max(pct(curves[i][2]) for i in use),
                         calibrated=max(pct(calibrated[i]) for i in use)))
    worst = max(range(len(curves)), key=lambda i: curves[i][1])
    patterns = {}
    for i, (s, rd, sc) in enumerate(curves):
        if s in wanted:
            patterns[s] = dict(frozen_pooled=pct(rd), frozen_score=pct(sc), calibrated=pct(calibrated[i]))
    return dict(n_patterns=len(curves), budgets=rows, worst_pooled_pattern=curves[worst][0], patterns=patterns,
                tie_cutoff_x=low_x)
