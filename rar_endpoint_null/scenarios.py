BENCHMARK = [
    (40, 0, 12, 0, 0, 0), (40, 0, 12, 6, 0, 0), (40, 0, 12, 0, 6, 0),
    (40, 5, 12, 0, 0, 0), (40, 5, 12, 6, 0, 0), (40, 5, 12, 0, 6, 0), (40, 5, 12, 0, 0, 5),
    (40, 10, 12, 0, 0, 0), (40, 10, 12, 6, 0, 0), (40, 10, 12, 0, 6, 0), (40, 10, 12, 0, 0, 10),
    (30, 0, 12, 0, 0, 0), (30, 0, 12, 6, 0, 0), (30, 0, 12, 0, 6, 0),
    (30, 5, 12, 0, 0, 0), (30, 5, 12, 6, 0, 0), (30, 5, 12, 0, 6, 0), (30, 5, 12, 0, 0, 5),
    (30, 10, 12, 0, 0, 0), (30, 10, 12, 6, 0, 0), (30, 10, 12, 0, 6, 0), (30, 10, 12, 0, 0, 10),
    (40, 0, 18, 0, 0, 0), (40, 0, 18, 9, 0, 0), (40, 0, 5, 25, 0, 0),
]
BENCHMARK_FIELDS = ["b_deaths_cohort2", "benefit", "early_both", "early_a_only", "early_b_only_common",
                    "early_b_only_saved"]


def prespecified():
    out = []
    for trend, dB2 in (("trend", 40), ("no trend", 30)):
        for timing in ("concordant", "late first", "early harm"):
            for delta in (0, 5, 10, 15):
                dA = 30 - delta
                if timing == "concordant":
                    eB, eA = 18, round(0.6 * dA)
                elif timing == "late first":
                    eB, eA = 18, min(dA, 18)
                else:
                    eB, eA = 12, min(dA, 18)
                out.append(dict(trend=trend, timing=timing, delta=delta, eA=eA, dA=dA, eB=eB, dB=30,
                                dA2=dB2 - delta, dB2=dB2))
    return out


def benchmark():
    return [dict(zip(BENCHMARK_FIELDS, row)) for row in BENCHMARK]
