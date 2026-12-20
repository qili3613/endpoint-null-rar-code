import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from rar_endpoint_null import design as pc
from rar_endpoint_null import six_tests as st
from rar_endpoint_null.paths import RESULTS
from rar_endpoint_null.scenarios import prespecified

TESTS = ["calibrated_score", "quota_bound", "inverse_normal_combination", "fixed_allocation_stratified",
         "conditional_error", "conditional_error_randomised"]
with (RESULTS / "power_prespecified.csv").open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["id", "trend", "timing", "b_deaths_cohort2", "benefit", "early_a", "early_b", "final_a", "final_b",
                "mean_k"] + [t + "_pct" for t in TESTS])
    for i, sc in enumerate(prespecified(), 1):
        s1 = pc.stage1(sc["eA"], sc["dA"], sc["eB"], sc["dB"])
        pw = st.run(s1, pc.stage2(sc["dA2"], sc["dB2"]))
        w.writerow([f"P{i}", sc["trend"], sc["timing"], sc["dB2"], sc["delta"], sc["eA"], sc["eB"], sc["dA"], sc["dB"],
                    f"{st.mean_quota(s1):.6f}"] + [f"{100 * v:.6f}" for v in pw])
        print(f"P{i}", np.round(100 * pw, 2), flush=True)
M, scheds = pc.schedule_matrix(30)
with (RESULTS / "tableS4_worst_patterns.csv").open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["cohort1_deaths", "cohort2_deaths", "test", "max_rejection_pct", "early_both", "early_a_only",
                "early_b_only", "late_both"])
    for z in (30, 40):
        for name, r in zip(TESTS[:4], st.null_vectors(30, z, M).values()):
            v = M @ r.ravel()
            i = int(np.argmax(v))
            w.writerow([30, z, name, f"{100 * v[i]:.6f}"] + list(scheds[i]))
print("prespecified power done")
