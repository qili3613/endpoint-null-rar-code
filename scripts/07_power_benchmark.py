import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from rar_endpoint_null import design as pc
from rar_endpoint_null import six_tests as st
from rar_endpoint_null.paths import RESULTS
from rar_endpoint_null.scenarios import benchmark

TESTS = ["calibrated_score", "quota_bound", "inverse_normal_combination", "fixed_allocation_stratified",
         "conditional_error", "conditional_error_randomised"]
rows = []
for i, sc in enumerate(benchmark(), 1):
    segs = st.segs_from(sc["benefit"], sc["early_both"], sc["early_a_only"], sc["early_b_only_common"],
                        sc["early_b_only_saved"])
    s1 = st.stage1_segs(segs)
    pw = st.run(s1, pc.stage2(sc["b_deaths_cohort2"] - sc["benefit"], sc["b_deaths_cohort2"]))
    rows.append([f"B{i}"] + list(sc.values()) + [f"{st.mean_quota(s1):.6f}"] + [f"{100 * v:.6f}" for v in pw])
    print(f"B{i}", np.round(100 * pw, 2), flush=True)
with (RESULTS / "power_benchmark.csv").open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["id"] + list(benchmark()[0].keys()) + ["mean_k"] + [t + "_pct" for t in TESTS])
    w.writerows(rows)
pre = list(csv.DictReader((RESULTS / "power_prespecified.csv").open()))
ben = list(csv.DictReader((RESULTS / "power_benchmark.csv").open()))
with (RESULTS / "tableS3_crosswalk.csv").open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["prespecified", "benchmark", "calibrated_score_pct"])
    for p in pre:
        if p["benefit"] == "0":
            continue
        for b in ben:
            if b["benefit"] != "0" and all(abs(float(p[t + "_pct"]) - float(b[t + "_pct"])) < 1e-4 for t in TESTS[:4]):
                w.writerow([p["id"], b["id"], p["calibrated_score_pct"]])
print("benchmark power done")
