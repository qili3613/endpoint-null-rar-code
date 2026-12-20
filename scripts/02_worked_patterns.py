import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from rar_endpoint_null import design as pc
from rar_endpoint_null import six_tests as st
from rar_endpoint_null.paths import RESULTS

replay = json.loads((RESULTS / "replay_summary.json").read_text())["patterns"]
names = ["calibrated_score", "quota_bound", "inverse_normal_combination", "fixed_allocation_stratified",
         "conditional_error", "conditional_error_randomised"]
with (RESULTS / "table2_worked_patterns.csv").open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["early_both", "early_a_only", "early_b_only", "late_both", "frozen_replay_pooled_pct",
                "frozen_replay_score_pct"] + [n + "_pct" for n in names])
    for both, aonly in ((18, 0), (18, 9)):
        late = 30 - both - aonly
        segs = st.segs_from(0, both, aonly, 0, 0)
        pw = st.run(st.stage1_segs(segs), pc.stage2(40, 40))
        rp = replay[f"{both},{aonly},0,{late}"]
        w.writerow([both, aonly, 0, late, f"{rp['frozen_pooled']:.6f}", f"{rp['frozen_score']:.6f}"] +
                   [f"{100 * v:.6f}" for v in pw])
print("worked patterns done")
