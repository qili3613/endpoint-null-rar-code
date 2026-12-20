import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from rar_endpoint_null import replay
from rar_endpoint_null.paths import RESULTS

res = replay.enumerate_patterns()
with (RESULTS / "table1_replay.csv").open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["largest_switches", "frozen_replay_pooled_pct", "frozen_replay_score_pct", "calibrated_score_pct"])
    for r in res["budgets"]:
        w.writerow([r["largest_switches"], f"{r['frozen_pooled']:.6f}", f"{r['frozen_score']:.6f}", f"{r['calibrated']:.6f}"])
out = dict(n_patterns=res["n_patterns"], worst_pooled_pattern=list(res["worst_pooled_pattern"]),
           tie_cutoff_x=res["tie_cutoff_x"],
           patterns={",".join(map(str, k)): v for k, v in res["patterns"].items()})
(RESULTS / "replay_summary.json").write_text(json.dumps(out, indent=1))
print("replay enumeration done", res["n_patterns"], "patterns")
