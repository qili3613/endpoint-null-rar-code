import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from rar_endpoint_null.paths import RESULTS

T = ["calibrated_score", "quota_bound", "inverse_normal_combination", "fixed_allocation_stratified",
     "conditional_error", "conditional_error_randomised"]


def load(name):
    rows = list(csv.DictReader((RESULTS / name).open()))
    return rows, np.array([[float(r[t + "_pct"]) for t in T] for r in rows])


pre, P = load("power_prespecified.csv")
ben, B = load("power_benchmark.csv")
nul = np.array([r["benefit"] == "0" for r in pre])
alt = ~nul
gain = P[alt, 0] - np.maximum(P[alt, 1], P[alt, 2])
keep = [i for i, r in enumerate(ben) if r["benefit"] != "0" and not any(
    np.allclose(B[i, :4], P[j, :4], atol=1e-4) for j in np.nonzero(alt)[0])]
D = np.vstack([P[alt], B[keep]])
ids = [r["id"] for r, a in zip(pre, alt) if a] + [ben[i]["id"] for i in keep]
out = dict(
    prespecified_null_calibrated_range=[P[nul, 0].min(), P[nul, 0].max()],
    prespecified_null_combination_range=[P[nul, 2].min(), P[nul, 2].max()],
    prespecified_power_calibrated_range=[P[alt, 0].min(), P[alt, 0].max()],
    mean_gain_over_better_simple=gain.mean(), gain_range=[gain.min(), gain.max()],
    gains_below_2_points=int((gain < 2).sum()),
    mean_gain_over_combination=(P[alt, 0] - P[alt, 2]).mean(),
    mean_gain_over_conditional_error=(P[alt, 0] - P[alt, 4]).mean(),
    mean_gain_over_fixed_allocation=(P[alt, 0] - P[alt, 3]).mean(),
    fixed_allocation_ahead_prespecified=[pre[i]["id"] for i in np.nonzero(alt)[0] if P[i, 3] > P[i, 0]],
    mean_randomised_gain=(P[alt, 5] - P[alt, 0]).mean(),
    distinct_benefit_scenarios=len(D),
    calibrated_beats=dict(quota_bound=int((D[:, 0] > D[:, 1]).sum()), combination=int((D[:, 0] > D[:, 2]).sum()),
                          conditional_error=int((D[:, 0] > D[:, 4]).sum()),
                          fixed_allocation=int((D[:, 0] > D[:, 3]).sum())),
    randomised_beats_calibrated=int((D[:, 5] > D[:, 0]).sum()),
    conditional_error_ahead=[ids[i] for i in range(len(D)) if D[i, 4] > D[i, 0]],
    fixed_allocation_ahead=[ids[i] for i in range(len(D)) if D[i, 3] > D[i, 0]],
)
(RESULTS / "results_text.json").write_text(json.dumps(out, indent=1, default=float))
print("results text summary done")
