import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from rar_endpoint_null import stratified as js
from rar_endpoint_null.paths import RESULTS

worst = 0.0
for p1 in (0.2, 0.4, 0.7):
    for p2 in (0.1, 0.3, 0.5, 0.8):
        for a in (0.05, 0.2, 0.35):
            for alpha in (0.01, 0.025, 0.05):
                d1, d2 = js.limit_unequal(p1, p2, 0.6 * p1, a, alpha)
                assert d1 > 100 * alpha
                worst = max(worst, abs(d1 - d2))
direct, plackett = js.limit_unequal(0.3, 0.4, 0.18)
out = dict(limit_equal_mortality_pct=100 * js.limit(0.18, 0.30, 0.2),
           limit_cohort2_40pct_direct=direct, limit_cohort2_40pct_plackett=plackett,
           routes_agree_within=abs(direct - plackett), settings_checked=108, largest_gap_between_routes=worst,
           threshold_rule_pct=100 * js.t4_size(100, 40, 50, 51, js.threshold_rule))
(RESULTS / "s1b_limits.json").write_text(json.dumps(out, indent=1))
print("S1b limits done")
