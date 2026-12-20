import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from rar_endpoint_null.integer_check import fixed_allocation_size
from rar_endpoint_null.paths import RESULTS

lo, hi, nk = fixed_allocation_size()
(RESULTS / "table3_10000_integer.json").write_text(json.dumps(dict(
    participants_per_cohort=10000, lower_bound_pct=f"{100 * float(lo):.15g}", upper_bound_pct=f"{100 * float(hi):.15g}",
    quotas_checked=nk), indent=1))
print("integer check at 10,000 per cohort", f"{100 * float(lo):.15g}", f"{100 * float(hi):.15g}")
