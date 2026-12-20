import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from rar_endpoint_null import stratified as js
from rar_endpoint_null.paths import RESULTS

rows = []
for N in (100, 200, 500, 1000, 2500):
    E, D = round(0.18 * N), round(0.30 * N)
    rows.append((N, 100 * js.t4_size(N, E, D, D, lambda ea, eb, N=N: js.quota(N, 0.2, ea, eb))))
rows.append(("limit", 100 * js.limit(0.18, 0.30, 0.2)))
with (RESULTS / "table3_fixed_allocation.csv").open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["participants_per_cohort", "rejection_pct"])
    for N, v in rows:
        w.writerow([N, f"{v:.6f}"])
print("fixed-allocation sizes done")
