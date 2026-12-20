import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from rar_endpoint_null import design as pc
from rar_endpoint_null.paths import RESULTS

with (RESULTS / "grid_2091_fixed_allocation.csv").open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["cohort1_deaths", "cohort2_deaths", "max_rejection_pct", "early_both", "early_a_only", "early_b_only",
                "late_both"])
    for d in range(10, 51):
        M, scheds = pc.schedule_matrix(d)
        ust = pc.ustar_table(d)
        x = np.arange(d + 1)
        for z in range(10, 61):
            r4 = np.zeros((pc.NK, d + 1))
            for ki in range(pc.NK):
                u = ust[z, ki] - x
                r4[ki] = np.where(u >= 0, pc.CDF2P[ki, z, np.clip(u, -1, pc.N) + 1], 0.0)
            v = M @ r4.ravel()
            i = int(np.argmax(v))
            w.writerow([d, z, f"{100 * v[i]:.10f}"] + list(scheds[i]))
        del M
print("grid of 2,091 pairs done")
