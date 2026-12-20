import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from rar_endpoint_null.paths import RESULTS

HERE = Path(__file__).resolve().parent
REPORTED = json.loads((HERE / "reported_values.json").read_text())
TESTS = ["calibrated_score", "quota_bound", "inverse_normal_combination", "fixed_allocation_stratified",
         "conditional_error", "conditional_error_randomised"]
checked, failed = 0, []


def same(label, value, reported):
    global checked
    checked += 1
    reported = str(reported).replace(",", "")
    places = len(reported.split(".")[1]) if "." in reported else 0
    if f"{float(value):.{places}f}" != reported:
        failed.append(f"{label}: computed {value}, reported {reported}")


def equal(label, value, reported):
    global checked
    checked += 1
    if value != reported:
        failed.append(f"{label}: computed {value}, reported {reported}")


def rows(name):
    return list(csv.DictReader((RESULTS / name).open()))


t1 = rows("table1_replay.csv")
for col, key in (("frozen_replay_pooled_pct", "frozen_pooled"), ("frozen_replay_score_pct", "frozen_score"),
                 ("calibrated_score_pct", "calibrated")):
    for r, rep in zip(t1, REPORTED["table1"][key]):
        same(f"Table 1 {key} {r['largest_switches']}", r[col], rep)
t2 = rows("table2_worked_patterns.csv")
cols = ["frozen_replay_pooled_pct", "frozen_replay_score_pct"] + [t + "_pct" for t in TESTS]
for r, key in zip(t2, ("18,0,0,12", "18,9,0,3")):
    for c, rep in zip(cols, REPORTED["table2"][key]):
        same(f"Table 2 {key} {c}", r[c], rep)
t3 = {r["participants_per_cohort"]: r["rejection_pct"] for r in rows("table3_fixed_allocation.csv")}
for k, rep in REPORTED["table3"].items():
    if k == "10000":
        integer = json.loads((RESULTS / "table3_10000_integer.json").read_text())
        same("Table 3 10000 lower", integer["lower_bound_pct"], rep)
        same("Table 3 10000 upper", integer["upper_bound_pct"], rep)
        equal("Integer bounds 15 figures", (integer["lower_bound_pct"], integer["upper_bound_pct"]),
              (REPORTED["text"]["integer_10000"],) * 2)
    else:
        same(f"Table 3 {k}", t3[k], rep)
pre = {r["id"]: r for r in rows("power_prespecified.csv")}
for i, rep in REPORTED["tableS1"].items():
    same(f"Table S1 {i} mean K", pre[i]["mean_k"], rep["mean_k"])
    for t in TESTS:
        same(f"Table S1 {i} {t}", pre[i][t + "_pct"], rep[t])
ben = {r["id"]: r for r in rows("power_benchmark.csv")}
for i, rep in REPORTED["tableS2"].items():
    same(f"Table S2 {i} mean K", ben[i]["mean_k"], rep["mean_k"])
    for t in TESTS:
        same(f"Table S2 {i} {t}", ben[i][t + "_pct"], rep[t])
cw = rows("tableS3_crosswalk.csv")
equal("Table S3 pairs", [[r["prespecified"], r["benchmark"]] for r in cw], [r[:2] for r in REPORTED["tableS3"]])
for r, rep in zip(cw, REPORTED["tableS3"]):
    same(f"Table S3 {r['prespecified']}", r["calibrated_score_pct"], rep[2])
s4 = rows("tableS4_worst_patterns.csv")
for r, rep in zip(s4, REPORTED["tableS4"]):
    equal(f"Table S4 {rep['totals']} {rep['test']} totals and test",
          (f"{r['cohort1_deaths']}, {r['cohort2_deaths']}", r["test"]), (rep["totals"], rep["test"]))
    same(f"Table S4 {rep['totals']} {rep['test']}", r["max_rejection_pct"], rep["value"])
    equal(f"Table S4 {rep['totals']} {rep['test']} pattern",
          f"({r['early_both']}, {r['early_a_only']}, {r['early_b_only']}, {r['late_both']})", rep["pattern"])
tx = REPORTED["text"]
grid = rows("grid_2091_fixed_allocation.csv")
equal("Grid pairs", len(grid), tx["grid_pairs"])
over = [g for g in grid if float(g["max_rejection_pct"]) > 2.5 + 1e-9]
equal("Grid exceedances", len(over), tx["grid_exceed"])
same("Grid largest", max(float(g["max_rejection_pct"]) for g in grid), tx["grid_max"])
for g in over:
    key = f"grid_{g['cohort1_deaths']}_{g['cohort2_deaths']}"
    same(key, g["max_rejection_pct"], tx[key])
    equal(key + " joint null", (g["early_a_only"], g["early_b_only"]), ("0", "0"))
rs = json.loads((RESULTS / "replay_summary.json").read_text())
equal("Timing patterns", rs["n_patterns"], tx["n_patterns"])
equal("Worst pooled pattern", rs["worst_pooled_pattern"], tx["worst_pooled_pattern"])
s1b = json.loads((RESULTS / "s1b_limits.json").read_text())
same("S1b equal mortality limit", s1b["limit_equal_mortality_pct"], tx["limit_equal"])
same("S1b 40% cohort-2 limit", s1b["limit_cohort2_40pct_direct"], tx["limit_unequal"])
equal("S1b routes agree to 1e-11", s1b["routes_agree_within"] < 1e-11, True)
same("S1b threshold rule", s1b["threshold_rule_pct"], tx["threshold"])
rt = json.loads((RESULTS / "results_text.json").read_text())
for key, rep in (("prespecified_null_calibrated_range", "null_calibrated"),
                 ("prespecified_null_combination_range", "null_combination"),
                 ("prespecified_power_calibrated_range", "power_range"), ("gain_range", "gain_range")):
    for v, r in zip(rt[key], tx[rep]):
        same(key, v, r)
for key, rep in (("mean_gain_over_better_simple", "mean_gain"), ("mean_gain_over_combination", "gain_combination"),
                 ("mean_gain_over_conditional_error", "gain_ce"), ("mean_gain_over_fixed_allocation", "gain_fixed"),
                 ("mean_randomised_gain", "randomised_gain")):
    same(key, rt[key], tx[rep])
equal("Gains below 2 points", rt["gains_below_2_points"], tx["gains_below_2"])
equal("Distinct benefit scenarios", rt["distinct_benefit_scenarios"], tx["distinct"])
for key, rep in (("quota_bound", "beats_quota"), ("combination", "beats_combination"),
                 ("conditional_error", "beats_ce"), ("fixed_allocation", "beats_fixed")):
    equal(f"Calibrated beats {key}", rt["calibrated_beats"][key], tx[rep])
equal("Randomised beats calibrated", rt["randomised_beats_calibrated"], tx["randomised_beats"])
equal("Conditional error ahead", rt["conditional_error_ahead"], tx["ce_ahead"])
equal("Fixed allocation ahead", rt["fixed_allocation_ahead"], tx["fixed_ahead"])
if failed:
    print("\n".join(failed))
    print(f"{len(failed)} of {checked} reported values differ")
    sys.exit(1)
print(f"All {checked} reported values match the paper")
