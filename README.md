# Code for "When early outcomes drive response-adaptive randomisation"

This repository reproduces every number, table and figure in the paper "When early outcomes drive response-adaptive randomisation. Limits of randomisation replay and stage stratification" and its supplemental material.

All rejection probabilities are exact. They come from full enumeration of the randomisation for fixed potential outcomes, without simulation. Limiting probabilities use numerical integration, and the 10,000 per cohort result uses integer arithmetic with guaranteed bounds.

## Requirements

- Python 3.13
- NumPy 2.5.3 and Matplotlib 3.11.2 (pinned in requirements.txt)
- The figures use Liberation Sans, or Arial or Helvetica where Liberation Sans is not installed. The numbers do not depend on the font.

## How to run

```
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python run_all.py
```

On Windows, activate the environment with `.venv\Scripts\activate`.

run_all.py runs the 10 numbered scripts in order, then compares every computed value with the value printed in the paper. It finishes with "All 452 reported values match the paper". The full run takes about 3 minutes on a laptop. Each script can also be run on its own from the repository root, for example `python scripts/05_grid_2091.py`. Scripts 02, 09 and 10 read results written by earlier scripts.

All paths are set relative to the repository root, so the code runs from any location.

## What each script produces

| Script | Output in results/ or figures/ | Paper |
|---|---|---|
| 01_replay_enumeration.py | table1_replay.csv, replay_summary.json | Abstract, Table 1, replay rows of Table 2 |
| 02_worked_patterns.py | table2_worked_patterns.csv | Table 2 |
| 03_fixed_allocation_size.py | table3_fixed_allocation.csv | Table 3 (100 to 2,500 per cohort and the limit) |
| 04_fixed_allocation_10000_integer.py | table3_10000_integer.json | Table 3 (10,000 per cohort), Supplemental S1b |
| 05_grid_2091.py | grid_2091_fixed_allocation.csv | Results text, Supplemental Table S4 note |
| 06_power_prespecified.py | power_prespecified.csv, tableS4_worst_patterns.csv | Supplemental Tables S1 and S4 |
| 07_power_benchmark.py | power_benchmark.csv, tableS3_crosswalk.csv | Supplemental Tables S2 and S3 |
| 08_s1b_limits.py | s1b_limits.json | Supplemental S1b |
| 09_results_text.py | results_text.json | Summary numbers in the Results text |
| 10_figures.py | figure1 and figure2 (PDF, PNG, TIFF), figure2_data.csv | Figures 1 and 2 |

tests/check_reported_values.py holds the comparison with the paper, and tests/reported_values.json holds the values as printed.

## Code layout

- rar_endpoint_null/design.py. The 2-cohort design, quota rule, hypergeometric tables, timing patterns and calibration of the calibrated score and quota-bound tests.
- rar_endpoint_null/six_tests.py. Exact power of all 6 tests, including both conditional error tests.
- rar_endpoint_null/replay.py. Exact integer enumeration of frozen replay over all 5,456 timing patterns.
- rar_endpoint_null/stratified.py. The fixed-allocation stratified test, its limit and the unequal-mortality extension.
- rar_endpoint_null/integer_check.py. Integer bounds for the fixed-allocation stratified test at 10,000 per cohort.
- rar_endpoint_null/scenarios.py. The 24 prespecified and 25 benchmark scenarios.

## Licence

MIT. See LICENSE.

## Citation

See CITATION.cff. The paper reference will be added on publication.
