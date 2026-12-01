# Bias-and-standard-error diagnostic (stored data only; exploratory by data reuse)
Run: `run_li13.py` sha256 `1af05475...862`, one process, seconds, stored data only. Outputs `results/li13_results.json`, `results/li13_cells_{main,bw}.csv`. A smoke run was seen before the plan was committed; nothing changed after.
**G0 passed**: recomputed hits equal `L_coverage.csv` (52 cells) and `L_bw_coverage.csv` (52 cells) exactly.

| Bar | main window | BW window |
|---|---|---|
| BL1 within 0.05 in >= 90% of cells | 100% (**PASS**) | 100% (**PASS**) |
| BL2 max abs error <= 0.10 | 0.047 (**PASS**) | 0.038 (**PASS**) |
| BL3 RMSE <= 0.5 x const-0.95 and <= const-median | 0.010 vs 0.899 / 0.147 (**PASS**) | 0.014 vs 0.577 / 0.490 (**PASS**) |
| BL4 Spearman >= 0.9 | **0.818 (FAIL)** | 0.962 (**PASS**) |
| Supported (all four, both windows) | **NO** | yes |

**Reading.** The two-number law Phi(1.96 - b/s) - Phi(-1.96 - b/s), with b and s read from the data and nothing fitted, predicts every measured coverage in both windows to within 0.05 (max 0.047), RMSE 1.0 and 1.4 percentage points. By the registered all-four rule it is **not supported**, solely because BL4 fails in the main window. That failure is a ranking artefact: 40 of 52 main-window cells have measured coverage below 5% (all near zero, near-tied), so rank order among them is noise; the law predicts them as ~0 as well. The bar was not changed. The empirical s_emp/s ratio has median 1.015 (main) and 0.968 (BW), so the delta-method SE is well calibrated and the miss in coverage is drift, not mis-estimated spread. No cell has coverage < 90% with |b/s| < 0.3 (no unexplained cells). The law is a re-expression of the hit rule, not an independent test.
**Crossover budget (EXPLORATORY; assumes b fixed and s ~ 1/sqrt(m), UNTESTED: stored data have a single budget).** c* = 0.652 (coverage 90%). Main window: all 52 cells are already below 90% at 300 errors per point, so no finite crossover exists there. BW window: 32/52 already below; 20 finite crossovers, median N_crit by recipe R1 490 (min 339, 12 of 12 cells), R3 1,383, R4 150,595 (2 cells), R2 1,211 and R5 547 (1 cell each). Reading: in the BW window the free-exponent fit R1 stops covering 90% at about 340-490 logical errors per point, barely above the 300-error convention in use. Fresh or thinned data at several budgets would test the 1/sqrt(m) assumption; not run.
**Status:** law accurate, ranking bar failed in one window.
