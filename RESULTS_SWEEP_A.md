# Sliding-window sweep: crossing versus local slope and curvature (registered)
Registered scripts `code/sweep_a.py`, `code/analyze_sweep_a.py`; outputs in `results/L_sweep_a_112526/` (`analysis.json`, `windows.jsonl`, `ref_*.json`, `chunks.json`). Design as registered: d in {3,5}; 7 windows r = p_max/p_x in {0.2..2.0}; 100 replicates; gaps g in {0.5,1,2} decades; recipes R1 and R2; 42 (d,window,g) cells x 2 recipes = 84 scored cells.

## Counts (three-way)
- References: 42 of 42 measured (every one converged; largest relative se 0.0200, at the 2% stop). Not measured: 0.
- Scored cells: 84 of 84 measured. 43 of 84 have coverage below 0.80; 41 do not.
- Registered question (does the crossing indicator I carry information beyond slope deficit delta and curvature kappa, LOWO RMSE down by 25% or more for BOTH d, same-sign a3): **R1 NOT SUPPORTED. R2 NOT SUPPORTED.** Not measured: none.

## The registered test (leave-one-window-out RMSE of the bias model; 7 windows per d, no p-values quoted)
| recipe, d | M0 RMSE | M1 RMSE | M1/M0 | a3 (all windows) |
|---|---|---|---|---|
| R1, d=3 | 0.0623 | 0.0677 | 1.087 | -0.0097 |
| R1, d=5 | 0.0352 | 0.0394 | 1.120 | +0.0068 |
| R2, d=3 | 0.0410 | 0.0411 | 1.004 | -0.0043 |
| R2, d=5 | 0.0367 | 0.0466 | 1.269 | -0.0042 |
Adding I made the held-out error WORSE in all four (1.00 to 1.27 times M0, i.e. 0 to 27% worse; the bar needed 0.75 or lower). R1's a3 changes sign between d (not same-sign); R2's a3 is same-sign but the RMSE bar fails. Verdict stands: not supported. This does not say the crossing is irrelevant; it says that once local slope deficit and curvature are in the model, the indicator adds nothing on 7 windows.

## EXPLORATORY (not bars; read from `analysis.json`, pooled over g, hits/100 x 3 gaps)
Coverage by window r = p_max/p_x (nominal 0.95):
| recipe, d | 0.2 | 0.3 | 0.45 | 0.7 | 1.0 | 1.5 | 2.0 |
|---|---|---|---|---|---|---|---|
| R1, d=3 | 0.94 | 0.93 | 0.93 | 0.90 | 0.84 | 0.66 | 0.48 |
| R1, d=5 | 0.94 | 0.98 | 0.96 | 0.88 | 0.73 | 0.23 | 0.00 |
| R2, d=3 | 0.90 | 0.74 | 0.61 | 0.27 | 0.07 | 0.00 | 0.00 |
| R2, d=5 | 0.90 | 0.90 | 0.93 | 0.50 | 0.04 | 0.00 | 0.00 |
- Coverage falls monotonically (R2 d=3 with a dip at 0.45) as the window moves above the crossing. Well below it (r <= 0.45) R1 is near nominal (0.93 to 0.98): the earlier L under-coverage is a property of the windows that straddle or lie above the crossing, not of every window. R2 is nominal only at r <= 0.3 for d=5.
- The slope deficit delta and curvature kappa rise and grow more negative with r (d=5: delta 0.003 to 0.452, kappa -0.011 to -0.347 from r=0.2 to 2.0), and M0 already uses them. So the failure is predictable from local data (delta, kappa), which is the useful reading of the null: a data-side warning exists without knowing p_x.
- Caveats: 7 windows per d is a small design; windows share the same decoder and one reference estimator (<= 2% se); R1 and R2 only; d=7 absent; the 3 gaps are not independent. No holdout was registered and none is added. No remedy is claimed.
