# Blind-distance forecasts scored at d = 11 (p = 1e-3)
Forecasts frozen in `results/BLIND_D_FORECASTS.json` (sha256 375b5970..., code 7bc27a07..., committed 2026-11-24, before any direct Monte Carlo at d >= 9). Direct run `results/blind_d_d11/c_d11_RESULT.json` (419 errors, 8.4e9 shots, the paper's circuit and decoder, rounds = d); scorer `code/score_c_d.py` refuses fewer than 400 errors. Label: confirmatory.

## d = 11 at p = 1e-3, per forecast and per distance (never pooled): direct 4.988e-8 (se 2.44e-9, 419 errors)
| Forecast | median | 95% interval | signed log error | label |
|---|---|---|---|---|
| F1 log-linear | 6.47e-8 | [5.88e-8, 7.11e-8] | +0.260 | MISS (forecast high by 29.6%) |
| F2 Lambda 5->7 | 6.76e-8 | [5.55e-8, 8.23e-8] | +0.304 | MISS (35.5%) |
| F3 F1 inflated | 6.47e-8 | [5.83e-8, 7.17e-8] | +0.260 | MISS (29.6%) |
| F4 R4' exponent (d+1)/2 | 6.37e-8 | [6.03e-8, 6.73e-8] | +0.244 | MISS (27.7%); falsified by MISS |
| F5 reparameterised | 6.62e-8 | [6.33e-8, 6.92e-8] | +0.283 | MISS (32.7%) |
0 of 5 hit (5 MISS, 0 vacuous, 0 not measured). All five forecasts are high, by 28-36%, so the d=9 miss (15-20%) is larger at d=11. No interval is vacuous: half-widths 0.35e-8 to 1.3e-8 are under ten direct standard errors (2.4e-8). The later input-sensitivity analysis (paper Sec. IV, `L_forecast_input_sensitivity.csv`) shows that the size of the miss depends on the reference inputs.

