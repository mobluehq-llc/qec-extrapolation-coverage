# L FINAL-CHECK (c) d=9 and (a): RESULTS (2026-11-26; scored by hashed scripts registered in PLAN "ANALYSIS AMENDMENT" before they ran)
Follow-up to release v1.1 (shipped in v1.2); nothing here changes a registered v1.1 result.

## (c) d=9 direct holdout vs the frozen BLIND-D forecasts
Inputs: `results/BLIND_D_FORECASTS.json` (sha256 375b5970..., committed 2026-11-24 from d<=7 only) and the d=9 direct run `results/final_check/c_d9_RESULT.json` (sha256 1eb9ae48...; 970 chunks, 1,129 errors in 1.94e9 shots, rate 5.82e-7, se 1.73e-8; fixed design 850 chunks plus the registered 120-chunk extension). Script `code/score_c_d9.py` (0bcbb863...), output `results/final_check/score_c_d9.json`.

| Forecast | median | 95% interval | rel. error | label |
|---|---|---|---|---|
| F1 log-linear | 6.76e-7 | [6.32, 7.24]e-7 | +16.2% | MISS |
| F2 Lambda 5->7 | 6.95e-7 | [6.11, 7.91]e-7 | +19.5% | MISS |
| F3 F1 + LOO inflation | 6.76e-7 | [6.24, 7.33]e-7 | +16.1% | MISS |
| F4 R4' form | 6.68e-7 | [6.42, 6.95]e-7 | +14.8% | MISS (F4 falsified at d=9 by the registered rule) |
| F5 R2-lin form | 6.87e-7 | [6.66, 7.10]e-7 | +18.1% | MISS |
- Registered prediction "F1 and F2 point forecasts within 25% at d=9": **MET** (16%, 20%).
- No interval is VACUOUS. All five 95% intervals exclude the direct value; all five forecasts are **too high** (they predict 15-20% MORE logical errors than occur): the per-round suppression factor grows from d=7 to d=9 faster than a constant-Lambda fit to d=3,5,7 allows.. One cell, so no coverage claim.
- Disclosure: the pooled d=9 count was seen in a log before the scoring script was written (LAUNCH AMENDMENT 2); the rules applied are the ones frozen before the run.

## (a) R1 on the second window with >= 3000 errors per point (variance-masking test)
Input `results/final_check/fit_a.json` (sha256 401917a9...; 4,500 rows = 300 replicates x d 3,5,7 x 5 points, every point >= 3000 errors). Script `code/score_a.py`. Output `results/final_check/score_a.json`. Hit counts of 300; label from the exact hit-count range over the +-1.96 se reference range.

| d | target p | R1 hits/300 (centre) | CP 95% | range over refs | label | median pred/ref |
|---|---|---|---|---|---|---|
| 3 | 1e-5 | 197 | 0.60-0.71 | 167-217 | robust-below | 1.24 |
| 3 | 1e-6 | 165 | 0.49-0.61 | 151-182 | robust-below | 1.41 |
| 5 | 1e-5 | 196 | 0.60-0.71 | 168-215 | robust-below | 1.24 |
| 5 | 1e-6 | 153 | 0.45-0.57 | 139-173 | robust-below | 1.44 |
| 7 | 1e-5 | 278 | 0.89-0.95 | 213-279 | undecided | 1.04 |
| 7 | 1e-6 | 253 | 0.80-0.88 | 204-277 | undecided | 0.87 |
- **Verdict (registered rule): MASKING** (robust-below in 4 of the 6 cells). R1's log half-width at p=1e-6 is 0.37 (prediction under masking: about 0.38, from 1.2). The bias (median ratio 1.41-1.44 at d=3,5, p=1e-6) persists while the intervals shrink, so the near-nominal R1 coverage on the second window reported in the paper was produced by wide intervals, not by a smaller bias.
- R2 and R3 (comparison only) are robust-below in most cells at these error counts (`score_a.json`).

## Reading
(a) contradicts the v1.1 reading of R1's second-window coverage (see paper Sec. IV). (c) adds that the constant-Lambda forecasts are overconfident and pessimistic at d=9.
