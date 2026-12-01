# Changelog

## v1.2 (30 November 2026) - DOI: 10.5281/zenodo.24706008
No v1.1 number, table, result file or code path is changed.

**Correction of interpretation.** v1.1 reported that R1 covered the reference in 91.0-94.0% of replicates on the second window "with very wide intervals" and that the predicted severe undercoverage did not occur. It did not test whether the remaining bias was negligible. The registered follow-up with at least 3000 errors per point (`results/final_check/`) shows that at d=3,5 and the two lowest targets coverage fell to 51.0-65.7% as the intervals narrowed while median prediction errors stayed similar: the high coverage depended on wide intervals and substantial bias remained. The original coverage measurements are unchanged.

**Added**
- Paper Sec. IV and SM Secs. S11 and Tables S18-S21: the follow-up above; five frozen forecasts at p=1e-3 scored against direct Monte Carlo at d=9 (5.82e-7, 1,129 errors) and d=11 (4.99e-8, 419 errors); a post hoc sensitivity analysis of the forecasts to the reference inputs; the registered re-scoring of the d=7 cells against the refined d=7 references; a registered sliding-window sweep; a retrospective bias-and-standard-error diagnostic.
- Code: `blind_forecasts.py` (header note: the direct-file lookup never matched, so no direct Monte Carlo entered the frozen forecasts; no executable line changed), `sens_blind.py`, `rescore_d7ref*.py`, `final_a_run.py`, `final_c_d9.py`, `final_c_d11.py`, `final_c_d13.py`, `score_a.py`, `score_c_d9.py`, `score_c_d.py`, `sweep_a.py`, `analyze_sweep_a.py`.
- Results: see README. Plans: `plans/27-30` (the four PLAN.md commits of 25-26 November 2026, redacted); the frozen claims ledger is now `plans/31`.
- `LI13/` and the result notes `RESULTS_FINALCHECK_C_A.md`, `RESULTS_BLIND_D_D11.md`, `RESULTS_SWEEP_A.md`.

**Changed**
- Paper text and PDFs (`paper/L_paper_v1.2.pdf`, `paper/L_supplement_v1.2.pdf`); the arXiv-v7 PDFs are removed (they remain in v1.1).
- `plans/README.md` SHA-256 list recomputed from the files in the folder (the v1.1 list did not match files 8-26).
- 58 stray macOS `._*` files removed.

**Known**
- The d=13 forecast run has finished but is not tallied or scored.
