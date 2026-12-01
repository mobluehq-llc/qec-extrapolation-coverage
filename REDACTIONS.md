# Redactions

In the files below, sentences or clauses that were internal operations notes (machine names, launch, remote-access and monitoring instructions, local paths, screening remarks) were replaced by `[internal operations note redacted]`. The redactions are operational only; no result, number or method statement was removed on purpose. The originals are kept private and are available to referees on request.

| file | lines changed |
|---|---|
| `REDTEAM_CHECKS_GEMINI.md` | 5 |
| `REDTEAM_CHECKS_GEMINI_FINAL.md` | 2 |
| `RESULTS.md` | 8 |
| `RESULTS_ROLLING_INFLATION.md` | 1 |
| `RESULTS_ZEROFAULT.md` | 1 |
| `exact/README.md` | 3 |
| `logs/a0_cost_probe_20261124.txt` | 1 |
| `logs/a0_struct_20261124.txt` | 2 |
| `results/is_validation/d3_p1e-3.log` | 20 |
| `results/is_validation/d3_p1e-4.log` | 20 |
| `results/is_validation/d5_p1e-3.log` | 20 |
| `results/is_validation/d5_p1e-4.log` | 20 |

Not included: shell scripts that only monitored or launched jobs on specific machines (`status_cov.sh`, `run_is_d5.sh`, `chain_w4.sh`), internal review and planning notes, prior-art and screening notes.

## v1.2
`plans/27-30` were redacted by a sentence-level rule (each sentence naming a machine, host path, person or process role was replaced by `[internal operations note redacted]`); `RESULTS_FINALCHECK_C_A.md`, `RESULTS_BLIND_D_D11.md`, `RESULTS_SWEEP_A.md` and `LI13/RESULTS.md` are edited public versions of internal notes (operational lines, a section on internal follow-up, and a reference-estimate section not used in the paper were removed). The redactions are operational only; originals are available to referees on request. Not included: `plans`-style planning notes for the d=13 run and the p=5e-4 d=9 reference, chain/launch shell scripts, and the raw chunk files.
