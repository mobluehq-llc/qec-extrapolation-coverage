# How often do extrapolated logical error rates contain the truth?

Reproducibility bundle for paper L (release v1.2; paper text of 30 November 2026): a coverage benchmark of 95% intervals from extrapolated logical error rates, for a rotated surface-code memory at d=3, 5, 7 under circuit-level depolarising noise with matching decoding.

**Author:** Adam Faust, MOBLUEHQ, Inc. See `CITATION.cff`.

**Cite as:** Adam Faust, MOBLUEHQ, Inc. Release v1.2, Zenodo (all versions: https://doi.org/10.5281/zenodo.24521482 ; v1.2: https://doi.org/10.5281/zenodo.24706008; earlier: v1.1 https://doi.org/10.5281/zenodo.24543057). Repository: https://github.com/mobluehq-llc/qec-extrapolation-coverage . See `CITATION.cff`.

## What is new in v1.2 (see `CHANGELOG.md`)
v1.1 numbers, tables and code are unchanged. v1.2 corrects the *interpretation* of one v1.1 result and adds the larger-distance and higher-precision follow-ups that Sec. IV of the paper reports: (i) the free-exponent fit R1 covered the reference on the second window with very wide intervals; a follow-up with at least 3000 errors per point shows that substantial bias remained at the lowest targets for d=3,5 and that the high coverage depended on the intervals' width; (ii) five forecasts frozen from d<=7 at p=1e-3 were scored against direct Monte Carlo at d=9 and d=11 (all ten intervals missed; the size of the miss depends on the reference inputs, and a file-lookup error excluded direct Monte Carlo from the frozen forecasts, see the note in `code/blind_forecasts.py`); (iii) a registered refinement of the d=7 references and the registered re-scoring of the d=7 cells; (iv) a registered sliding-window sweep and a retrospective bias-and-standard-error diagnostic. Not included: raw chunk files of the refinement and of the d=9/11/13 direct runs (only the tallied results), and the d=13 forecast score (the run has finished but is not tallied or scored).

## What the paper is
Resource estimates for fault-tolerant machines rest on logical error rates too small to simulate; they come from fits at high physical error rate p. The paper fixes the truth with reference estimates (fault-stratified importance sampling, exact low-weight enumeration, and a certified d=9 interval from betting-type bounds), fits five registered recipes R1-R5 (free power law, fixed exponent (d+1)/2 per distance, shared curve, smooth prefactor, extrapolation in distance) to 300 replicate data sets on two windows of p, and counts how often the 95% interval contains the reference. Registered, corrective and exploratory results are labelled as in the paper.

## One command
```
make verify          # python3 -I verify.py CLAIMS.md ; standard library only, about a minute
make verify-full     # additionally regenerates every number and table; needs numpy + scipy (pip install -r requirements.txt)
```
`make verify` (1) **re-fits R1-R5 on the stored replicates** (`results/fit_d357.json`, `results/fit_bw.json`: 300 replicates x d=3,5,7 x five window points) in pure Python, requires the hit counts of all four coverage tables (primary and chi2/dof-scaled, both windows; 52 cells each) to equal the stored CSVs, and recomputes the headline counts (24 of 24 and 19 of 24 fixed-exponent cells below 90% coverage; R2 and R3 upper-limit excesses; R1 coverage on the second window) and compares them with the paper's macros; (2) checks `CLAIMS.md`: every abstract number against its macro in `paper/numbers*.tex`, against the abstract text, and against the stored result files (including the d=9 certificate and its comparison with the recipes' intervals), with SHA-256 of the key stored files. Exit status is non-zero on any mismatch or missing file. `make verify-full` also re-runs `paper/make_numbers*.py` on the stored results in a temporary copy and requires all `numbers*.tex`, `tab_*.tex` and number ledgers to equal the arXiv v7 files.

This recomputes tables and counts from stored results; it does **not** repeat the simulations (stim/pymatching sampling, exact enumeration), which take CPU-days. The scripts that produced the stored results are in `code/` and `exact/`.

## Layout
- `code/` stim circuits and noise model (`truth.py`: rotated surface-code memory circuits, detector error model, fault-stratified importance-sampling reference estimator with the stopping rules), data generators (`fitdata.py`, `fitdata_bw.py`, drivers `run_cov.py`, `run_bw.py`), fitting recipes R1-R5 and coverage (`coverage.py`, `coverage_bw.py`, `analyze_main.py`, `analyze_bw.py`), the d=9 certified interval and betting bounds (`certified.py`, `cert_d9.py`, `cert_d9_vs_recipes.py`, `betting_monotone_check.py`), exact enumeration helpers, direct Monte Carlo (`direct.py`), controls A/B (surrogate and data-only), amendments (`amend_gemini.py`, `inflate_rolling.py`, `r4p_bw.py`, `zerofault_r2e.py`, `final_checks_v7.py`, `blind_forecasts.py`), structural A-0 checks (`a0_struct.py`, `a0_cost_probe.py`).
- `exact/` exact low-weight enumeration of the failure polynomial (`run_shells.py`, `assemble*.py`, manifests for d=3, 5, 7).
- `results/` all stored results: replicates, reference runs (`truth*`, `holdout_truth_d9*`), IS validation, exact-model certified validation (`cert_validation/`), d=9 certificate (`cert_d9_*`), coverage tables, controls, amendments. `logs/` run manifests and cost probes. `figs_amend/` amendment figures.
- `paper/` v1.2 source (`main.tex`, `supplement.tex`, tables, `numbers*.tex`, `refs.bib`, `figs/`), the two PDFs (`L_paper_v1.2.pdf`, `L_supplement_v1.2.pdf`), `ABSTRACT.txt` (the v7 abstract that `CLAIMS.md` greps) and `ABSTRACT_v1.2.txt` (current text), the builders `make_numbers*.py`, `make_tab_val.py`, figure scripts, and the number ledgers `numbers*.json` (each number with its source file and rule) and `CLAIMS.md` (generated number-to-source list).
- `plans/` the pre-registration texts (see below). `RESULTS*.md`, `REDTEAM_CHECKS_*.md` result notes.
- `LI13/` the bias-and-standard-error diagnostic (`run_li13.py`, `RESULTS.md`, `results/`). `RESULTS_FINALCHECK_C_A.md`, `RESULTS_BLIND_D_D11.md`, `RESULTS_SWEEP_A.md` (v1.2 result notes). v1.2 results: `results/BLIND_D_FORECASTS.json`, `results/final_check/` (d=9 direct run, 3000-error follow-up fits and scores), `results/blind_d_d11/`, `results/L_d7ref_*` (refinement, re-scoring, per-cell CSV), `results/L_forecast_input_sensitivity.*`, `results/L_sweep_a_112526/`.
- `CLAIMS.md`, `verify.py`, `Makefile`, `PATCHES.md`, `REDACTIONS.md`, `CHANGELOG.md`.

## Pre-registration plans and redactions
`plans/` holds `PLAN.md` as committed at each of its 26 commits (every amendment was committed before the runs it governs, as its heading states) and the frozen claims ledger, with the SHA-256 of each file in `plans/README.md`. In these texts and in the narrative notes, each internal operations note (machine names, launch, remote-access and monitoring instructions, screening remarks, local paths) is replaced by "[internal operations note redacted]". **The redactions are operational only; the originals are available to referees on request.** `REDACTIONS.md` lists the affected files. Scripts had absolute local paths and host names replaced (`PATCHES.md` gives the original and new SHA-256 of every patched file, because some files were pinned by hash prefix in the plans); no estimator, seed or statistic was edited.

## Licences
Code (`code/`, `exact/`, `paper/*.py`, `verify.py`): MIT, `LICENSE`. Paper text, figures, plans and stored results: CC BY 4.0, `LICENSE-DATA-TEXT`. No third-party data are used (all data are generated by the code in this bundle). Environment: Python 3.12, NumPy 2.5.5, SciPy 1.18.1 (`requirements.txt`); the simulations used stim 1.16.0 and pymatching 2.4.0.

## Known gaps
- `verify.py` still checks the v7 headline counts (`CLAIMS.md`, `paper/ABSTRACT.txt`); the v1.2 additions of Sec. IV are typed into the text and tied to their result files by the file names above, not by `verify.py` rows. The scripts that regenerate the v1.2 tables from stored files are `code/rescore_d7ref_tables.py` (SM Table S20) and `code/sens_blind.py` (needs numpy).
- Shell scripts that only launched or monitored jobs on specific machines were not included; the d=7 refinement and d=13 chunk files are not included.
- The forecast script's direct-file lookup never matched (see `code/blind_forecasts.py`); the frozen outputs are unchanged.
- `plans/` files 27-30 are redacted more heavily (sentence-level) than 1-26; see `plans/README.md`.
