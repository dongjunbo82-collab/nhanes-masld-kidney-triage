# NHANES liver fibrosis triage in adults with MASLD and abnormal kidney markers

Tested with Python 3.12.14, pandas 3.0.1, NumPy 2.3.5, R 4.6.1, survey 4.5 and foreign 0.8.91. Put Rscript on PATH. Keep Python assertions enabled.

## Reproduction

Use a clean working directory. Place public CDC XPT files in data/raw_2017_2020 (P_ prefix) and data/raw (_L suffix). Use the filenames listed in scripts/cohort.py, including the questionnaire modules. Run from the repository root.

- Run `python run.py` for the current survey analyses.
- For Supplementary Table S14 run `python run.py /path/to/prior-study` with the masld-fib4-vcte-nhanes v1.1.1 project and its own NHANES inputs. The prior build script is executed locally. Use a trusted checkout.

## Outputs and checks

- outputs/masld_kidney contains survey estimates, subgroup results and capacity curves for Figure 3. Flow counts and selection counts support Figure S1.
- outputs/sensitivity contains clinical_baseline, clinical_perf, clinical_age, clinical_parts, clinical_alcoholstd and clinical_older CSVs for Tables 1–4, Figure_1 and Figure_2 source data, assay checks and additional contrasts. Supplementary Tables S1–S14 draw on both directories. The repository supplies analysis outputs when run, not formatted submission files.
- validate_xpt.R independently imports the source data and checks eligibility, kidney status and scores. overlap.py compares prior eligible identifier sets with and without XPORT zero normalization. verify.py includes regression checks against expected counts and weighted contrasts.
- Numeric interval bounds are NA for zero or numerically negligible variance (standard error below 1e-12) or collapsed bounds. Report these as NE while retaining point estimates. The capacity analysis uses seed 20261026 and the separate 35% check uses 20261103.

Keep generated participant data local.
