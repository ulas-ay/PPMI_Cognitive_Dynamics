# Cognitive transitions and dementia in Parkinson's disease

R analysis scripts for a longitudinal Parkinson's Progression Markers Initiative (PPMI) study of clinical and test-based cognitive classifications, incident dementia, cognitive history and striatal dopamine transporter (DAT) binding.

The repository contains seven analysis scripts, with publication figures generated within the relevant analysis. All primary, exploratory and sensitivity models from the original analysis scripts are retained. Clinical and test-based classifications are distinct; the endpoint is the first recorded clinical dementia assessment.

## Data access

Participant-level PPMI data are not distributed with this repository. Obtain authorised access through [PPMI](https://www.ppmi-info.org/) and comply with the applicable data-use agreement. The scripts require the curated longitudinal workbook used for this study, rather than an arbitrary raw PPMI download. The original data extraction and upstream harmonisation scripts were not part of the supplied analysis archive and are not provided here.

The expected workbook is `data/PPMI_Curated_Data_Cut_Public_20260810.xlsx`, with a worksheet named `20260810`. Its required columns are:

| Content | Columns |
| --- | --- |
| Identifiers and enrollment | `PATNO`, `EVENT_ID`, `COHORT`, `PRIMDIAG`, `YEAR`, `enroll_phase` |
| Visit and mortality dates | `visit_date`, `Death_Date`, `Death_Status` |
| Cognitive classifications | `cogstate`, `MCI_testscores`, `moca` |
| Demographics | `age`, `age_at_visit`, `SEX`, `EDUCYRS` |
| DAT imaging | `MIA_CAUDATE_BILAT`, `MIA_PUTAMEN_BILAT` |
| Clinical assessments | `NP1COG`, `PDAQ27`, `MSEADLG` |

The input parser expects month/year dates (`MM/YYYY`), one row per participant and visit, clinical state codes 1–3 (CN, MCI, dementia), and test impairment codes 0/1. See script 01 for the exact cohort criteria and input checks. Use the original curated data cut for reproduction; later PPMI releases may differ.

## Installation

Install R and run the following from the repository root:

```sh
Rscript install_packages.R
```

The installer checks for and installs missing CRAN packages. Figure export requires Cairo PDF support and the system libraries needed by `ragg` and `systemfonts`. Arial is used when available; otherwise a sans-serif font is used. Existing package versions are not overwritten, and exact versions are not pinned. Each analysis exports session information for reproducibility.

## Running the analyses

Place the curated workbook at the default path above, or configure the input and output locations. On macOS/Linux, for example:

```sh
export PPMI_INPUT_FILE='/absolute/path/to/curated_workbook.xlsx'
export PPMI_OUTPUT_DIR='/absolute/path/to/private/outputs'
```

Alternatively, set these environment variables in R with `Sys.setenv()` or in the shell used to launch R. If unset, outputs are written to `outputs/` in the repository root.

To run the complete pipeline, including publication figures, from the repository root:

```sh
Rscript run_all_analyses.R
```

The runner starts each analysis in a separate R process, inherits the configured input and output environment variables, reports elapsed time and stops at the first nonzero exit status. Install dependencies first using `install_packages.R`. The runner does not delete existing outputs or automatically install packages.

Alternatively, run each script manually in a separate R process, in the following order. Do not proceed after a failed stage without inspecting the error.

```sh
Rscript 01_Data_Preparation.R
Rscript 02_Cognitive_History.R
Rscript 03_Descriptive_Analysis.R
Rscript 04_Multistate_Analysis.R
Rscript 05_Cognitive_Burden_Analysis.R
Rscript 06_DAT_Transition_Analysis.R
Rscript 07_Cognitive_Discordance_Analysis.R
```

| Script | Contents |
| --- | --- |
| 01 | Input validation, cohort selection, longitudinal and patient-level datasets, cohort audit |
| 02 | Time-updated histories, MCI burden, reversions, persistence, risk intervals and carry-forward sensitivity variables |
| 03 | Descriptive baseline statistics, observed transitions, crude incidence and coverage; Supplementary Figure 1 |
| 04 | Panel-observed continuous-time Markov models, direct/indirect transition structures, phase-specific fits, transition probabilities and sojourn times; Figure 1 |
| 05 | Cause-specific Cox models, proportional hazards diagnostics, time-varying effects, parsimonious models and 3-/5-year landmark analyses |
| 06 | Transition-specific DAT associations, regional comparisons and multiplicity correction; Figure 4 |
| 07 | Clinical/test discordance, fixed and time-varying Cox models, lagged and repeated-dementia sensitivity analyses, mortality scenarios; Figures 2 and 3 and Supplementary Figure 2 |

Combined scripts use separate local environments to prevent reuse of identically named intermediate objects. Figure sections read saved results rather than refitting models. Output paths are independent of journal names and development versions.

## Output locations

All generated files are private by default and written under `PPMI_OUTPUT_DIR` (default: `outputs/`). Directories are created automatically.

```text
outputs/
├── data_preparation/
├── cognitive_history/
├── descriptive_analysis/
├── multistate_analysis/
├── cognitive_burden/
│   ├── proportional_hazards/
│   ├── time_varying/
│   ├── parsimonious/
│   └── landmark/
├── dat_transitions/
├── cognitive_discordance/
│   ├── proportional_hazards/
│   ├── time_varying/
│   └── sensitivity/
└── figures/
    └── diagnostics/
```

Analysis directories contain intermediate datasets, fitted models, numerical results and session information in native R formats. Diagnostic plots are written to `figures/diagnostics/`. Publication figures are saved in `figures/` as PDF, 600-dpi TIFF and PNG. Figure sections read the relevant saved R objects without refitting models. Separate figure-session logs are retained for each generating script.

No manuscript tables, Excel result workbooks or CSV result files are generated. The numerical results are retained as named RDS lists in the corresponding analysis directories, including model coefficients, confidence intervals, tests, diagnostic checks and failed-fit records. For example, to inspect the time-specific hazard ratios in R:

```r
results <- readRDS(file.path(
 "outputs", "cognitive_discordance", "time_varying",
 "discordance_time_varying_results.rds"
))
results$Time_Specific_HR
```

Use a fresh output directory when comparing with earlier repository layouts. Existing files are not removed or migrated automatically.

## Reproducibility and interpretation

Original cohort-size, event-count and selected likelihood assertions are intentionally retained as checks against the study data cut (including the 1,310-person cohort and 82 first dementia records). These are not universal inclusion thresholds for new data releases. The original model specifications, time scales, covariates, censoring rules, robust standard errors, multiple-testing corrections, optimisation settings, seeds and diagnostic checks are retained.

The original analysis distinguishes observed clinical transitions from model-based latent transition intensities. Death is not a competing event in the primary Markov models; the alternative mortality analyses are descriptive scenarios. Time-specific hazard ratios have pointwise confidence intervals. The original fixed-coefficient models and landmark/burden analyses are retained with their limitations; unsuccessful fits are recorded rather than interpreted as valid estimates.

This consolidated repository was checked against the supplied source archive for preservation of analysis code and figure sections. The result-file paths and removal of spreadsheet/CSV export calls have been checked statically. Execution, R parsing and numerical equality have not been independently verified because R and the authorised input workbook were unavailable. Before public release, rerun the scripts in the original R environment and compare the numerical result objects and figures with the reference outputs.

## Privacy

Do not commit the curated workbook, participant-level risk sets, fitted model objects, audit exports or other derived outputs without checking the PPMI data-use requirements. Some model objects and result objects contain participant identifiers or individual-level data. The `.gitignore` is deliberately conservative and excludes local data and outputs, but it does not remove files already tracked by Git or guarantee de-identification. Review `git status` before every public commit.
