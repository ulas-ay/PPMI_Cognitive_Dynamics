# PPMI cognitive transitions and dementia
# 01 Data Preparation
# Run from the repository root using Rscript.

# PPMI Dementia | 01 - Data preparation and audit --------------------
local({
  # PPMI Dementia | 01 - Data preparation and audit
  options(stringsAsFactors = FALSE)

  # All generated files are written to the configured local output directory.
  root <- normalizePath(
    Sys.getenv('PPMI_OUTPUT_DIR', unset = file.path(getwd(), 'outputs')),
    mustWork = FALSE
  )
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  input <- Sys.getenv(
    'PPMI_INPUT_FILE',
    unset = file.path(getwd(), 'data', 'PPMI_Curated_Data_Cut_Public_20260810.xlsx')
  )
  if (!file.exists(input)) stop(
    'PPMI input workbook not found: ',
    input,
    '\nSee README.md for authorised data access.'
  )
  packages <- c('readxl', 'dplyr', 'tidyr')
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop(
    'Missing R packages: ',
    paste(missing, collapse = ', '),
    '. Run Rscript install_packages.R from the repository root.'
  )
  library(dplyr)
  library(tidyr)
  out <- file.path(root, 'data_preparation')
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  num <- function(x) suppressWarnings(as.numeric(x))
  month_date <- function(x) as.Date(
    ifelse(grepl('^\\d{2}/\\d{4}$', x), paste0('15/', x), NA_character_),
    format = '%d/%m/%Y'
  )
  first_date <- function(x) if (all(is.na(x))) as.Date(NA) else min(x, na.rm = TRUE)
  last_date <- function(x) if (all(is.na(x))) as.Date(NA) else max(x, na.rm = TRUE)
  first_nonmissing <- function(x) {
    y <- x[!is.na(x)]
    if (length(y)) y[1] else x[NA_integer_][1]
  }
  raw <- readxl::read_excel(
    input,
    sheet = '20260810',
    col_types = 'text',
    na = c('', '.', 'NA'),
    guess_max = 25000
  )
  required <- c(
    'PATNO',
    'EVENT_ID',
    'COHORT',
    'PRIMDIAG',
    'YEAR',
    'visit_date',
    'Death_Date',
    'Death_Status',
    'cogstate',
    'MCI_testscores',
    'enroll_phase',
    'age',
    'age_at_visit',
    'SEX',
    'EDUCYRS',
    'moca',
    'MIA_CAUDATE_BILAT',
    'MIA_PUTAMEN_BILAT',
    'NP1COG',
    'PDAQ27',
    'MSEADLG'
  )
  stopifnot(all(required %in% names(raw)))
  stopifnot(
    !anyNA(raw$PATNO),
    !anyDuplicated(raw[c('PATNO', 'EVENT_ID')])
  )
  d <- raw %>%
    mutate(
      across(
        all_of(
          setdiff(required, c('PATNO', 'EVENT_ID', 'visit_date', 'Death_Date'))
        ),
        num
      ),
      visit_month = month_date(visit_date),
      death_month = month_date(Death_Date),
      clinical_state = if_else(cogstate %in% 1 : 3, cogstate, NA_real_),
      test_mci = if_else(MCI_testscores %in% 0 : 1, MCI_testscores, NA_real_)
    )
  bl <- d %>%
    filter(EVENT_ID == 'BL', COHORT == 1, PRIMDIAG == 1) %>%
    select(
      PATNO,
      baseline_month = visit_month,
      baseline_age = age_at_visit,
      baseline_sex = SEX,
      baseline_education = EDUCYRS,
      baseline_phase = enroll_phase,
      baseline_clinical = clinical_state,
      baseline_test = test_mci,
      baseline_caudate = MIA_CAUDATE_BILAT,
      baseline_putamen = MIA_PUTAMEN_BILAT
    )
  source <- d %>%
    inner_join(bl, by = 'PATNO') %>%
    arrange(PATNO, visit_month, YEAR, EVENT_ID)

  # Preserve all source records; flag rather than delete uncertain observations.
  source <- source %>%
    group_by(PATNO) %>%
    mutate(
      dx_change_month = first_date(visit_month[!is.na(PRIMDIAG) & PRIMDIAG != 1]),
      recorded_death_month = first_date(death_month),
      death_date_conflict = n_distinct(death_month, na.rm = TRUE) > 1,
      undated_dx_change = any(is.na(visit_month) & !is.na(PRIMDIAG) & PRIMDIAG != 1),
      pre_dx_change = is.na(dx_change_month) | (!is.na(visit_month) & visit_month < dx_change_month),
      dated_postbaseline = !is.na(visit_month) & !is.na(baseline_month) & visit_month >=
      baseline_month,
      after_death = !is.na(recorded_death_month) & !is.na(visit_month) & visit_month > recorded_death_month,
      eligible_visit = pre_dx_change & dated_postbaseline & !after_death
    ) %>%
    ungroup()

  # Clinical risk entry: first observed non-demented clinical assessment.
  # First observed dementia without preceding non-demented assessment is not incident.
  patients <- source %>%
    group_by(PATNO) %>%
    group_modify(
      ~ {
      x <- .x
      v <- x %>%
        filter(eligible_visit, !is.na(clinical_state)) %>%
        arrange(visit_month, YEAR)
      entry <- if (nrow(v)) v$visit_month[1] else as.Date(NA)
      state <- if (nrow(v)) v$clinical_state[1] else NA_real_
      pdd <- first_date(v$visit_month[v$clinical_state == 3])
      last <- last_date(v$visit_month)
      death <- first_nonmissing(x$recorded_death_month)
      dx <- first_nonmissing(x$dx_change_month)
      later <- v %>%
        filter(!is.na(pdd), visit_month > pdd)
      prior <- v %>%
        filter(!is.na(pdd), visit_month < pdd)
      testprior <- x %>%
        filter(eligible_visit, !is.na(pdd), visit_month < pdd, !is.na(test_mci))
      tibble(
        baseline_month = x$baseline_month[1],
        baseline_age = x$baseline_age[1],
        sex = x$baseline_sex[1],
        education = x$baseline_education[1],
        phase = x$baseline_phase[1],
        baseline_clinical = x$baseline_clinical[1],
        baseline_test = x$baseline_test[1],
        baseline_caudate = x$baseline_caudate[1],
        baseline_putamen = x$baseline_putamen[1],
        n_source_visits = nrow(x),
        n_clinical_visits = nrow(v),
        n_clinical_months = n_distinct(v$visit_month),
        n_test_visits = sum(x$eligible_visit & !is.na(x$test_mci)),
        entry_month = entry,
        entry_state = state,
        last_clinical_month = last,
        first_dementia_month = pdd,
        death_month = death,
        dx_change_month = dx,
        death_status = if (any(x$Death_Status == 1, na.rm = TRUE)) 1 else first_nonmissing(x$Death_Status),
        death_date_conflict = any(x$death_date_conflict),
        undated_dx_change = any(x$undated_dx_change),
        missing_visit_date = sum(is.na(x$visit_month)),
        n_postdeath_visits = sum(x$after_death, na.rm = TRUE),
        same_month_clinical_conflict = any(
          v %>%
            group_by(visit_month) %>%
            summarise(k = n_distinct(clinical_state), .groups = 'drop') %>%
            pull(k) > 1
          ),
          prior_clinical_MCI = any(prior$clinical_state == 2),
          prior_test_MCI = any(testprior$test_mci == 1),
          n_prior_clinical = nrow(prior),
          n_prior_test = nrow(testprior),
          later_dementia = any(later$clinical_state == 3),
          later_CN_MCI = any(later$clinical_state %in% 1 : 2),
          n_after_dementia = nrow(later)
        )
    }
  ) %>%
    ungroup() %>%
    mutate(
      exclusion = case_when(
        is.na(baseline_month) ~'Missing baseline date',
        undated_dx_change ~'Undated diagnostic change - review',
        death_date_conflict ~'Conflicting death dates - review',
        same_month_clinical_conflict ~'Conflicting cognitive states in same month - review',
        is.na(entry_state) ~'No eligible clinical cognition',
        entry_state == 3 ~'Dementia at first clinical assessment',
        !is.na(first_dementia_month) & first_dementia_month <= entry_month ~'Dementia at risk entry',
        n_clinical_months < 2 ~'No subsequent clinical month',
        TRUE ~'Included'
      ),
      included = exclusion == 'Included',
      incident_pdd = included & !is.na(first_dementia_month) & first_dementia_month > entry_month,
      death_after_last_cognition = !is.na(death_month) & !is.na(last_clinical_month) & death_month >
      last_clinical_month,
      death_same_month_pdd = !is.na(death_month) & !is.na(first_dementia_month) & death_month ==
      first_dementia_month,
      followup_years = as.numeric(last_clinical_month - entry_month) / 365.25
    )

  # Keep full history, even after first dementia, for validation; risk flags only.
  master <- source %>%
    left_join(
      patients %>%
      select(
        PATNO,
        included,
        exclusion,
        entry_month,
        first_dementia_month,
        incident_pdd
      ),
      by = 'PATNO'
    ) %>%
    mutate(
      time_from_baseline = as.numeric(visit_month - baseline_month) / 365.25,
      time_from_entry = as.numeric(visit_month - entry_month) / 365.25,
      in_candidate_risk_history = included & eligible_visit & !is.na(entry_month) & visit_month >=
      entry_month & (is.na(first_dementia_month) | visit_month <= first_dementia_month)
    )
  flow <- patients %>%
    count(exclusion, name = 'N')
  phase <- patients %>%
    group_by(phase) %>%
    summarise(
      N_source = n(),
      N_included = sum(included),
      PDD = sum(incident_pdd),
      deaths_dated = sum(included & !is.na(death_month)),
      median_followup = if (any(included)) median(followup_years[included], na.rm = TRUE) else NA_real_,
      .groups = 'drop'
    )
  summary <- tibble(
    metric = c(
      'All participants',
      'All records',
      'Source PD participants',
      'Included clinical cohort',
      'Incident PDD candidates',
      'Included baseline caudate available',
      'PDD baseline caudate available',
      'Included dated deaths',
      'Included death after last cognition',
      'PDD with prior clinical MCI',
      'PDD with prior test MCI',
      'PDD with >=2 prior test assessments',
      'PDD with later dementia',
      'PDD with later CN/MCI',
      'PDD without later clinical visit',
      'PDD and death same month',
      'Included missing baseline age',
      'Included missing education'
    ),
    value = c(
      n_distinct(raw$PATNO),
      nrow(raw),
      nrow(patients),
      sum(patients$included),
      sum(patients$incident_pdd),
      sum(patients$included & !is.na(patients$baseline_caudate)),
      sum(patients$incident_pdd & !is.na(patients$baseline_caudate)),
      sum(patients$included & !is.na(patients$death_month)),
      sum(patients$included & patients$death_after_last_cognition),
      sum(patients$incident_pdd & patients$prior_clinical_MCI),
      sum(patients$incident_pdd & patients$prior_test_MCI),
      sum(patients$incident_pdd & patients$n_prior_test >= 2),
      sum(patients$incident_pdd & patients$later_dementia),
      sum(patients$incident_pdd & patients$later_CN_MCI),
      sum(patients$incident_pdd & patients$n_after_dementia == 0),
      sum(patients$incident_pdd & patients$death_same_month_pdd),
      sum(patients$included & is.na(patients$baseline_age)),
      sum(patients$included & is.na(patients$education))
    )
  )
  coverage <- master %>%
    filter(included, eligible_visit) %>%
    group_by(YEAR) %>%
    summarise(
      N_patients = n_distinct(PATNO),
      N_visits = n(),
      clinical_available = sum(!is.na(clinical_state)),
      test_available = sum(!is.na(test_mci)),
      MoCA_available = sum(!is.na(moca)),
      .groups = 'drop'
    )
  agreement <- master %>%
    filter(included, eligible_visit) %>%
    count(clinical_state, test_mci, name = 'N_visits')
  review <- patients %>%
    filter(
      exclusion != 'Included' | incident_pdd | death_date_conflict | death_same_month_pdd |
      missing_visit_date > 0 | n_postdeath_visits > 0 | (!is.na(dx_change_month)) | death_after_last_cognition
    )
  pdd_history <- master %>%
    filter(incident_pdd) %>%
    select(
      PATNO,
      EVENT_ID,
      YEAR,
      visit_month,
      PRIMDIAG,
      clinical_state,
      test_mci,
      moca,
      NP1COG,
      PDAQ27,
      MSEADLG,
      eligible_visit,
      first_dementia_month,
      recorded_death_month
    )
  saveRDS(master, file.path(out, 'master_longitudinal.rds'))
  saveRDS(patients, file.path(out, 'patient_level.rds'))
  saveRDS(
    list(
      Summary = summary,
      Cohort_Flow = flow,
      By_Phase = phase,
      Visit_Coverage = coverage,
      Clinical_Test_Agreement = agreement,
      Patient_Level = patients,
      Review_Flags = review,
      PDD_History = pdd_history
    ),
    file.path(out, 'data_audit.rds')
  )
  writeLines(
    capture.output(sessionInfo()),
    file.path(out, 'session_info.txt')
  )
  print(summary, n = Inf)
  print(flow, n = Inf)
  print(phase, n = Inf)
  cat(
    '\nOutput folder:',
    out,
    '\nData audit finished. No hypothesis tests were performed.\n'
  )

})
