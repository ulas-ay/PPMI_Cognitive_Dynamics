# PPMI cognitive transitions and dementia
# 02 Cognitive History
# Run from the repository root using Rscript.

# PPMI Dementia | 02 - Time-updated cognitive history (no hypothesis tests) --------------------
local({
  # PPMI Dementia | 02 - Time-updated cognitive history (no hypothesis tests)
  options(stringsAsFactors = FALSE)

  # All generated files are written to the configured local output directory.
  root <- normalizePath(
    Sys.getenv('PPMI_OUTPUT_DIR', unset = file.path(getwd(), 'outputs')),
    mustWork = FALSE
  )
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  in_dir <- file.path(root, 'data_preparation')
  out <- file.path(root, 'cognitive_history')
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  pkgs <- c('dplyr')
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) stop(
    'Missing R packages: ',
    paste(miss, collapse = ', '),
    '. Run Rscript install_packages.R from the repository root.'
  )
  library(dplyr)
  m <- readRDS(file.path(in_dir, 'master_longitudinal.rds'))
  p <- readRDS(file.path(in_dir, 'patient_level.rds'))
  stopifnot(
    !anyDuplicated(p$PATNO),
    all(
      c('visit_month', 'clinical_state', 'test_mci', 'moca', 'eligible_visit') %in% names(m)
    )
  )

  # Each exposure is updated only with observations available at interval start.
  # LOCF is an explicit approximation, not observed continuous disease state.
  # Alternative 18-month cap limits extrapolation across long gaps.
  last_known <- function(x) {
    z <- x[!is.na(x)]
    if (length(z)) tail(z, 1) else NA_real_
  }
  make_history <- function(days, obs, grid, cap = Inf) {
    state <- NA_real_
    last <- NA_real_
    total <- burden <- run <- 0
    episodes <- reversions <- nobs <- 0L
    ever <- FALSE
    result <- vector('list', length(grid))
    for (i in seq_along(grid)) {
      t <- grid[i]
      if (i > 1 && !is.na(state)) {
        prev <- grid[i - 1]
        dt <- max(0, min(t, last + cap) - prev)
        total <- total + dt
        burden <- burden + dt * state
        if (state == 1) run <- run + dt else run <- 0
        if (t > last + cap) run <- 0
      }
      k <- which(days == t & !is.na(obs))
      if (length(k)) {
        new <- obs[tail(k, 1)]
        if (new == 1 && (is.na(state) || state == 0)) {
          episodes <- episodes + 1L
          run <- 0
        }
        if (!is.na(state) && state == 1 && new == 0) {
          reversions <- reversions + 1L
          run <- 0
        }
        state <- new
        last <- t
        nobs <- nobs + 1L
        ever <- ever || new == 1
      }
      current <- if (!is.na(last) && t - last <= cap) state else NA_real_
      result[[i]] <- data.frame(
        current = current,
        observed_days = total,
        mci_days = burden,
        burden = if (total > 0) burden / total else NA_real_,
        episodes = episodes,
        reversions = reversions,
        consecutive_days = if (!is.na(current) && current == 1) run else if (!is.na(current)) 0 else NA_real_,
        ever_mci = if (nobs > 0) as.integer(ever) else NA_integer_,
        n_assessments = nobs,
        age_days = if (!is.na(last)) t - last else NA_real_
      )
    }
    bind_rows(result)
  }

  # Month conflicts for test status: mark unknown rather than arbitrarily selecting a value.
  unique_state <- function(x) {
    z <- unique(x[!is.na(x)])
    if (length(z) == 1) z else NA_real_
  }
  make_patient <- function(id) {
    q <- p[p$PATNO == id,]
    x <- m[m$PATNO == id & m$eligible_visit %in% TRUE,]
    end <- if (q$incident_pdd) q$first_dementia_month else q$last_clinical_month
    x <- x[!is.na(x$visit_month) & x$visit_month >= q$baseline_month & x$visit_month <= end,]
    x <- x %>%
      arrange(visit_month, YEAR, EVENT_ID) %>%
      group_by(visit_month) %>%
      summarise(
      clinical = unique_state(clinical_state),
      test = unique_state(test_mci),
      test_conflict = n_distinct(test_mci, na.rm = TRUE) > 1,
      moca = last_known(moca),
      .groups = 'drop'
    )
    days <- as.numeric(x$visit_month - q$baseline_month)
    entry <- as.numeric(q$entry_month - q$baseline_month)
    finish <- as.numeric(end - q$baseline_month)
    grid <- sort(unique(c(days, entry, finish)))

    # Clinical dementia is the endpoint, not an MCI exposure.
    clin <- ifelse(x$clinical %in% 1 : 2, x$clinical - 1, NA_real_)
    h1 <- make_history(days, clin, grid)
    h2 <- make_history(days, x$test, grid)
    h3 <- make_history(days, clin, grid, cap = 548)
    h4 <- make_history(days, x$test, grid, cap = 548)
    prefix <- function(z, n) {
      names(z) <- paste0(n, names(z))
      z
    }
    mc <- vapply(grid, function(t) last_known(x$moca[days <= t]), numeric(1))
    mc_age <- vapply(
      grid,
      function(t) {
        z <- days[days <= t & !is.na(x$moca)]
        if (length(z)) t - max(z) else NA_real_
      },
      numeric(1)
    )
    z <- bind_cols(
      data.frame(
        PATNO = id,
        month = q$baseline_month + grid,
        day = grid,
        current_moca = mc,
        moca_age_days = mc_age
      ),
      prefix(h1, 'clinical_'),
      prefix(h2, 'test_'),
      prefix(h3, 'clinical_cap_'),
      prefix(h4, 'test_cap_')
    )

    # No predictor from the endpoint visit is carried backward into an event interval.
    z <- z %>%
      mutate(
        clinical_dynamic = case_when(
          is.na(clinical_current) ~NA_character_,
          clinical_current == 0 & clinical_ever_mci == 0 ~'Never-MCI CN',
          clinical_current == 0 ~'Reverted CN',
          clinical_current == 1 & clinical_consecutive_days >= 365.25 ~'Persistent MCI',
          TRUE ~'Recent MCI'
        ),
        test_dynamic = case_when(
          is.na(test_current) ~NA_character_,
          test_current == 0 & test_ever_mci == 0 ~'Never-MCI CN',
          test_current == 0 ~'Reverted CN',
          test_current == 1 & test_consecutive_days >= 365.25 ~'Persistent MCI',
          TRUE ~'Recent MCI'
        ),
        tstart = day / 365.25,
        tstop = lead(day) / 365.25,
        event = as.integer(q$incident_pdd & !is.na(lead(day)) & lead(day) == finish)
      )
    z <- z %>%
      filter(day >= entry, day < finish, !is.na(tstop), tstop > tstart) %>%
      mutate(
        event = as.integer(event),
        baseline_age = q$baseline_age,
        sex = q$sex,
        education = q$education,
        phase = q$phase,
        baseline_caudate = q$baseline_caudate,
        baseline_putamen = q$baseline_putamen,
        entry_day = entry,
        death_month = q$death_month,
        dx_change_month = q$dx_change_month
      )
    attr(z, 'test_conflicts') <- sum(x$test_conflict)
    z
  }
  ids <- p$PATNO[p$included %in% TRUE]
  parts <- lapply(ids, make_patient)
  conflicts <- sum(
    vapply(parts, function(z) attr(z, 'test_conflicts'), numeric(1))
  )
  risk <- bind_rows(parts) %>%
    arrange(PATNO, tstart)
  stopifnot(
    all(risk$tstop > risk$tstart),
    sum(risk$event) == sum(p$incident_pdd),
    n_distinct(risk$PATNO) == length(ids),
    all(
      risk$clinical_burden >= 0 & risk$clinical_burden <= 1 | is.na(risk$clinical_burden)
    ),
    all(
      risk$test_burden >= 0 & risk$test_burden <= 1 | is.na(risk$test_burden)
    )
  )
  checks <- risk %>%
    group_by(PATNO) %>%
    summarise(
      n = n(),
      events = sum(event),
      event_last = all(event == 0 | row_number() == n()),
      contiguous = all(abs(tstart[- 1] - head(tstop, - 1)) < 1e-8),
      .groups = 'drop'
    )
  stopifnot(
    all(checks$events <= 1),
    all(checks$event_last),
    all(checks$contiguous)
  )

  # Audit nested model feasibility on identical eligible intervals.
  # For formal modeling later, define delayed entry at first usable history and check gaps.
  flags <- list(
    Clinical_current = !is.na(risk$clinical_current),
    Clinical_history = !is.na(risk$clinical_burden) & !is.na(risk$clinical_current),
    Test_history = !is.na(risk$test_burden) & !is.na(risk$test_current),
    Test_history_MoCA = !is.na(risk$test_burden) & !is.na(risk$test_current) & !is.na(risk$current_moca),
    Test_history_DAT = !is.na(risk$test_burden) & !is.na(risk$test_current) & !is.na(risk$current_moca) &
      !is.na(risk$baseline_caudate),
      Clinical_cap = !is.na(risk$clinical_cap_burden) & !is.na(risk$clinical_cap_current),
      Test_cap = !is.na(risk$test_cap_burden) & !is.na(risk$test_cap_current)
    )
  coverage <- bind_rows(
    lapply(
      names(flags),
      function(nm) {
        z <- risk[flags[[nm]],]
        data.frame(
          model = nm,
          patients = n_distinct(z$PATNO),
          intervals = nrow(z),
          events = sum(z$event),
          person_years = sum(z$tstop - z$tstart)
        )
      }
    )
  )
  summary <- data.frame(
    metric = c(
      'Patients',
      'Risk intervals',
      'PDD events',
      'Person-years',
      'Test same-month conflicts',
      'PDD with clinical burden',
      'PDD with test burden',
      'PDD with clinical burden >0',
      'PDD with test burden >0',
      'Patients with any clinical reversion',
      'Patients with any test reversion'
    ),
    value = c(
      n_distinct(risk$PATNO),
      nrow(risk),
      sum(risk$event),
      sum(risk$tstop - risk$tstart),
      conflicts,
      sum(risk$event == 1 & !is.na(risk$clinical_burden)),
      sum(risk$event == 1 & !is.na(risk$test_burden)),
      sum(risk$event == 1 & risk$clinical_burden > 0, na.rm = TRUE),
      sum(risk$event == 1 & risk$test_burden > 0, na.rm = TRUE),
      n_distinct(risk$PATNO[risk$clinical_reversions > 0]),
      n_distinct(risk$PATNO[risk$test_reversions > 0])
    )
  )
  byphase <- risk %>%
    group_by(phase) %>%
    summarise(
      patients = n_distinct(PATNO),
      events = sum(event),
      person_years = sum(tstop - tstart),
      .groups = 'drop'
    )
  by_state <- function(v) risk %>%
    group_by(state = .data[[v]]) %>%
    summarise(
      intervals = n(),
      patients = n_distinct(PATNO),
      events = sum(event),
      person_years = sum(tstop - tstart),
      .groups = 'drop'
    )
  last <- risk %>%
    group_by(PATNO) %>%
    slice_tail(n = 1) %>%
    ungroup()

  # Keep baseline-to-entry histories, but all intervals start at first eligible clinical assessment.
  # Patients excluded for lack of second assessment: audit deaths for later competing-risk design.
  one_visit <- p %>%
    filter(exclusion == 'No subsequent clinical month') %>%
    select(
      PATNO,
      phase,
      entry_month,
      entry_state,
      death_month,
      dx_change_month,
      death_status
    )
  saveRDS(risk, file.path(out, 'risk_intervals.rds'))
  saveRDS(last, file.path(out, 'last_risk_interval.rds'))
  saveRDS(
    list(
      Summary = summary,
      Model_Coverage = coverage,
      By_Phase = byphase,
      Clinical_States = by_state('clinical_dynamic'),
      Test_States = by_state('test_dynamic'),
      PDD_PreEvent = risk %>%
        filter(event == 1),
        Last_Risk_Interval = last,
        One_Visit_Excluded = one_visit,
        Risk_Intervals = risk
      ),
      file.path(out, 'cognitive_history_audit.rds')
    )
  writeLines(
    capture.output(sessionInfo()),
    file.path(out, 'session_info.txt')
  )
  print(summary, row.names = FALSE)
  print(coverage, row.names = FALSE)
  cat('\nDone: ', out, '\nNo hypothesis tests performed.\n', sep = '')

})
