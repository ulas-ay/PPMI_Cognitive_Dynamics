# PPMI cognitive transitions and dementia
# 07 Cognitive Discordance Analysis
# Run from the repository root using Rscript.

# Clinical/test discordance --------------------
local({
  # Clinical/test discordance
  options(stringsAsFactors = FALSE, error = NULL)

  # All generated files are written to the configured local output directory.
  root <- normalizePath(
    Sys.getenv('PPMI_OUTPUT_DIR', unset = file.path(getwd(), 'outputs')),
    mustWork = FALSE
  )
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  out <- file.path(root, 'cognitive_discordance/proportional_hazards')
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  pkgs <- c('dplyr', 'survival')
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) stop(
    'Missing R packages: ',
    paste(miss, collapse = ', '),
    '. Run Rscript install_packages.R from the repository root.'
  )
  library(dplyr)
  library(survival)
  m <- readRDS(file.path(root, 'data_preparation', 'master_longitudinal.rds'))
  p <- readRDS(file.path(root, 'data_preparation', 'patient_level.rds'))
  lev <- c(
    'Concordant normal',
    'Test-only impairment',
    'Clinical-only MCI',
    'Concordant MCI'
  )
  stopifnot(sum(p$included) == 1310, sum(p$incident_pdd) == 82)

  # Require both classifications on the SAME visit, not two independently carried-forward values.
  # Conflicting same-month pairs are unknown; no predictor from the dementia visit is used.
  v <- m %>%
    filter(
      included,
      eligible_visit,
      visit_month >= entry_month,
    is.na(first_dementia_month) | visit_month <= first_dementia_month,
    clinical_state %in% 1 : 3
  )
  unique_num <- function(x) {
    z <- unique(x[!is.na(x)])
    if (length(z) == 1) z else NA_real_
  }
  v <- v %>%
    group_by(PATNO, visit_month) %>%
    summarise(
    clinical = unique_num(clinical_state),
    test = unique_num(test_mci[clinical_state %in% 1 : 2]),
    moca = unique_num(moca[clinical_state %in% 1 : 2 & !is.na(test_mci)]),
    .groups = 'drop'
  ) %>%
    left_join(
      p %>%
      select(
        PATNO,
        baseline_month,
        baseline_age,
        sex,
        education,
        phase,
        baseline_caudate,
        baseline_putamen
      ),
      by = 'PATNO'
    ) %>%
    arrange(PATNO, visit_month)
  v <- v %>%
    mutate(
      time = as.numeric(visit_month - baseline_month) / 365.25,
    phenotype = factor(
      case_when(
        clinical == 1 & test == 0 ~lev[1],
        clinical == 1 & test == 1 ~lev[2],
        clinical == 2 & test == 0 ~lev[3],
        clinical == 2 & test == 1 ~lev[4],
        TRUE ~NA_character_
      ),
      levels = lev
    )
  )

  # All clinical intervals retained in the audit. Missing paired measurements interrupt exposure observation.
  r <- v %>%
    group_by(PATNO) %>%
    mutate(
      tstart = time,
      tstop = lead(time),
      event = as.integer(lead(clinical) == 3)
    ) %>%
    ungroup() %>%
    filter(!is.na(tstop), tstop > tstart, clinical %in% 1 : 2) %>%
    mutate(
      age5 = (baseline_age - 65) / 5,
      sex = factor(sex, levels = c(0, 1), labels = c('Female', 'Male')),
      edu = education - 16,
      phase = factor(phase),
      clinical_mci = as.integer(clinical == 2),
      test_mci = as.integer(test == 1),
      moca_c = moca - 26
    )
  stopifnot(
    sum(r$event) == 82,
    n_distinct(r$PATNO) == 1310,
    all(r$tstop > r$tstart)
  )

  # Primary comparison: same complete paired risk intervals in all nested models.
  # MoCA adjustment is a distinct conditional question, not a criterion for selecting results.
  vars <- c('phenotype', 'age5', 'sex', 'edu', 'phase', 'moca_c')
  paired <- r[complete.cases(r[, vars]),]

  # 18-month validity window: time after expiry is not assumed observed. Events after expiry excluded.
  cap <- paired %>%
    mutate(
      old_stop = tstop,
      tstop = pmin(tstop, tstart + 548 / 365.25),
      event = if_else(tstop >= old_stop - 1e-10, event, 0L)
    )
  sets <- list(All = paired, Phase1 = filter(paired, phase == '1'), Cap18 = cap)
  coverage <- bind_rows(
    lapply(c(list(Source = r), sets), function(z) z),
    .id = 'sample'
  ) %>%
    group_by(sample) %>%
    summarise(
      N = n_distinct(PATNO),
      intervals = n(),
      PDD = sum(event),
      person_years = sum(tstop - tstart),
      .groups = 'drop'
    )
  coverage$events_excluded <- 82 - coverage$PDD
  rates <- bind_rows(sets, .id = 'sample') %>%
    group_by(sample, phenotype) %>%
    summarise(
      N = n_distinct(PATNO),
      intervals = n(),
      events = sum(event),
      PY = sum(tstop - tstart),
      .groups = 'drop'
    ) %>%
    mutate(
      rate = 100 * events / PY,
      lower = ifelse(events == 0, 0, 100 * qchisq(.025, 2 * events) / (2 * PY)),
      upper = 100 * qchisq(.975, 2 * (events + 1)) / (2 * PY)
    )
  qc <- coefout <- ph <- lr <- err <- fits <- list()
  fit <- function(z, terms, key) {
    f <- as.formula(
      paste('Surv(tstart,tstop,event) ~', paste(terms, collapse = ' + ')),
      env = .GlobalEnv
    )
    ww <- character()
    message('Fitting ', key)
    a <- tryCatch(
      withCallingHandlers(
        coxph(
          f,
          data = z,
          cluster = PATNO,
          robust = TRUE,
          ties = 'efron',
          x = TRUE,
          y = TRUE,
          model = TRUE,
          na.action = na.fail
        ),
        warning = function(w) {
          ww <<- c(ww, conditionMessage(w))
          invokeRestart('muffleWarning')
        }
      ),
      error = function(e) e
    )
    if (inherits(a, 'error')) {
      err[[key]] <<- data.frame(model = key, message = conditionMessage(a))
      return(NULL)
    }
    b <- coef(a)
    se <- sqrt(diag(vcov(a)))
    valid <- all(is.finite(b) & is.finite(se) & se > 0) && !any(grepl('infinite|converg|singular', ww, ignore.case = TRUE))
    qc[[key]] <<- data.frame(
      model = key,
      N = n_distinct(z$PATNO),
      events = sum(z$event),
      intervals = nrow(z),
      AIC = AIC(a),
      loglik = a$loglik[2],
      C = summary(a)$concordance[1],
      valid = valid,
      warnings = paste(ww, collapse = ' | ')
    )
    if (!valid) {
      err[[key]] <<- data.frame(model = key, message = 'Unreliable coefficients or convergence warning')
      return(NULL)
    }
    fits[[key]] <<- a
    co <- data.frame(
      model = key,
      term = names(b),
      beta = unname(b),
      SE = unname(se),
      HR = exp(unname(b)),
      lower = exp(unname(b - 1.96 * se)),
      upper = exp(unname(b + 1.96 * se)),
      p = 2 * pnorm(- abs(unname(b / se)))
    )
    co$p_Holm_phenotype <- NA_real_
    idx <- grepl('^phenotype', co$term)
    if (any(idx)) co$p_Holm_phenotype[idx] <- p.adjust(co$p[idx], 'holm', n = 3)
    coefout[[key]] <<- co
    zp <- tryCatch(cox.zph(a), error = function(e) e)
    if (inherits(zp, 'error')) err[[paste0(key, '_PH')]] <<- data.frame(model = key, message = conditionMessage(zp)) else ph[[key]] <<- data.frame(
      model = key,
      term = rownames(zp$table),
      as.data.frame(zp$table),
      row.names = NULL
    )
    a
  }
  compare <- function(a, b, key) {
    if (is.null(a) || is.null(b)) return(invisible(NULL))
    stopifnot(identical(a$y, b$y))
    df <- length(coef(b)) - length(coef(a))
    stat <- 2 * (b$loglik[2] - a$loglik[2])
    lr[[key]] <<- data.frame(
      comparison = key,
      LR = stat,
      df = df,
      p_model_based = pchisq(max(0, stat), df, lower.tail = FALSE),
      delta_AIC = AIC(b) - AIC(a)
    )
  }
  for (nm in names(sets)) {
    z <- sets[[nm]]
    base <- c('age5', 'sex', 'edu', if (nm != 'Phase1') 'strata(phase)')

    # Model comparison tests whether objective test status adds information to clinical classification and vice versa.
    a <- fit(z, c(base, 'clinical_mci'), paste0(nm, '_Clinical'))
    b <- fit(z, c(base, 'test_mci'), paste0(nm, '_Test'))
    c1 <- fit(z, c(base, 'clinical_mci', 'test_mci'), paste0(nm, '_Both'))
    d <- fit(z, c(base, 'phenotype'), paste0(nm, '_Phenotype'))
    e <- fit(z, c(base, 'phenotype', 'moca_c'), paste0(nm, '_Phenotype_MoCA'))
    f <- fit(
      z,
      c(base, 'clinical_mci', 'test_mci', 'moca_c'),
      paste0(nm, '_Both_MoCA')
    )
    compare(a, c1, paste0(nm, '_Add_test_to_clinical'))
    compare(b, c1, paste0(nm, '_Add_clinical_to_test'))
    compare(c1, d, paste0(nm, '_Interaction'))
    compare(f, e, paste0(nm, '_Interaction_MoCA'))
  }

  # Within-patient risk gaps are explicitly reported; missing exposure may be informative.
  gaps <- bind_rows(
    lapply(
      names(sets),
      function(nm) sets[[nm]] %>%
        group_by(PATNO) %>%
        summarise(
          gap = any(tstart - lag(tstop) > 1e-8, na.rm = TRUE),
          .groups = 'drop'
        ) %>%
        summarise(sample = nm, patients_with_gap = sum(gap))
      )
    )
  excluded <- bind_rows(
    lapply(
      names(sets),
      function(nm) data.frame(
        sample = rep(
          nm,
          length(
            setdiff(
              r$PATNO[r$event == 1],
              sets[[nm]]$PATNO[sets[[nm]]$event == 1]
            )
          )
        ),
        PATNO = setdiff(
          r$PATNO[r$event == 1],
          sets[[nm]]$PATNO[sets[[nm]]$event == 1]
        )
      )
    )
  )
  agreement <- v %>%
    count(clinical, test, phenotype, name = 'visits')
  empty <- function(x) if (nrow(x)) x else data.frame(message = 'No rows')
  saveRDS(
    list(
      Coverage = coverage,
      Agreement = agreement,
      State_Rates = rates,
      Model_QC = empty(bind_rows(qc)),
      Coefficients = empty(bind_rows(coefout)),
      Nested_LR = empty(bind_rows(lr)),
      PH_Tests = empty(bind_rows(ph)),
      Risk_Gaps = gaps,
      Excluded_Events = empty(excluded),
      Fit_Errors = empty(bind_rows(err))
    ),
    file.path(out, 'discordance_proportional_hazards_results.rds')
  )
  saveRDS(fits, file.path(out, 'models.rds'))
  saveRDS(sets, file.path(out, 'risk_sets.rds'))
  writeLines(
    capture.output(sessionInfo()),
    file.path(out, 'session_info.txt')
  )
  print(coverage)
  print(rates)
  cat('\nDone: ', out, '\n', sep = '')

})

# Time-varying discordance models using the same risk sets --------------------
local({
  # Time-varying discordance models using the same risk sets
  options(stringsAsFactors = FALSE, error = NULL)

  # All generated files are written to the configured local output directory.
  root <- normalizePath(
    Sys.getenv('PPMI_OUTPUT_DIR', unset = file.path(getwd(), 'outputs')),
    mustWork = FALSE
  )
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  out <- file.path(root, 'cognitive_discordance/time_varying')
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  pkgs <- c('survival', 'dplyr')
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) stop(
    'Missing R packages: ',
    paste(miss, collapse = ', '),
    '. Run Rscript install_packages.R from the repository root.'
  )
  library(survival)
  library(dplyr)
  sets <- readRDS(file.path(root, 'cognitive_discordance/proportional_hazards', 'risk_sets.rds'))
  stopifnot(all(c('All', 'Phase1', 'Cap18') %in% names(sets)))
  qc <- co <- tests <- hrs <- contrasts <- errors <- coverage <- fits <- list()
  for (nm in c('All', 'Phase1', 'Cap18')) {
    z <- sets[[nm]]
    stopifnot(
      sum(z$event) == c(All = 81, Phase1 = 75, Cap18 = 59)[[nm]],
      all(z$tstop > z$tstart)
    )
    vars <- c(
      'clinical_mci',
      'test_mci',
      'moca_c',
      'age5',
      'sex',
      'edu',
      'phase',
      'PATNO',
      'tstart',
      'tstop',
      'event'
    )
    stopifnot(all(complete.cases(z[, vars])))
    cuts <- sort(unique(z$tstop[z$event == 1]))
    stopifnot(all(cuts > 0))
    d <- bind_rows(
      lapply(
        seq_len(nrow(z)),
        function(i) {
          s <- z$tstart[i]
          e <- z$tstop[i]
          ends <- c(cuts[cuts > s & cuts < e], e)
          a <- z[rep(i, length(ends)),, drop = FALSE]
          a$tstart <- c(s, head(ends, - 1))
          a$tstop <- ends
          a$event <- c(rep(0L, length(ends) - 1L), as.integer(z$event[i]))
          a
        }
      )
    )
    stopifnot(
      sum(d$event) == sum(z$event),
      abs(sum(d$tstop - d$tstart) - sum(z$tstop - z$tstart)) < 1e-6,
      all(d$tstop > 0)
    )
    for (v in c('clinical_mci', 'test_mci', 'moca_c')) d[[paste0(v, '_tv')]] <- d[[v]] *
      log(d$tstop / 7)
    base <- c('age5', 'sex', 'edu', if (nm != 'Phase1') 'strata(phase)')
    forms <- list(
      PH = c(base, 'clinical_mci', 'test_mci', 'moca_c'),
      TV = c(
        base,
        'clinical_mci',
        'test_mci',
        'moca_c',
        'clinical_mci_tv',
        'test_mci_tv',
        'moca_c_tv'
      )
    )
    for (k in names(forms)) {
      key <- paste(nm, k, sep = '_')
      message('Fitting ', key)
      w <- character()
      f <- as.formula(
        paste('Surv(tstart,tstop,event) ~', paste(forms[[k]], collapse = ' + '))
      )
      a <- tryCatch(
        withCallingHandlers(
          coxph(
            f,
            data = d,
            cluster = PATNO,
            robust = TRUE,
            ties = 'efron',
            na.action = na.fail,
            x = TRUE,
            y = TRUE
          ),
          warning = function(e) {
            w <<- c(w, conditionMessage(e))
            invokeRestart('muffleWarning')
          }
        ),
        error = function(e) e
      )
      if (inherits(a, 'error')) {
        errors[[key]] <- data.frame(model = key, message = conditionMessage(a))
        next
      }
      b <- coef(a)
      V <- vcov(a)
      se <- sqrt(diag(V))
      valid <- all(is.finite(b) & is.finite(se) & se > 0) && !any(grepl('infinite|converg|singular', w, ignore.case = TRUE))
      qc[[key]] <- data.frame(
        model = key,
        N = n_distinct(z$PATNO),
        events = sum(z$event),
        intervals = nrow(z),
        AIC = AIC(a),
        loglik = a$loglik[2],
        valid = valid,
        warnings = paste(w, collapse = ' | ')
      )
      if (!valid) {
        errors[[key]] <- data.frame(model = key, message = 'Invalid fit')
        next
      }
      fits[[key]] <- a
      co[[key]] <- data.frame(
        model = key,
        term = names(b),
        beta = unname(b),
        SE = unname(se),
        HR = exp(unname(b)),
        lower = exp(unname(b - 1.96 * se)),
        upper = exp(unname(b + 1.96 * se)),
        p = unname(2 * pnorm(- abs(b / se)))
      )
      if (k != 'TV') next
      groups <- list(
        Clinical = c('clinical_mci', 'clinical_mci_tv'),
        Test = c('test_mci', 'test_mci_tv'),
        MoCA = c('moca_c', 'moca_c_tv'),
        Time_interactions = c('clinical_mci_tv', 'test_mci_tv', 'moca_c_tv')
      )
      for (g in names(groups)) {
        ii <- groups[[g]]
        vv <- V[ii, ii, drop = FALSE]
        bb <- b[ii]
        stat <- tryCatch(
          as.numeric(crossprod(bb, solve(vv, bb))),
          error = function(e) NA_real_
        )
        tests[[paste(key, g)]] <- data.frame(
          model = key,
          test = g,
          chisq = stat,
          df = length(ii),
          p = pchisq(stat, length(ii), lower.tail = FALSE)
        )
      }
      for (t in c(3, 5, 7, 10, 12)) {

        # Only report time points within observed event-time range; local support also exported.
        if (t < min(cuts) || t > max(cuts)) next
        for (
          g in c('Clinical', 'Test', 'MoCA', 'Concordant_MCI', 'Clinical_vs_Test')
        ) {
          L <- setNames(rep(0, length(b)), names(b))
          h <- log(t / 7)
          weights <- switch (
            g,
            Clinical = c(1, 0, 0),
            Test = c(0, 1, 0),
            MoCA = c(0, 0, 1),
            Concordant_MCI = c(1, 1, 0),
            Clinical_vs_Test = c(1, - 1, 0)
          )
          L[c('clinical_mci', 'test_mci', 'moca_c')] <- weights
          L[c('clinical_mci_tv', 'test_mci_tv', 'moca_c_tv')] <- weights * h
          est <- sum(L * b)
          s <- sqrt(as.numeric(crossprod(L, V %*% L)))
          hrs[[paste(key, t, g)]] <- data.frame(
            model = key,
            year = t,
            contrast = g,
            HR = exp(est),
            lower = exp(est - 1.96 * s),
            upper = exp(est + 1.96 * s),
            p = 2 * pnorm(- abs(est / s)),
            events_within_2yr = sum(z$event == 1 & abs(z$tstop - t) <= 2)
          )
        }
      }
    }
    a <- fits[[paste0(nm, '_PH')]]
    b <- fits[[paste0(nm, '_TV')]]
    if (!is.null(a) && !is.null(b)) {
      expected <- c(All = - 358.690932, Phase1 = - 337.450445, Cap18 = - 232.405275)[[nm]]
      stopifnot(abs(a$loglik[2] - expected) < 1e-4, identical(a$y, b$y))
      lr <- 2 * (b$loglik[2] - a$loglik[2])
      contrasts[[nm]] <- data.frame(
        sample = nm,
        LR = lr,
        df = 3,
        p_model_based = pchisq(max(0, lr), 3, lower.tail = FALSE),
        delta_AIC = AIC(b) - AIC(a)
      )
    }
    coverage[[nm]] <- data.frame(
      sample = nm,
      N = n_distinct(z$PATNO),
      events = sum(z$event),
      early = sum(z$event == 1 & z$tstop <= 5),
      middle = sum(z$event == 1 & z$tstop > 5 & z$tstop <= 10),
      late = sum(z$event == 1 & z$tstop > 10)
    )
  }
  ww <- bind_rows(tests)
  if (nrow(ww)) {
    ww$p_Holm_MCI <- NA_real_
    for (nm in unique(ww$model)) {
      i <- which(ww$model == nm & ww$test %in% c('Clinical', 'Test'))
      ww$p_Holm_MCI[i] <- p.adjust(ww$p[i], method = 'holm', n = 2)
    }
  }
  empty <- function(x) if (nrow(x)) x else data.frame(message = 'No rows')
  saveRDS(
    list(
      Model_QC = empty(bind_rows(qc)),
      Coefficients = empty(bind_rows(co)),
      Robust_Wald = empty(ww),
      Time_Specific_HR = empty(bind_rows(hrs)),
      Nested_LR = empty(bind_rows(contrasts)),
      Event_Coverage = bind_rows(coverage),
      Fit_Errors = empty(bind_rows(errors))
    ),
    file.path(out, 'discordance_time_varying_results.rds')
  )
  saveRDS(fits, file.path(out, 'models.rds'))
  writeLines(
    capture.output(sessionInfo()),
    file.path(out, 'session_info.txt')
  )
  print(ww)
  print(bind_rows(contrasts))

})

# Sensitivity analysis --------------------
local({
  # Sensitivity analysis
  options(stringsAsFactors = FALSE, error = NULL)

  # All generated files are written to the configured local output directory.
  root <- normalizePath(
    Sys.getenv('PPMI_OUTPUT_DIR', unset = file.path(getwd(), 'outputs')),
    mustWork = FALSE
  )
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  out <- file.path(root, 'cognitive_discordance/sensitivity')
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  pkgs <- c('dplyr', 'survival')
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) stop(
    'Missing R packages: ',
    paste(miss, collapse = ', '),
    '. Run Rscript install_packages.R from the repository root.'
  )
  library(dplyr)
  library(survival)
  p <- readRDS(file.path(root, 'data_preparation', 'patient_level.rds'))
  m <- readRDS(file.path(root, 'data_preparation', 'master_longitudinal.rds'))
  z <- readRDS(file.path(root, 'cognitive_discordance/proportional_hazards', 'risk_sets.rds'))$All
  stopifnot(
    n_distinct(z$PATNO) == 1309,
    sum(z$event) == 81,
    all(z$tstop > z$tstart)
  )

  # Confirmed event: a subsequent eligible investigator dementia assessment. Unconfirmed first events are censored at first diagnosis, not treated as permanently non-demented.
  pdd <- p %>%
    filter(incident_pdd) %>%
    select(
      PATNO,
      first_dementia_month,
      later_dementia,
      later_CN_MCI,
      n_after_dementia,
      death_month,
      dx_change_month
    )
  confirmed <- z %>%
    left_join(pdd %>%
    select(PATNO, later_dementia), by = 'PATNO') %>%
    mutate(
      event = if_else(
        event == 1L & !coalesce(later_dementia, FALSE),
        0L,
        as.integer(event)
      )
    ) %>%
    select(- later_dementia)

  # Exact 1-year lag: intersect the observed outcome-risk intervals with exposure intervals shifted forward by 1 year.
  # No exposure observed after t-1 can contribute at t. Missing paired intervals remain missing.
  lagged <- bind_rows(
    lapply(
      split(z, z$PATNO),
      function(a) {
        a <- a[order(a$tstart),]
        pieces <- list()
        k <- 0L
        for (i in seq_len(nrow(a))) for (j in seq_len(nrow(a))) {
          s <- max(a$tstart[i], a$tstart[j] + 1)
          e <- min(a$tstop[i], a$tstop[j] + 1)
          if (e - s <= 1e-9) next
          b <- a[j,, drop = FALSE]
          b$tstart <- s
          b$tstop <- e
          b$event <- as.integer(a$event[i] == 1 && abs(e - a$tstop[i]) < 1e-9)
          k <- k + 1L
          pieces[[k]] <- b
        }
        bind_rows(pieces)
      }
    )
  )

  # Source patient-level death audit; no claim of dementia-free status beyond last cognitive assessment.
  pa <- p %>%
    filter(included) %>%
    mutate(
      days_last_to_death = as.numeric(death_month - last_clinical_month),
      death_before_or_at_last = !is.na(death_month) & death_month <= last_clinical_month,
      death_within18_after_last = !is.na(days_last_to_death) & days_last_to_death > 0 & days_last_to_death <=
      548,
      death_before_dx = is.na(dx_change_month) | (!is.na(death_month) & death_month < dx_change_month),
      death_before_pdd = is.na(first_dementia_month) | (!is.na(death_month) & death_month <
      first_dementia_month)
    )

  # Competing-event illustration using clinical cohort, time since first eligible clinical cognition.
  # Scenario A: observed cognition window only. Scenario B: permit death within 548 days after last cognitive visit, assuming no intervening recorded PDD; unobserved dementia cannot be excluded.
  make_cr <- function(extend = FALSE) {
    a <- pa %>%
      mutate(
        end = if_else(incident_pdd, first_dementia_month, last_clinical_month),
        status = if_else(incident_pdd, 1L, 0L)
      )
    ok <- with(
      a,
      !is.na(death_month) & death_month > entry_month & death_before_dx & death_before_pdd &
        (
          death_month <= end | (extend & death_within18_after_last & !incident_pdd)
        )
      )
    a$end[ok] <- a$death_month[ok]
    a$status[ok] <- 2L
    a %>%
      mutate(time = as.numeric(end - entry_month) / 365.25) %>%
      filter(is.finite(time), time > 0)
  }
  crsets <- list(Observed_window = make_cr(FALSE), Death18_scenario = make_cr(TRUE))
  crcov <- bind_rows(
    lapply(
      names(crsets),
      function(nm) {
        a <- crsets[[nm]]
        data.frame(
          scenario = nm,
          N = nrow(a),
          PDD = sum(a$status == 1),
          death = sum(a$status == 2),
          censored = sum(a$status == 0)
        )
      }
    )
  )

  # Aalen-Johansen estimator from entry (not baseline); unadjusted, scenario-dependent.
  aj <- bind_rows(
    lapply(
      names(crsets),
      function(nm) {
        a <- crsets[[nm]]
        tt <- sort(unique(a$time[a$status != 0]))
        S <- 1
        F1 <- F2 <- 0
        ans <- data.frame(
          time = 0,
          PDD_CIF = 0,
          death_CIF = 0,
          event_free = 1,
          at_risk = nrow(a)
        )
        for (t in tt) {
          Y <- sum(a$time >= t)
          d1 <- sum(a$time == t & a$status == 1)
          d2 <- sum(a$time == t & a$status == 2)
          F1 <- F1 + S * d1 / Y
          F2 <- F2 + S * d2 / Y
          S <- S * (1 - (d1 + d2) / Y)
          ans <- rbind(
            ans,
            data.frame(time = t, PDD_CIF = F1, death_CIF = F2, event_free = S, at_risk = Y)
          )
        }
        ans$scenario <- nm
        ans
      }
    )
  )
  aj_fixed <- bind_rows(
    lapply(
      names(crsets),
      function(nm) {
        a <- crsets[[nm]]
        b <- aj[aj$scenario == nm,]
        bind_rows(
          lapply(
            c(1, 3, 5, 10),
            function(t) {
              if (t > max(a$time)) return(NULL)
              r <- b[max(which(b$time <= t)),]
              data.frame(
                scenario = nm,
                year = t,
                PDD_CIF = r$PDD_CIF,
                death_CIF = r$death_CIF,
                at_risk = sum(a$time >= t)
              )
            }
          )
        )
      }
    )
  )

  # Audit follow-up and missing paired intervals; descriptive, not adjustment for informative censoring.
  follow <- pa %>%
    group_by(phase, incident_pdd) %>%
    summarise(
      N = n(),
      median_followup = median(followup_years, na.rm = TRUE),
      dated_deaths = sum(!is.na(death_month)),
      death_after_last = sum(death_after_last_cognition),
      death_within18 = sum(death_within18_after_last),
      .groups = 'drop'
    )
  one <- p %>%
    filter(exclusion == 'No subsequent clinical month') %>%
    select(
      PATNO,
      phase,
      entry_month,
      last_clinical_month,
      death_month,
      dx_change_month
    )
  sets <- list(Reference = z, Repeated_PDD = confirmed, Lag1year = lagged)
  qc <- co <- wald <- hr <- err <- fits <- list()
  for (nm in names(sets)) {
    a <- sets[[nm]]
    message('Fitting ', nm)
    if (!nrow(a) || sum(a$event) < 10) {
      err[[nm]] <- data.frame(model = nm, message = 'Insufficient events')
      next
    }
    stopifnot(
      all(a$tstop > a$tstart),
      !anyDuplicated(a[a$event == 1, 'PATNO', drop = FALSE])
    )
    cuts <- sort(unique(a$tstop[a$event == 1]))
    stopifnot(all(cuts > 0))
    d <- bind_rows(
      lapply(
        seq_len(nrow(a)),
        function(i) {
          s <- a$tstart[i]
          e <- a$tstop[i]
          ends <- c(cuts[cuts > s & cuts < e], e)
          b <- a[rep(i, length(ends)),, drop = FALSE]
          b$tstart <- c(s, head(ends, - 1))
          b$tstop <- ends
          b$event <- c(rep(0L, length(ends) - 1L), as.integer(a$event[i]))
          b
        }
      )
    )
    stopifnot(
      sum(d$event) == sum(a$event),
      abs(sum(d$tstop - d$tstart) - sum(a$tstop - a$tstart)) < 1e-6
    )
    for (v in c('clinical_mci', 'test_mci', 'moca_c')) d[[paste0(v, '_tv')]] <- d[[v]] *
      log(d$tstop / 7)
    w <- character()
    f <- tryCatch(
      withCallingHandlers(
        coxph(
          Surv(tstart, tstop, event) ~age5 + sex + edu + strata(phase) + clinical_mci + test_mci +
            moca_c + clinical_mci_tv + test_mci_tv + moca_c_tv,
            data = d,
            cluster = PATNO,
            robust = TRUE,
            ties = 'efron',
            na.action = na.fail
          ),
          warning = function(e) {
            w <<- c(w, conditionMessage(e))
          invokeRestart('muffleWarning')
        }
      ),
      error = function(e) e
    )
    if (inherits(f, 'error')) {
      err[[nm]] <- data.frame(model = nm, message = conditionMessage(f))
      next
    }
    b <- coef(f)
    V <- vcov(f)
    se <- sqrt(diag(V))
    valid <- all(is.finite(b) & is.finite(se) & se > 0) && !any(grepl('infinite|converg|singular', w, ignore.case = TRUE))
    qc[[nm]] <- data.frame(
      model = nm,
      N = n_distinct(a$PATNO),
      events = sum(a$event),
      intervals = nrow(a),
      AIC = AIC(f),
      loglik = f$loglik[2],
      valid = valid,
      warnings = paste(w, collapse = ' | ')
    )
    if (!valid) {
      err[[nm]] <- data.frame(model = nm, message = 'Invalid fit')
      next
    }
    if (nm == 'Reference') stopifnot(abs(f$loglik[2] + 350.455667) < 1e-4)
    fits[[nm]] <- f
    co[[nm]] <- data.frame(
      model = nm,
      term = names(b),
      beta = unname(b),
      SE = unname(se),
      HR = exp(unname(b)),
      lower = exp(unname(b - 1.96 * se)),
      upper = exp(unname(b + 1.96 * se)),
      p = unname(2 * pnorm(- abs(b / se)))
    )
    for (v in c('clinical_mci', 'test_mci', 'moca_c')) {
      ii <- c(v, paste0(v, '_tv'))
      stat <- tryCatch(
        as.numeric(crossprod(b[ii], solve(V[ii, ii, drop = FALSE], b[ii]))),
        error = function(e) NA_real_
      )
      wald[[paste(nm, v)]] <- data.frame(
        model = nm,
        term = v,
        chisq = stat,
        df = 2,
        p = pchisq(stat, 2, lower.tail = FALSE)
      )
    }
    for (t in c(3, 5, 7, 10, 12)) if (t >= min(cuts) && t <= max(cuts)) for (g in c('Clinical', 'Test', 'Concordant_MCI', 'Clinical_vs_Test')) {
      L <- setNames(rep(0, length(b)), names(b))
      weights <- switch (
        g,
        Clinical = c(1, 0),
        Test = c(0, 1),
        Concordant_MCI = c(1, 1),
        Clinical_vs_Test = c(1, - 1)
      )
      L[c('clinical_mci', 'test_mci')] <- weights
      L[c('clinical_mci_tv', 'test_mci_tv')] <- weights * log(t / 7)
      est <- sum(L * b)
      s <- sqrt(as.numeric(crossprod(L, V %*% L)))
      hr[[paste(nm, t, g)]] <- data.frame(
        model = nm,
        year = t,
        contrast = g,
        HR = exp(est),
        lower = exp(est - 1.96 * s),
        upper = exp(est + 1.96 * s),
        p = 2 * pnorm(- abs(est / s))
      )
    }
  }
  ww <- bind_rows(wald)
  if (nrow(ww)) {
    ww$p_Holm_MCI <- NA_real_
    for (nm in unique(ww$model)) {
      i <- which(ww$model == nm & ww$term %in% c('clinical_mci', 'test_mci'))
      ww$p_Holm_MCI[i] <- p.adjust(ww$p[i], 'holm', n = 2)
    }
  }
  coverage <- bind_rows(
    lapply(
      names(sets),
      function(nm) {
        a <- sets[[nm]]
        data.frame(
          model = nm,
          N = n_distinct(a$PATNO),
          events = sum(a$event),
          intervals = nrow(a),
          person_years = sum(a$tstop - a$tstart)
        )
      }
    )
  )
  empty <- function(a) if (nrow(a)) a else data.frame(message = 'No rows')
  saveRDS(
    list(
      Coverage = coverage,
      Model_QC = empty(bind_rows(qc)),
      Coefficients = empty(bind_rows(co)),
      Robust_Wald = empty(ww),
      Time_Specific_HR = empty(bind_rows(hr)),
      PDD_Validation = pdd,
      Death_Coverage = crcov,
      Death_CIF = aj_fixed,
      Death_CIF_full = aj,
      Followup_Audit = follow,
      One_Visit = one,
      Fit_Errors = empty(bind_rows(err))
    ),
    file.path(out, 'discordance_sensitivity_results.rds')
  )
  saveRDS(fits, file.path(out, 'models.rds'))
  writeLines(
    capture.output(sessionInfo()),
    file.path(out, 'session_info.txt')
  )
  print(coverage)
  print(ww)
  print(crcov)

})

# Dementia-record consistency summary --------------------
local({
  root <- normalizePath(
    Sys.getenv('PPMI_OUTPUT_DIR', unset = file.path(getwd(), 'outputs')),
    mustWork = FALSE
  )

  # Aggregate subsequent cognitive classifications (no patient identifiers).
  v <- readRDS(file.path(
    root, 'cognitive_discordance/sensitivity', 'discordance_sensitivity_results.rds'
  ))[['PDD_Validation']]
  vv <- data.frame(
    Category = c(
      'No subsequent cognitive assessment',
      'Subsequent dementia only',
      'Subsequent CN/MCI only',
      'Both subsequent dementia and CN/MCI',
      'Other subsequent assessment pattern'
    ),
    N = c(
      sum(v$n_after_dementia == 0, na.rm = TRUE),
      sum(
        v$n_after_dementia > 0 & v$later_dementia & !v$later_CN_MCI,
        na.rm = TRUE
      ),
      sum(
        v$n_after_dementia > 0 & !v$later_dementia & v$later_CN_MCI,
        na.rm = TRUE
      ),
      sum(
        v$n_after_dementia > 0 & v$later_dementia & v$later_CN_MCI,
        na.rm = TRUE
      ),
      sum(
        v$n_after_dementia > 0 & !v$later_dementia & !v$later_CN_MCI,
        na.rm = TRUE
      )
    )
  )
  stopifnot(sum(vv$N) == nrow(v))
  saveRDS(vv, file.path(root, 'cognitive_discordance/sensitivity', 'dementia_validation_summary.rds'))
  print(vv)

})

# Publication figures --------------------
local({
  # Publication figures from saved analysis results.
  # All generated files are written to the configured local output directory.
  root <- normalizePath(
    Sys.getenv('PPMI_OUTPUT_DIR', unset = file.path(getwd(), 'outputs')),
    mustWork = FALSE
  )
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  out <- file.path(root, 'figures')
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  pkgs <- c(
    'dplyr',
    'ggplot2',
    'patchwork',
    'scales',
    'ragg',
    'systemfonts',
    'survival'
  )
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop(
    'Missing R packages: ',
    paste(missing, collapse = ', '),
    '. Run Rscript install_packages.R from the repository root.'
  )
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  font <- if (any(systemfonts::system_fonts()$family == 'Arial')) 'Arial' else 'sans'
  read <- function(folder, file, key) {
    p <- file.path(root, folder, file)
    if (!file.exists(p)) stop('Missing analysis results: ', p)
    readRDS(p)[[key]]
  }
  dis <- function(s) read('cognitive_discordance/proportional_hazards', 'discordance_proportional_hazards_results.rds', s)
  tv <- function(s) read('cognitive_discordance/time_varying', 'discordance_time_varying_results.rds', s)
  sens <- function(s) read('cognitive_discordance/sensitivity', 'discordance_sensitivity_results.rds', s)
  base <- theme_classic(base_size = 9, base_family = font) +
    theme(
      plot.title = element_text(size = 9, face = 'bold'),
      plot.tag = element_text(size = 11, face = 'bold'),
      axis.line = element_line(linewidth = .35),
      axis.ticks = element_line(linewidth = .3),
      legend.title = element_blank(),
      legend.position = 'bottom',
      legend.text = element_text(size = 8),
      strip.background = element_blank(),
      strip.text = element_text(face = 'bold', size = 8.5),
      plot.margin = margin(5, 6, 5, 6)
    )
  theme_set(base)
  colors <- c(
    'Concordant normal' = '#777777',
    'Test-only impairment' = '#0072B2',
    'Clinical-only MCI' = '#D55E00',
    'Concordant MCI' = '#6A3D9A'
  )
  statecolors <- c('CN' = '#0072B2', 'MCI' = '#E69F00', 'PDD' = '#6A3D9A')
  phen <- names(colors)
  savefig <- function(p, n, h = 120, w = 185) {
    ggsave(
      file.path(out, paste0(n, '.pdf')),
      p,
      device = grDevices::cairo_pdf,
      width = w,
      height = h,
      units = 'mm',
      bg = 'white'
    )
    ggsave(
      file.path(out, paste0(n, '.tiff')),
      p,
      device = ragg::agg_tiff,
      width = w,
      height = h,
      units = 'mm',
      dpi = 600,
      compression = 'lzw',
      bg = 'white'
    )
    ggsave(
      file.path(out, paste0(n, '.png')),
      p,
      device = ragg::agg_png,
      width = w,
      height = h,
      units = 'mm',
      dpi = 180,
      bg = 'white'
    )
    message('Saved ', n)
  }

  # Figure 2. Paired assessments and crude incidence.
  a <- dis('Agreement') %>%
    filter(!is.na(phenotype), phenotype %in% phen) %>%
    mutate(
      clinical = factor(
        clinical,
        levels = c(2, 1),
        labels = c('Clinical MCI', 'Clinical normal')
      ),
      test = factor(
        test,
        levels = c(0, 1),
        labels = c('Tests normal', 'Tests impaired')
      ),
      phenotype = factor(phenotype, levels = phen),
      pct = 100 * visits / sum(visits),
      lab = sprintf(
        '%s\n%s (%.1f%%)',
        gsub(' ', '\n', as.character(phenotype), fixed = TRUE),
        format(visits, big.mark = ','),
        pct
      )
    )
  p3a <- ggplot(a, aes(test, clinical, fill = phenotype)) +
    geom_tile(alpha = .16, color = 'white', linewidth = 1) +
    geom_text(aes(label = lab), size = 2.65, family = font, lineheight = .9) +
    scale_fill_manual(values = colors) +
    labs(
      x = NULL,
      y = NULL,
      title = 'Paired cognitive assessments',
      subtitle = sprintf(
        'Discordant: %s of %s (%.1f%%) visits',
        format(sum(a$visits[a$phenotype %in% phen[2 : 3]]), big.mark = ','),
        format(sum(a$visits), big.mark = ','),
        sum(a$pct[a$phenotype %in% phen[2 : 3]])
      )
    ) + theme(
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      legend.position = 'none',
      axis.text = element_text(size = 8)
    )
  b <- dis('State_Rates') %>%
    filter(sample == 'All') %>%
    mutate(phenotype = factor(phenotype, levels = rev(phen)))
  b <- b %>%
    mutate(ypos = as.numeric(phenotype))
  right3 <- max(b$upper) * 1.07
  p3b <- ggplot(b, aes(rate, ypos, color = phenotype)) +
    geom_segment(aes(x = lower, xend = upper, yend = ypos), linewidth = .7) +
    geom_point(size = 2.3) +
  geom_text(
    aes(x = right3 + 1.2, label = sprintf('%.2f', rate)),
    hjust = 1,
    size = 2.45,
    family = font,
    color = 'black'
  ) +
  geom_text(
    aes(x = right3 + 4.2, label = events),
    hjust = 1,
    size = 2.45,
    family = font,
    color = 'black'
  ) +
  geom_text(
    aes(x = right3 + 8.5, label = format(round(PY), big.mark = ',')),
    hjust = 1,
    size = 2.45,
    family = font,
    color = 'black'
  ) +
  annotate(
    'text',
    x = right3 + 1.2,
    y = 4.65,
    label = 'Rate',
    hjust = 1,
    size = 2.35,
    family = font,
    fontface = 'bold',
    color = 'black'
  ) +
  annotate(
    'text',
    x = right3 + 4.2,
    y = 4.65,
    label = 'Events',
    hjust = 1,
    size = 2.35,
    family = font,
    fontface = 'bold',
    color = 'black'
  ) +
  annotate(
    'text',
    x = right3 + 8.5,
    y = 4.65,
    label = 'PY',
    hjust = 1,
    size = 2.35,
    family = font,
    fontface = 'bold',
    color = 'black'
  ) +
  scale_y_continuous(
    breaks = 1 : 4,
    labels = levels(b$phenotype),
    limits = c(.55, 4.95)
  ) +
  scale_color_manual(values = colors) +
    scale_x_continuous(
      limits = c(0, right3 + 9.2),
      breaks = c(0, 5, 10, 15),
      expand = expansion(mult = c(.02, 0))
    ) +
  labs(
    x = 'Dementia events per 100 person-years (95% CI)',
    y = NULL,
    title = 'Crude dementia incidence',
    subtitle = 'PY, person-years'
  ) + theme(legend.position = 'none')
  savefig(
    (p3a | p3b) + plot_layout(widths = c(.85, 1.55)) + plot_annotation(tag_levels = 'A'),
    'figure_2_diagnostic_discordance',
    103
  )

  # Figure 3. Actual exported time-specific HRs; no interpolated confidence bands.
  labels <- c(
    Clinical = 'Clinical-only MCI',
    Test = 'Test-only impairment',
    Concordant_MCI = 'Concordant MCI'
  )
  hr <- bind_rows(
    tv('Time_Specific_HR') %>%
      filter(model == 'All_TV') %>%
      mutate(analysis = 'Reference model'),
      sens('Time_Specific_HR') %>%
      filter(model == 'Lag1year') %>%
      mutate(analysis = 'One-year lagged model')
    ) %>%
    filter(contrast %in% names(labels)) %>%
    mutate(
      phenotype = factor(unname(labels[contrast]), levels = phen[- 1]),
      analysis = factor(analysis, levels = c('Reference model', 'One-year lagged model'))
    )
  stopifnot(
    nrow(hr) == 30,
    all(hr$lower > 0),
    all(hr$upper >= hr$HR),
    all(hr$lower <= hr$HR)
  )

  # Continuous confidence bands calculated from the fitted model coefficients
  # and the full cluster-robust covariance matrix. No interpolation of pointwise CIs.
  readmodel <- function(folder, file, key) {
    p <- file.path(root, folder, file)
    if (!file.exists(p)) stop('Missing fitted model: ', p)
    obj <- readRDS(p)[[key]]
    if (is.null(obj)) stop('Missing model key: ', key)
    obj
  }
  models <- list(
    'Reference model' = readmodel('cognitive_discordance/time_varying', 'models.rds', 'All_TV'),
    'One-year lagged model' = readmodel('cognitive_discordance/sensitivity', 'models.rds', 'Lag1year')
  )
  calc_hr <- function(f, t, contrast) {
    b <- stats::coef(f)
    V <- stats::vcov(f)
    L <- setNames(rep(0, length(b)), names(b))
    weights <- switch (
      contrast,
      Clinical = c(1, 0),
      Test = c(0, 1),
      Concordant_MCI = c(1, 1)
    )
    vars <- c('clinical_mci', 'test_mci', 'clinical_mci_tv', 'test_mci_tv')
    stopifnot(all(vars %in% names(b)), all(is.finite(V)))
    L[vars] <- c(weights, weights * log(t / 7))
    est <- sum(L * b)
    se <- sqrt(as.numeric(crossprod(L, V %*% L)))
    data.frame(
      year = t,
      contrast = contrast,
      HR = exp(est),
      lower = exp(est - 1.96 * se),
      upper = exp(est + 1.96 * se)
    )
  }
  curves <- bind_rows(
    lapply(
      names(models),
      function(nm) {
        z <- hr[as.character(hr$analysis) == nm,]
        ts <- seq(min(z$year), max(z$year), length.out = 181)

        # Verify every exported time-specific estimate and CI against fitted model.
        check <- bind_rows(
          lapply(
            seq_len(nrow(z)),
            function(i) calc_hr(models[[nm]], z$year[i], z$contrast[i])
          )
        )
        stopifnot(
          max(
            abs(
              as.matrix(check[, c('HR', 'lower', 'upper')]) - as.matrix(z[, c('HR', 'lower', 'upper')])
            )
          ) < 1e-5
        )
        bind_rows(
          lapply(
            names(labels),
            function(k) bind_rows(lapply(ts, function(t) calc_hr(models[[nm]], t, k)))
          )
        ) %>%
          mutate(analysis = nm)
      }
    )
  ) %>%
    mutate(
      phenotype = factor(unname(labels[contrast]), levels = phen[- 1]),
      analysis = factor(analysis, levels = names(models))
    )
  p4 <- ggplot(
    curves,
    aes(year, HR, color = phenotype, fill = phenotype, group = phenotype)
  ) +
  geom_hline(yintercept = 1, linetype = 2, color = 'grey45', linewidth = .4) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .12, color = NA) +
  geom_line(aes(linetype = phenotype), linewidth = .7) +
  geom_point(data = hr, aes(shape = phenotype), size = 1.65) +
    facet_wrap(
      ~analysis,
      labeller = as_labeller(
        c(
          'Reference model' = 'A   Main analysis\nn = 1,309; 81 events',
          'One-year lagged model' = 'B   One-year lagged analysis\nn = 1,248; 73 events'
        )
      )
    ) +
  scale_color_manual(values = colors) +
    scale_fill_manual(values = colors) +
  scale_y_log10(
    breaks = c(.5, 1, 2, 5, 10, 20, 50, 100),
    labels = scales::label_number()
  ) +
  scale_x_continuous(breaks = c(3, 5, 7, 10, 12)) +
    labs(x = 'Years from baseline', y = 'Hazard ratio (pointwise 95% CI)') +
  scale_shape_manual(
    values = c(
      'Test-only impairment' = 16,
      'Clinical-only MCI' = 17,
      'Concordant MCI' = 15
    )
  ) + scale_linetype_manual(
    values = c(
      'Test-only impairment' = 'solid',
      'Clinical-only MCI' = 'dashed',
      'Concordant MCI' = 'dotdash'
    )
  ) + guides(
    fill = 'none',
    shape = 'none',
    linetype = 'none',
    color = guide_legend(
      override.aes = list(
        shape = c(16, 17, 15),
        linetype = c('solid', 'dashed', 'dotdash')
      )
    )
  ) + theme(
    legend.position = 'bottom',
    strip.text = element_text(face = 'bold', lineheight = 1.1, size = 8.5)
  )
  savefig(p4, 'figure_3_time_varying_hazards', 112)

  # Supplementary: death scenario, no fabricated CI.
  cif <- sens('Death_CIF_full')
  cif <- cif %>%
    mutate(
      scenario = factor(
        scenario,
        levels = c('Observed_window', 'Death18_scenario'),
        labels = c('Observed cognitive follow-up', 'Death within 18 months scenario')
      )
    )
  ps <- ggplot(cif, aes(time, PDD_CIF, color = scenario, linetype = scenario)) +
    geom_step(linewidth = .7) +
    scale_color_manual(values = c('#444444', '#0072B2')) +
    scale_linetype_manual(values = c('solid', 'dashed')) +
    scale_y_continuous(labels = scales::label_percent()) +
    labs(
      x = 'Years from first eligible cognitive assessment',
      y = 'Cumulative incidence of\nfirst dementia record'
    )
  savefig(ps, 'supplementary_figure_2_death_scenarios', 95)

  writeLines(capture.output(sessionInfo()), file.path(out, 'session_info_cognitive_discordance_analysis.txt'))

})
