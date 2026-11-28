# PPMI cognitive transitions and dementia
# 05 Cognitive Burden Analysis
# Run from the repository root using Rscript.

# PPMI Dementia | 05 - Time-dependent cause-specific Cox models --------------------
local({
  # PPMI Dementia | 05 - Time-dependent cause-specific Cox models
  options(stringsAsFactors = FALSE, error = NULL)

  # All generated files are written to the configured local output directory.
  root <- normalizePath(
    Sys.getenv('PPMI_OUTPUT_DIR', unset = file.path(getwd(), 'outputs')),
    mustWork = FALSE
  )
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(root, 'figures', 'diagnostics'), recursive = TRUE, showWarnings = FALSE)
  message('Fitting cognitive burden models (PH diagnostics) | R ', getRversion())
  out <- file.path(root, 'cognitive_burden/proportional_hazards')
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  pkgs <- c('survival', 'dplyr', 'ggplot2')
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) stop(
    'Missing R packages: ',
    paste(miss, collapse = ', '),
    '. Run Rscript install_packages.R from the repository root.'
  )
  library(survival)
  library(dplyr)
  library(ggplot2)
  r <- readRDS(file.path(root, 'cognitive_history', 'risk_intervals.rds'))
  stopifnot(
    all(r$tstop > r$tstart),
    sum(r$event) == 82,
    n_distinct(r$PATNO) == 1310
  )
  r <- r %>%
    mutate(
      age5 = (baseline_age - 65) / 5,
      sex = factor(sex, levels = c(0, 1), labels = c('Female', 'Male')),
      edu = education - 16,
      phase = factor(phase),
      moca = current_moca - 26,
      dat01 = baseline_caudate / 0.1,
      test_b10 = test_burden * 10,
      clinical_b10 = clinical_burden * 10
    )
  base <- c('age5', 'sex', 'edu', 'strata(phase)')

  # All nested comparisons use exactly the same risk intervals.
  # Time origin is baseline; entry is delayed until eligible exposure history exists.
  # Burden and other exposures are updated at observed visit/grid starts, not at event endpoints.
  # Death after last cognition is not counted as known dementia-free follow-up.
  ph_objects <- list()
  fits <- list()
  coefficients <- list()
  qc <- list()
  ph <- list()
  tests <- list()
  errs <- list()
  coverage <- list()
  exclusions <- list()
  fit_one <- function(z, terms, nm) {
    message(
      'Fitting: ',
      nm,
      ' | intervals=',
      nrow(z),
      ' | events=',
      sum(z$event)
    )
    f <- as.formula(
      paste('Surv(tstart,tstop,event) ~', paste(terms, collapse = ' + ')),
      env = .GlobalEnv
    )
    warnings <- character()
    ans <- tryCatch(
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
          warnings <<- c(warnings, conditionMessage(w))
          invokeRestart('muffleWarning')
        }
      ),
      error = function(e) e
    )
    if (inherits(ans, 'error')) {
      errs[[nm]] <<- data.frame(model = nm, message = conditionMessage(ans))
      return(NULL)
    }
    fits[[nm]] <<- ans
    b <- coef(ans)
    se <- sqrt(diag(vcov(ans)))
    s <- summary(ans)
    coefficients[[nm]] <<- data.frame(
      model = nm,
      term = names(b),
      beta = unname(b),
      robust_se = unname(se),
      HR = exp(unname(b)),
      lower = exp(unname(b) - qnorm(.975) * unname(se)),
      upper = exp(unname(b) + qnorm(.975) * unname(se)),
      p = 2 * pnorm(- abs(unname(b / se)))
    )
    qc[[nm]] <<- data.frame(
      model = nm,
      patients = n_distinct(z$PATNO),
      intervals = nrow(z),
      events = sum(z$event),
      person_years = sum(z$tstop - z$tstart),
      loglik = ans$loglik[2],
      AIC = AIC(ans),
      parameters = sum(!is.na(b)),
      apparent_C = s$concordance[1],
      warnings = paste(unique(warnings), collapse = ' | '),
      finite = all(is.finite(b) & is.finite(se))
    )
    zp <- tryCatch(cox.zph(ans), error = function(e) e)
    if (inherits(zp, 'error')) {
      errs[[paste0(nm, '_PH')]] <<- data.frame(model = nm, message = conditionMessage(zp))
    } else {
      ph[[nm]] <<- data.frame(
        model = nm,
        term = rownames(zp$table),
        as.data.frame(zp$table),
        row.names = NULL
      )
      ph_objects[[nm]] <<- zp
    }
    ans
  }

  # Keep only eligible rows. For the primary analysis, missing history occurs at entry;
  # QC reports any internal gaps and events lost. Capped sensitivity permits re-entry
  # when a fresh assessment is available, so it targets observed/recently assessed time.
  select_rows <- function(z, vars, nm) {
    message('Preparing sample: ', nm)
    keep <- complete.cases(
      z[, unique(
        c(
          'PATNO',
          'tstart',
          'tstop',
          'event',
          'age5',
          'sex',
          'edu',
          'phase',
          vars
        )
      )]
    )
    a <- z[keep,] %>%
      arrange(PATNO, tstart)
    gaps <- a %>%
      group_by(PATNO) %>%
      summarise(
        gap = any(tstart - lag(tstop) > 1e-8, na.rm = TRUE),
        .groups = 'drop'
      )
    coverage[[nm]] <<- data.frame(
      sample = nm,
      patients = n_distinct(a$PATNO),
      intervals = nrow(a),
      events = sum(a$event),
      person_years = sum(a$tstop - a$tstart),
      internal_gap_patients = sum(gaps$gap),
      excluded_events = sum(z$event) - sum(a$event)
    )
    excluded_ids <- z$PATNO[z$event == 1 & !keep]
    exclusions[[nm]] <<- data.frame(
      sample = rep(nm, length(excluded_ids)),
      PATNO = excluded_ids,
      stringsAsFactors = FALSE
    )
    a
  }
  compare <- function(a, b, nm) {
    if (is.null(a) || is.null(b)) return(invisible(NULL))
    stopifnot(identical(a$y, b$y))
    df <- sum(!is.na(coef(b))) - sum(!is.na(coef(a)))
    stat <- 2 * (b$loglik[2] - a$loglik[2])
    tests[[nm]] <<- data.frame(
      comparison = nm,
      LR = stat,
      df = df,
      p_model_based = if (df > 0) pchisq(max(0, stat), df, lower.tail = FALSE) else NA_real_,
      delta_AIC = AIC(b) - AIC(a)
    )
  }
  run_nested <- function(z, prefix, exposure = 'test', dat = FALSE, phase1 = FALSE) {
    cur <- paste0(exposure, '_current')
    bur <- paste0(exposure, '_b10')
    v <- c(cur, bur, 'moca', if (dat) 'dat01')
    z <- select_rows(z, v, prefix)
    b <- if (phase1) setdiff(base, 'strata(phase)') else base
    a1 <- fit_one(z, b, paste0(prefix, '_M1'))
    a2 <- fit_one(z, c(b, cur), paste0(prefix, '_M2'))
    a3 <- fit_one(z, c(b, cur, bur), paste0(prefix, '_M3'))
    a4 <- fit_one(z, c(b, cur, bur, 'moca'), paste0(prefix, '_M4'))

    # Key test: incremental burden conditional on current test status AND MoCA.
    a0 <- fit_one(z, c(b, cur, 'moca'), paste0(prefix, '_M4_no_burden'))
    compare(a2, a3, paste0(prefix, '_M2_vs_M3'))
    compare(a0, a4, paste0(prefix, '_MoCA_adjusted_burden'))
    if (dat) {
      a5 <- fit_one(z, c(b, cur, bur, 'moca', 'dat01'), paste0(prefix, '_M5'))
      compare(a4, a5, paste0(prefix, '_DAT_increment'))
    }
    invisible(z)
  }
  primary <- run_nested(r, 'Primary_test')
  if (coverage[['Primary_test']]$internal_gap_patients > 0) warning('Primary sample has internal gaps; review before interpretation.')
  run_nested(r, 'Clinical_history', exposure = 'clinical')
  run_nested(filter(r, phase == '1'), 'Phase1_test', phase1 = TRUE)
  run_nested(r, 'DAT_test', dat = TRUE)

  # 18-month cap: split at expiry. Retain known-exposure segment only;
  # no event is assigned to an artificial split. An event exactly at expiry is retained.
  cap <- r %>%
    mutate(
      expiry = tstart + (548 - test_cap_age_days) / 365.25,
      original_stop = tstop,
    tstop = pmin(tstop, expiry),
    event = if_else(
      !is.na(tstop) & tstop >= original_stop - 1e-10,
      as.integer(event),
      0L
    ),
    test_current = test_cap_current,
    test_b10 = 10 * test_cap_burden
  ) %>%
    filter(!is.na(tstop), tstop > tstart + 1e-10)
  run_nested(cap, 'Cap18_test')
  coverage[['Cap18_test']]$excluded_events <- sum(r$event) - coverage[['Cap18_test']]$events

  # Dynamic states: split at 365.25-day threshold, under LOCF assumption.
  split_dynamic <- function(z, prefix) {
    state <- paste0(prefix, '_current')
    run <- paste0(prefix, '_consecutive_days')
    dyn <- paste0(prefix, '_dynamic')
    cut <- z$tstart + (365.25 - z[[run]]) / 365.25
    idx <- which(
      z[[state]] == 1 & z[[run]] < 365.25 & cut > z$tstart + 1e-10 & cut < z$tstop - 1e-10
    )
    if (!length(idx)) return(z)
    a <- z[idx,]
    b <- a
    a$tstop <- cut[idx]
    a$event <- 0L
    b$tstart <- cut[idx]
    b[[dyn]] <- 'Persistent MCI'
    bind_rows(z[- idx,, drop = FALSE], a, b) %>%
      arrange(PATNO, tstart)
  }
  for (ex in c('test', 'clinical')) {
    z <- split_dynamic(r, ex)
    stopifnot(
      sum(z$event) == sum(r$event),
      abs(sum(z$tstop - z$tstart) - sum(r$tstop - r$tstart)) < 1e-6
    )
    z$dynamic <- factor(
      z[[paste0(ex, '_dynamic')]],
      levels = c('Never-MCI CN', 'Reverted CN', 'Recent MCI', 'Persistent MCI')
    )
    z <- select_rows(z, c('dynamic', 'moca'), paste0('Dynamic_', ex))
    fit_one(z, c(base, 'dynamic'), paste0('Dynamic_', ex, '_adjusted'))
    fit_one(z, c(base, 'dynamic', 'moca'), paste0('Dynamic_', ex, '_MoCA'))
  }

  # Phase 1 indirect multistate refit is not performed here; separate from Cox models.
  empty <- function(x) if (length(x)) bind_rows(x) else data.frame(message = 'None')
  res <- empty(coefficients)
  message('Saving analysis results...')
  saveRDS(
    list(
      Model_QC = empty(qc),
      Coefficients = res,
      Nested_LR = empty(tests),
      PH_Tests = empty(ph),
      Sample_Coverage = empty(coverage),
      Excluded_Event_IDs = empty(exclusions),
      Fit_Errors = empty(errs)
    ),
    file.path(out, 'burden_proportional_hazards_results.rds')
  )
  message('Saving model objects...')
  saveRDS(fits, file.path(out, 'cox_models.rds'))
  saveRDS(primary, file.path(out, 'primary_risk_set.rds'))
  message('Creating forest plot...')
  if ('term' %in% names(res)) {
    f <- res %>%
      filter(
        term %in% c('test_b10', 'clinical_b10'),
        grepl('_M4$', model),
        is.finite(lower),
        is.finite(upper)
      )
    if (nrow(f)) {
      g <- ggplot(f, aes(x = HR, y = model)) +
        geom_vline(xintercept = 1, linetype = 2) +
        geom_segment(aes(x = lower, xend = upper, yend = model)) +
        geom_point(size = 2.5) +
        scale_x_log10() +
        labs(
          x = 'Hazard ratio per 10 percentage-point increase in cumulative MCI burden',
          y = NULL
        ) + theme_bw(base_size = 11)
      ggsave(file.path(root, 'figures', 'diagnostics', 'burden_forest.pdf'), g, width = 9, height = 5)
    }
  }

  # Diagnostic plots for primary and supporting models; no new inferential model.
  if (length(ph_objects)) {
    pdf(
      file.path(root, 'figures', 'diagnostics', 'ph_diagnostic_plots.pdf'),
      width = 9,
      height = 7,
      onefile = TRUE
    )
    tryCatch(
      {
        targets <- intersect(
          c(
            'Primary_test_M3',
            'Primary_test_M4',
            'Primary_test_M4_no_burden',
            'Clinical_history_M4',
            'Phase1_test_M4',
            'DAT_test_M5',
            'Cap18_test_M4',
            'Dynamic_test_MoCA',
            'Dynamic_clinical_MoCA'
          ),
          names(ph_objects)
        )
        for (nm in targets) {
          zp <- ph_objects[[nm]]
          for (j in seq_len(ncol(zp$y))) {
            tryCatch(
              {
                plot(zp, var = j)
                title(main = paste(nm, colnames(zp$y)[j], sep = ' | '))
              },
              error = function(e) message('Plot skipped: ', nm, ' | ', conditionMessage(e))
            )
          }
        }
      },
      finally = dev.off()
    )
    saveRDS(ph_objects, file.path(out, 'ph_objects.rds'))
  }
  message(
    'PH diagnostic models completed: ',
    length(ph_objects),
    ' / ',
    length(fits)
  )
  writeLines(
    capture.output(sessionInfo()),
    file.path(out, 'session_info.txt')
  )
  print(empty(qc), row.names = FALSE)
  print(empty(tests), row.names = FALSE)
  if (length(errs)) warning('Some fits or PH tests failed; see Fit_Errors sheet.')
  cat('\nDone: ', out, '\n', sep = '')

})

# PPMI Dementia: non-proportional hazards follow-up (post-diagnostic) --------------------
local({
  # PPMI Dementia: non-proportional hazards follow-up (post-diagnostic)
  options(stringsAsFactors = FALSE, error = NULL)

  # All generated files are written to the configured local output directory.
  root <- normalizePath(
    Sys.getenv('PPMI_OUTPUT_DIR', unset = file.path(getwd(), 'outputs')),
    mustWork = FALSE
  )
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(root, 'figures', 'diagnostics'), recursive = TRUE, showWarnings = FALSE)
  out <- file.path(root, 'cognitive_burden/time_varying')
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  pkgs <- c('survival', 'dplyr', 'ggplot2')
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) stop(
    'Missing R packages: ',
    paste(miss, collapse = ', '),
    '. Run Rscript install_packages.R from the repository root.'
  )
  library(survival)
  library(dplyr)
  library(ggplot2)
  r <- readRDS(file.path(root, 'cognitive_history', 'risk_intervals.rds')) %>%
    mutate(
      age5 = (baseline_age - 65) / 5,
      sex = factor(sex, levels = c(0, 1), labels = c('Female', 'Male')),
      edu = education - 16,
      phase = factor(phase),
      moca = current_moca - 26,
      dat01 = baseline_caudate / .1,
      test_b10 = test_burden * 10,
      clinical_b10 = clinical_burden * 10
    )
  primary <- readRDS(file.path(root, 'cognitive_burden/proportional_hazards', 'primary_risk_set.rds'))
  stopifnot(
    n_distinct(primary$PATNO) == 1168,
    sum(primary$event) == 73,
    nrow(primary) == 4772,
    all(primary$tstop > primary$tstart)
  )
  base <- c('age5', 'sex', 'edu', 'strata(phase)')
  fits <- list()
  co <- list()
  qc <- list()
  joint <- list()
  hrs <- list()
  counts <- list()
  errors <- list()
  comparisons <- list()

  # Explicit splitting at every event time: transformed covariates evaluated at the
  # actual risk-set event time, NOT at the original visit's endpoint.
  # This is equivalent to a time-transform for the Cox partial likelihood.
  expand_events <- function(z) {
    cuts <- sort(unique(z$tstop[z$event == 1]))
    a <- lapply(
      seq_len(nrow(z)),
      function(i) {
        s <- z$tstart[i]
        e <- z$tstop[i]
        ends <- c(cuts[cuts > s & cuts < e], e)
        d <- z[rep(i, length(ends)),, drop = FALSE]
        d$tstart <- c(s, head(ends, - 1))
        d$tstop <- ends
        d$event <- c(rep(0L, length(ends) - 1L), as.integer(z$event[i]))
        d
      }
    )
    d <- bind_rows(a)
    stopifnot(
      sum(d$event) == sum(z$event),
      abs(sum(d$tstop - d$tstart) - sum(z$tstop - z$tstart)) < 1e-6
    )
    d
  }

  # Report cluster-robust Wald tests; LR/AIC are descriptive model-based comparisons.
  wald <- function(f, terms) {
    b <- coef(f)[terms]
    V <- vcov(f)[terms, terms, drop = FALSE]
    if (
      any(!is.finite(b)) || any(!is.finite(V)) || qr(V)$rank < length(b)
    ) return(c(chisq = NA, df = length(b), p = NA))
    x <- as.numeric(crossprod(b, solve(V, b)))
    c(
      chisq = x,
      df = length(b),
      p = pchisq(x, length(b), lower.tail = FALSE)
    )
  }
  fit <- function(z, nm, terms) {
    message('Fitting ', nm, ' | events=', sum(z$event))
    warns <- character()
    f <- as.formula(paste('Surv(tstart,tstop,event) ~', paste(terms, collapse = ' + ')))
    m <- tryCatch(
      withCallingHandlers(
        coxph(
          f,
          data = z,
          cluster = PATNO,
          robust = TRUE,
          ties = 'efron',
          na.action = na.fail,
          x = TRUE,
          y = TRUE,
          model = TRUE
        ),
        warning = function(w) {
          warns <<- c(warns, conditionMessage(w))
          invokeRestart('muffleWarning')
        }
      ),
      error = function(e) e
    )
    if (inherits(m, 'error')) {
      errors[[nm]] <<- data.frame(model = nm, message = conditionMessage(m))
      return(NULL)
    }
    fits[[nm]] <<- m
    b <- coef(m)
    se <- sqrt(diag(vcov(m)))
    co[[nm]] <<- data.frame(
      model = nm,
      term = names(b),
      beta = unname(b),
      robust_se = unname(se),
      p = unname(2 * pnorm(- abs(b / se)))
    )
    qc[[nm]] <<- data.frame(
      model = nm,
      patients = n_distinct(z$PATNO),
      intervals = nrow(z),
      events = sum(z$event),
      parameters = length(b),
      loglik = m$loglik[2],
      AIC = AIC(m),
      finite = all(is.finite(b) & is.finite(se)),
      warnings = paste(warns, collapse = ' | ')
    )
    m
  }
  record_wald <- function(m, nm, label, terms) {
    if (is.null(m)) return(invisible(NULL))
    w <- wald(m, terms)
    joint[[paste(nm, label)]] <<- data.frame(
      model = nm,
      test = label,
      chisq = w[1],
      df = w[2],
      p = w[3],
      row.names = NULL
    )
  }
  compare <- function(a, b, nm) {
    if (is.null(a) || is.null(b)) return(invisible(NULL))
    stopifnot(identical(a$y, b$y))
    k <- length(coef(b)) - length(coef(a))
    lr <- 2 * (b$loglik[2] - a$loglik[2])
    comparisons[[nm]] <<- data.frame(
      comparison = nm,
      LR = lr,
      df = k,
      p_model_based = pchisq(max(0, lr), k, lower.tail = FALSE),
      delta_AIC = AIC(b) - AIC(a)
    )
  }
  run <- function(z, label, ex = 'test', extra = character(), vary = TRUE) {
    cur <- paste0(ex, '_current')
    bur <- paste0(ex, '_b10')
    vars <- c(cur, bur, 'moca')
    z <- z[complete.cases(
      z[, c(
        'PATNO',
        'tstart',
        'tstop',
        'event',
        'age5',
        'sex',
        'edu',
        'phase',
        vars,
        extra
      )]
    ),] %>%
      arrange(PATNO, tstart)
    counts[[label]] <<- data.frame(
      sample = label,
      patients = n_distinct(z$PATNO),
      events = sum(z$event),
      before7 = sum(z$event == 1 & z$tstop <= 7),
      after7 = sum(z$event == 1 & z$tstop > 7),
      min_event = min(z$tstop[z$event == 1]),
      max_event = max(z$tstop[z$event == 1])
    )
    b <- if (n_distinct(z$phase) == 1) setdiff(base, 'strata(phase)') else base
    const <- fit(z, paste0(label, '_PH'), c(b, vars, extra))
    if (!vary) {
      record_wald(const, paste0(label, '_PH'), 'burden', bur)
      return(invisible(NULL))
    }
    d <- expand_events(z)

    # Verify event splitting preserves the original likelihood and coefficients.
    check <- fit(d, paste0(label, '_split_check'), c(b, vars, extra))
    if (
      is.null(const) || is.null(check) || max(abs(coef(const) - coef(check))) > 1e-5 || abs(const$loglik[2] -
        check$loglik[2]) > 1e-5
      ) stop('Event-grid verification failed: ', label)
    for (shape in c('logtime', 'piecewise7')) {
      transform <- if (shape == 'logtime') function(t) log(t / 7) else function(t) as.numeric(t >
        7)

      # The first value of tstop is strictly positive in these intervals.
      for (v in vars) d[[paste0(v, '_tv')]] <- d[[v]] * transform(d$tstop)
      tv <- paste0(vars, '_tv')
      nm <- paste(label, shape, sep = '_')
      full <- fit(d, nm, c(b, vars, extra, tv))
      reduced <- fit(
        d,
        paste0(nm, '_no_burden'),
        c(b, cur, 'moca', extra, paste0(c(cur, 'moca'), '_tv'))
      )
      if (is.null(full)) next
      record_wald(full, nm, 'burden overall (2 df)', c(bur, paste0(bur, '_tv')))
      record_wald(full, nm, 'burden time interaction', paste0(bur, '_tv'))
      record_wald(full, nm, 'all time interactions', tv)
      compare(reduced, full, paste0(nm, '_incremental_burden'))
      compare(check, full, paste0(nm, '_vs_PH'))
      for (v in vars) {
        tt <- if (shape == 'logtime') seq(3, 12, by = .25) else c(3, 5, 7, 7.0001, 10, 12)
        tt <- tt[tt >= min(z$tstop[z$event == 1]) & tt <= max(z$tstop[z$event == 1])]
        bb <- coef(full)[c(v, paste0(v, '_tv'))]
        V <- vcov(full)[names(bb), names(bb), drop = FALSE]
        L <- cbind(1, transform(tt))
        est <- as.vector(L %*% bb)
        se <- sqrt(pmax(0, rowSums((L %*% V) * L)))
        hrs[[paste(nm, v)]] <<- data.frame(
          model = nm,
          term = v,
          year = tt,
          HR = exp(est),
          lower = exp(est - 1.96 * se),
          upper = exp(est + 1.96 * se),
          p = 2 * pnorm(- abs(est / se))
        )
      }
    }
    invisible(NULL)
  }
  run(primary, 'Primary_test')
  run(filter(r, phase == '1'), 'Phase1_test')
  run(r, 'DAT_test', extra = 'dat01')
  run(r, 'Clinical_history', ex = 'clinical', vary = FALSE)
  cap <- r %>%
    mutate(
      expiry = tstart + (548 - test_cap_age_days) / 365.25,
      original_stop = tstop,
      tstop = pmin(tstop, expiry),
      event = if_else(
        !is.na(tstop) & tstop >= original_stop - 1e-10,
        as.integer(event),
        0L
      ),
      test_current = test_cap_current,
      test_b10 = 10 * test_cap_burden
    ) %>%
    filter(!is.na(tstop), tstop > tstart + 1e-10)
  run(cap, 'Cap18_test')

  # Dynamic phenotypes: secondary piecewise model with time-varying group and MoCA.
  for (ex in c('test', 'clinical')) {
    state <- paste0(ex, '_current')
    dur <- paste0(ex, '_consecutive_days')
    dyn <- paste0(ex, '_dynamic')
    z <- r
    cut <- z$tstart + (365.25 - z[[dur]]) / 365.25
    idx <- which(
      z[[state]] == 1 & z[[dur]] < 365.25 & cut > z$tstart + 1e-10 & cut < z$tstop - 1e-10
    )
    if (length(idx)) {
      a <- z[idx,]
      b <- a
      a$tstop <- cut[idx]
      a$event <- 0L
      b$tstart <- cut[idx]
      b[[dyn]] <- 'Persistent MCI'
      z <- bind_rows(z[- idx,, drop = FALSE], a, b)
    }
    z <- z[complete.cases(z[, c(dyn, 'moca', 'age5', 'sex', 'edu', 'phase')]),]
    for (
      pair in list(
        c('reverted', 'Reverted CN'),
        c('recent', 'Recent MCI'),
        c('persistent', 'Persistent MCI')
      )
    ) z[[pair[1]]] <- as.numeric(z[[dyn]] == pair[2])
    vv <- c('reverted', 'recent', 'persistent', 'moca')
    d <- expand_events(z)
    for (v in vv) d[[paste0(v, '_tv')]] <- d[[v]] * as.numeric(d$tstop > 7)
    nm <- paste0('Dynamic_', ex, '_piecewise7')
    m <- fit(d, nm, c(base, vv, paste0(vv, '_tv')))
    if (!is.null(m)) {
      record_wald(m, nm, 'phenotype time interactions', paste0(vv[1 : 3], '_tv'))
      for (v in vv[1 : 3]) {
        bb <- coef(m)[c(v, paste0(v, '_tv'))]
        V <- vcov(m)[names(bb), names(bb), drop = FALSE]
        L <- rbind(c(1, 0), c(1, 1))
        est <- as.vector(L %*% bb)
        se <- sqrt(pmax(0, rowSums((L %*% V) * L)))
        hrs[[paste(nm, v)]] <- data.frame(
          model = nm,
          term = v,
          year = c(7, 7.0001),
          HR = exp(est),
          lower = exp(est - 1.96 * se),
          upper = exp(est + 1.96 * se),
          p = 2 * pnorm(- abs(est / se))
        )
      }
    }
  }
  empty <- function(x) if (length(x)) bind_rows(x) else data.frame(message = 'None')
  h <- empty(hrs)
  saveRDS(
    list(
      Model_QC = empty(qc),
      Coefficients = empty(co),
      Robust_Wald = empty(joint),
      Nested_LR = empty(comparisons),
      Time_Specific_HR = h,
      Event_Coverage = empty(counts),
      Fit_Errors = empty(errors)
    ),
    file.path(out, 'burden_time_varying_results.rds')
  )
  saveRDS(fits, file.path(out, 'models.rds'))
  if ('model' %in% names(h)) {
    g <- h %>%
      filter(model == 'Primary_test_logtime') %>%
      ggplot(aes(year, HR)) +
      geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .18) +
      geom_line() +
      geom_hline(yintercept = 1, linetype = 2) +
      scale_y_log10() +
      facet_wrap(~term, scales = 'free_y') +
      labs(x = 'Years from baseline', y = 'Hazard ratio (pointwise 95% CI)') +
      theme_bw()
    ggsave(
      file.path(root, 'figures', 'diagnostics', 'time_varying_hr.pdf'),
      g,
      width = 10,
      height = 4.5
    )
  }
  writeLines(
    capture.output(sessionInfo()),
    file.path(out, 'session_info.txt')
  )
  print(empty(joint))
  message('Done: ', out)

})

# PPMI: exploratory parsimonious non-PH models; complementary to the full time-varying model --------------------
local({
  # PPMI: exploratory parsimonious non-PH models; complementary to the full time-varying model
  options(stringsAsFactors = FALSE, error = NULL)

  # All generated files are written to the configured local output directory.
  root <- normalizePath(
    Sys.getenv('PPMI_OUTPUT_DIR', unset = file.path(getwd(), 'outputs')),
    mustWork = FALSE
  )
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(root, 'figures', 'diagnostics'), recursive = TRUE, showWarnings = FALSE)
  out <- file.path(root, 'cognitive_burden/parsimonious')
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  pkgs <- c('survival', 'dplyr')
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop(
    'Missing R packages: ',
    paste(missing, collapse = ', '),
    '. Run Rscript install_packages.R from the repository root.'
  )
  library(survival)
  library(dplyr)
  z <- readRDS(file.path(root, 'cognitive_burden/proportional_hazards', 'primary_risk_set.rds'))
  stopifnot(
    n_distinct(z$PATNO) == 1168,
    nrow(z) == 4772,
    sum(z$event) == 73,
    all(z$tstop > z$tstart)
  )
  vars <- c(
    'age5',
    'sex',
    'edu',
    'phase',
    'test_current',
    'test_b10',
    'moca',
    'PATNO',
    'tstart',
    'tstop',
    'event'
  )
  stopifnot(all(vars %in% names(z)), all(complete.cases(z[, vars])))

  # Split at all event times; evaluate time interaction at each actual event time.
  cuts <- sort(unique(z$tstop[z$event == 1]))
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
    sum(d$event) == 73,
    abs(sum(d$tstop - d$tstart) - sum(z$tstop - z$tstart)) < 1e-6
  )
  for (v in c('test_current', 'test_b10', 'moca')) d[[paste0(v, '_tv')]] <- d[[v]] * log(d$tstop /
    7)
  base <- c('age5', 'sex', 'edu', 'strata(phase)', 'test_current', 'moca')
  forms <- list(
    PH = c(base, 'test_b10'),
    nuisance_only = c(base, 'test_current_tv', 'moca_tv'),
    burden_constant = c(base, 'test_current_tv', 'moca_tv', 'test_b10'),
    burden_varying = c(base, 'test_current_tv', 'moca_tv', 'test_b10', 'test_b10_tv')
  )
  fits <- list()
  qc <- list()
  co <- list()
  warn <- list()
  for (nm in names(forms)) {
    message('Fitting ', nm)
    w <- character()
    f <- as.formula(
      paste(
        'Surv(tstart,tstop,event) ~',
        paste(forms[[nm]], collapse = ' + ')
      )
    )
    m <- withCallingHandlers(
      coxph(
        f,
        data = d,
        cluster = PATNO,
        robust = TRUE,
        ties = 'efron',
        na.action = na.fail,
        x = TRUE,
        y = TRUE,
        model = TRUE
      ),
      warning = function(e) {
        w <<- c(w, conditionMessage(e))
        invokeRestart('muffleWarning')
      }
    )
    b <- coef(m)
    se <- sqrt(diag(vcov(m)))
    stopifnot(all(is.finite(b)), all(is.finite(se)))
    fits[[nm]] <- m
    qc[[nm]] <- data.frame(
      model = nm,
      patients = n_distinct(d$PATNO),
      events = sum(d$event),
      intervals = nrow(d),
      loglik = m$loglik[2],
      AIC = AIC(m),
      warnings = paste(w, collapse = ' | ')
    )
    co[[nm]] <- data.frame(
      model = nm,
      term = names(b),
      beta = unname(b),
      robust_se = unname(se),
      HR = exp(unname(b)),
      lower = exp(unname(b - 1.96 * se)),
      upper = exp(unname(b + 1.96 * se)),
      p = unname(2 * pnorm(- abs(b / se)))
    )
  }
  stopifnot(
    abs(fits$PH$loglik[2] - (- 347.380687)) < 1e-4,
    abs(fits$burden_varying$loglik[2] - (- 341.267392)) < 1e-4
  )
  compare <- function(a, b) {
    x <- fits[[a]]
    y <- fits[[b]]
    stopifnot(identical(x$y, y$y))
    k <- length(coef(y)) - length(coef(x))
    lr <- 2 * (y$loglik[2] - x$loglik[2])
    data.frame(
      reduced = a,
      full = b,
      LR = lr,
      df = k,
      p_model_based = pchisq(max(lr, 0), k, lower.tail = FALSE),
      delta_AIC = AIC(y) - AIC(x)
    )
  }
  comparisons <- bind_rows(
    compare('nuisance_only', 'burden_constant'),
    compare('burden_constant', 'burden_varying'),
    compare('nuisance_only', 'burden_varying'),
    compare('PH', 'burden_constant')
  )

  # Robust joint tests: distinguish association from time interaction.
  wald <- function(nm, terms, label) {
    m <- fits[[nm]]
    b <- coef(m)[terms]
    V <- vcov(m)[terms, terms, drop = FALSE]
    s <- as.numeric(crossprod(b, solve(V, b)))
    data.frame(
      model = nm,
      test = label,
      chisq = s,
      df = length(b),
      p = pchisq(s, length(b), lower.tail = FALSE)
    )
  }
  joint <- bind_rows(
    wald('burden_constant', 'test_b10', 'constant burden'),
    wald('burden_varying', c('test_b10', 'test_b10_tv'), 'overall burden'),
    wald('burden_varying', 'test_b10_tv', 'burden time interaction'),
    wald(
      'burden_constant',
      c('test_current_tv', 'moca_tv'),
      'nuisance time interactions'
    )
  )

  # Verify event counts and support across fixed follow-up windows.
  coverage <- data.frame(
    period = c('0-5', '5-10', '10+'),
    events = c(
      sum(z$event == 1 & z$tstop <= 5),
      sum(z$event == 1 & z$tstop > 5 & z$tstop <= 10),
      sum(z$event == 1 & z$tstop > 10)
    )
  )
  saveRDS(
    list(
      Model_QC = bind_rows(qc),
      Coefficients = bind_rows(co),
      Robust_Wald = joint,
      Nested_LR = comparisons,
      Event_Coverage = coverage
    ),
    file.path(out, 'burden_parsimonious_results.rds')
  )
  saveRDS(fits, file.path(out, 'models.rds'))
  writeLines(
    capture.output(sessionInfo()),
    file.path(out, 'session_info.txt')
  )
  print(joint)
  print(comparisons)

})

# Landmark analysis (exploratory) --------------------
local({
  # Landmark analysis (exploratory)
  # Fixed snapshots at years 3 and 5; no covariates updated after landmark.
  options(stringsAsFactors = FALSE, error = NULL)

  # All generated files are written to the configured local output directory.
  root <- normalizePath(
    Sys.getenv('PPMI_OUTPUT_DIR', unset = file.path(getwd(), 'outputs')),
    mustWork = FALSE
  )
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(root, 'figures', 'diagnostics'), recursive = TRUE, showWarnings = FALSE)
  out <- file.path(root, 'cognitive_burden/landmark')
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
  r <- readRDS(file.path(root, 'cognitive_history', 'risk_intervals.rds')) %>%
    arrange(PATNO, tstart)
  req <- c(
    'PATNO',
    'tstart',
    'tstop',
    'event',
    'baseline_age',
    'sex',
    'education',
    'phase',
    'test_burden',
    'test_current',
    'test_observed_days',
    'test_mci_days',
    'test_age_days',
    'current_moca',
    'moca_age_days',
    'clinical_current',
    'clinical_observed_days',
    'clinical_mci_days',
    'clinical_age_days'
  )
  stopifnot(
    all(req %in% names(r)),
    all(r$tstop > r$tstart),
    sum(r$event) == 82,
    n_distinct(r$PATNO) == 1310
  )
  endpoints <- r %>%
    group_by(PATNO) %>%
    summarise(end_time = last(tstop), pdd = last(event), .groups = 'drop')
  stopifnot(
    all(
      r %>%
        group_by(PATNO) %>%
        summarise(
          ok = sum(event) <= 1 && all(event == 0 | row_number() == n()),
          .groups = 'drop'
        ) %>%
        pull(ok)
      )
    )
  qc <- list()
  coeff <- list()
  lr <- list()
  ph <- list()
  errors <- list()
  coverage <- list()
  snapshots <- list()
  fits <- list()
  byphase <- list()
  for (L in c(3, 5)) {

    # A participant must be under cognitive observation and event-free just after L.
    # A diagnosis at L is excluded; no assessment after L enters the predictors.
    z0 <- r %>%
      filter(tstart <= L, tstop > L) %>%
      left_join(endpoints, by = 'PATNO')
    stopifnot(!anyDuplicated(z0$PATNO), all(z0$end_time > L))
    z0 <- z0 %>%
      mutate(
        landmark = L,
        elapsed_days = (L - tstart) * 365.25,
      age5 = (baseline_age + L) / 5,
      edu = education,
      moca = current_moca,
      sex = factor(sex),
      phase = factor(phase),
      test_age_L = test_age_days + elapsed_days,
      moca_age_L = moca_age_days + elapsed_days,
      clinical_age_L = clinical_age_days + elapsed_days,

      # Extend the last known state up to L, not beyond it; explicit LOCF assumption.
      test_burden_L = ifelse(
        test_observed_days + elapsed_days > 0,
        (test_mci_days + elapsed_days * test_current) / (test_observed_days + elapsed_days),
        NA_real_
      ),
      clinical_burden_L = ifelse(
        clinical_observed_days + elapsed_days > 0,
        (clinical_mci_days + elapsed_days * clinical_current) / (clinical_observed_days +
          elapsed_days),
          NA_real_
        )
      )
    stopifnot(
      all(
        is.na(z0$test_burden_L) | z0$test_burden_L >= - 1e-8 & z0$test_burden_L <= 1 + 1e-8
      )
    )
    snapshots[[as.character(L)]] <- z0
    for (spec in c('test_full', 'test_3yr', 'test_fresh18', 'clinical_full')) {
      key <- paste0('L', L, '_', spec)
      isclin <- spec == 'clinical_full'
      horizon <- if (spec == 'test_3yr') 3 else Inf
      z <- z0 %>%
        mutate(
          current = if (isclin) clinical_current else test_current,
        burden10 = 10 * (if (isclin) clinical_burden_L else test_burden_L),
        time = pmin(end_time - L, horizon),
        event_L = as.integer(pdd == 1 & end_time - L <= horizon)
      )
      before <- nrow(z)
      before_ev <- sum(z$event_L)
      z <- z[complete.cases(
        z[, c(
          'age5',
          'sex',
          'edu',
          'phase',
          'current',
          'burden10',
          'moca',
          'time',
          'event_L'
        )]
      ),]
      if (spec == 'test_fresh18') z <- z %>%
        filter(test_age_L <= 548, moca_age_L <= 548)
      z <- droplevels(z)
      coverage[[key]] <- data.frame(
        analysis = key,
        landmark = L,
        horizon = if (is.finite(horizon)) horizon else NA_real_,
        at_risk = before,
        events_before_filter = before_ev,
        patients = nrow(z),
        events = sum(z$event_L),
        person_years = sum(z$time),
        excluded = before - nrow(z),
        excluded_events = before_ev - sum(z$event_L),
        median_test_age_days = if (nrow(z)) median(z$test_age_L, na.rm = TRUE) else NA_real_
      )
      byphase[[key]] <- z %>%
        group_by(phase) %>%
        summarise(
          patients = n(),
          events = sum(event_L),
          person_years = sum(time),
          .groups = 'drop'
        ) %>%
        mutate(analysis = key, .before = 1)
      if (
        sum(z$event_L) < 15 || n_distinct(z$current) < 2 || sd(z$burden10) == 0
      ) {
        errors[[key]] <- data.frame(
          analysis = key,
          model = 'all',
          message = 'Insufficient events or predictor variation'
        )
        next
      }

      # Same complete-case risk set for all nested models.
      forms <- list(
        M1 = Surv(time, event_L) ~age5 + sex + edu + strata(phase),
        M2 = Surv(time, event_L) ~age5 + sex + edu + current + moca + strata(phase),
        M3 = Surv(time, event_L) ~age5 + sex + edu + current + moca + burden10 + strata(phase)
      )
      ff <- list()
      for (nm in names(forms)) {
        warn <- character()
        fit <- tryCatch(
          withCallingHandlers(
            coxph(
              forms[[nm]],
              data = z,
              ties = 'efron',
              x = TRUE,
              y = TRUE,
              model = TRUE,
              na.action = na.fail
            ),
            warning = function(w) {
              warn <<- c(warn, conditionMessage(w))
              invokeRestart('muffleWarning')
            }
          ),
          error = function(e) e
        )
        if (inherits(fit, 'error')) {
          errors[[paste(key, nm)]] <- data.frame(analysis = key, model = nm, message = conditionMessage(fit))
          next
        }
        ff[[nm]] <- fit
        fits[[paste(key, nm, sep = '_')]] <- fit
        b <- coef(fit)
        se <- sqrt(diag(vcov(fit)))
        ss <- summary(fit)
        coeff[[paste(key, nm)]] <- data.frame(
          analysis = key,
          model = nm,
          term = names(b),
          beta = unname(b),
          se = unname(se),
          HR = exp(unname(b)),
          lower = exp(unname(b - 1.96 * se)),
          upper = exp(unname(b + 1.96 * se)),
          p = 2 * pnorm(- abs(unname(b / se)))
        )
        qc[[paste(key, nm)]] <- data.frame(
          analysis = key,
          model = nm,
          patients = fit$n,
          events = fit$nevent,
          parameters = sum(!is.na(b)),
          loglik = as.numeric(logLik(fit)),
          AIC = AIC(fit),
          apparent_C = unname(ss$concordance[1]),
          warnings = paste(warn, collapse = '; ')
        )
        zp <- tryCatch(cox.zph(fit), error = function(e) e)
        if (inherits(zp, 'error')) errors[[paste(key, nm, 'PH')]] <- data.frame(analysis = key, model = nm, message = conditionMessage(zp)) else ph[[paste(key, nm)]] <- data.frame(
          analysis = key,
          model = nm,
          term = rownames(zp$table),
          as.data.frame(zp$table),
          row.names = NULL
        )
      }
      if (all(c('M2', 'M3') %in% names(ff))) {
        a <- ff$M2
        b <- ff$M3
        stat <- 2 * (as.numeric(logLik(b)) - as.numeric(logLik(a)))
        df <- attr(logLik(b), 'df') - attr(logLik(a), 'df')
        lr[[key]] <- data.frame(
          analysis = key,
          reduced = 'M2',
          full = 'M3',
          LR = stat,
          df = df,
          p = if (df > 0) pchisq(stat, df, lower.tail = FALSE) else NA_real_,
          delta_AIC = AIC(b) - AIC(a),
          delta_apparent_C = unname(summary(b)$concordance[1] - summary(a)$concordance[1])
        )
      }
      cat(
        key,
        ': N=',
        nrow(z),
        ' events=',
        sum(z$event_L),
        '\n',
        sep = ''
      )
    }
  }
  err <- bind_rows(errors)
  if (!nrow(err)) err <- data.frame(analysis = character(), model = character(), message = character())
  results <- list(
    Coverage = bind_rows(coverage),
    By_Phase = bind_rows(byphase),
    Model_QC = bind_rows(qc),
    Coefficients = bind_rows(coeff),
    Nested_LR = bind_rows(lr),
    PH_Tests = bind_rows(ph),
    Fit_Errors = err
  )
  saveRDS(results, file.path(out, 'burden_landmark_results.rds'))
  saveRDS(snapshots, file.path(out, 'landmark_snapshots.rds'))
  saveRDS(fits, file.path(out, 'landmark_models.rds'))
  writeLines(
    capture.output(sessionInfo()),
    file.path(out, 'session_info.txt')
  )
  print(results$Coverage)
  print(results$Coefficients %>%
    filter(term == 'burden10'))
  print(results$Nested_LR)
  cat(
    '\nDone: ',
    out,
    '\nExploratory landmark analysis; no validation or competing-risk correction yet.\n',
    sep = ''
  )

})
