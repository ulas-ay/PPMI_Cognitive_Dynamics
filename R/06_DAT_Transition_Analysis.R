# PPMI cognitive transitions and dementia
# 06 DAT Transition Analysis
# Run from the repository root using Rscript.

# Exploratory transition-specific associations of baseline DAT with clinical cognitive states --------------------
local({
  # Exploratory transition-specific associations of baseline DAT with clinical cognitive states
  options(stringsAsFactors = FALSE, error = NULL)

  # All generated files are written to the configured local output directory.
  root <- normalizePath(
    Sys.getenv('PPMI_OUTPUT_DIR', unset = file.path(getwd(), 'outputs')),
    mustWork = FALSE
  )
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  out <- file.path(root, 'dat_transitions')
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  pkgs <- c('msm', 'dplyr')
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) stop(
    'Missing R packages: ',
    paste(miss, collapse = ', '),
    '. Run Rscript install_packages.R from the repository root.'
  )
  library(msm)
  library(dplyr)
  m <- readRDS(file.path(root, 'data_preparation', 'master_longitudinal.rds'))
  p <- readRDS(file.path(root, 'data_preparation', 'patient_level.rds'))
  v <- m %>%
    filter(
      included,
      eligible_visit,
      !is.na(visit_month),
      visit_month >= entry_month,
      is.na(first_dementia_month) | visit_month <= first_dementia_month,
      clinical_state %in% 1 : 3
    ) %>%
    distinct(PATNO, visit_month, clinical_state) %>%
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
    mutate(
      time = as.numeric(visit_month - baseline_month) / 365.25,
      state = as.integer(clinical_state),
      age5 = (baseline_age - 65) / 5,
      edu = education - 16,
      sex = factor(sex),
      phase = factor(phase),
      caudate01 = baseline_caudate / 0.1,
      putamen01 = baseline_putamen / 0.1
    ) %>%
    arrange(PATNO, time)
  stopifnot(
    !anyDuplicated(v[c('PATNO', 'time')]),
    n_distinct(v$PATNO) == 1310,
    sum(v$state == 3) == 82
  )

  # Identical complete-case cohort for both regional DAT models and demographic comparator.
  vars <- c('age5', 'edu', 'sex', 'phase', 'caudate01', 'putamen01')
  z <- v[complete.cases(v[, vars]),]
  stopifnot(
    all(
      z %>%
        group_by(PATNO) %>%
        summarise(
          ok = n() >= 2 && all(diff(time) > 0) && first(state) != 3 && all(state != 3 | row_number() ==
          n()),
          .groups = 'drop'
        ) %>%
        pull(ok)
      )
    )

  # Scaling changes units only; the cohort, endpoint and transition graph are unchanged.
  Q <- rbind(c(0, .163, 0), c(.492, 0, .068), c(0, 0, 0))
  edge <- cbind(c(1, 2, 2), c(2, 1, 3))
  tr <- c('CN -> MCI', 'MCI -> CN', 'MCI -> PDD')
  qc <- list()
  hazards <- list()
  lr <- list()
  errors <- list()
  fits <- list()
  coverage <- list()
  obs <- list()
  attempts <- list()
  scales <- list()
  empty <- function(x) if (nrow(x)) x else data.frame(message = 'No rows')
  record_error <- function(key, msg) {
    errors[[length(errors) + 1L]] <<- data.frame(model = key, message = msg)
  }

  # Export checkpoints after each cohort; failed fits never generate inferential results.
  checkpoint <- function() {
    h <- bind_rows(hazards)
    l <- bind_rows(lr)
    if (nrow(h)) {
      h$p_Holm_DAT <- NA_real_
      for (cc in c('All', 'Phase1')) {
        idx <- which(h$cohort == cc & h$term %in% c('caudate_z', 'putamen_z'))
        if (length(idx)) h$p_Holm_DAT[idx] <- p.adjust(h$p[idx], method = 'holm', n = 6)
      }
    }
    if (nrow(l)) l <- l %>%
      group_by(cohort) %>%
      mutate(p_Holm = p.adjust(p, 'holm', n = 2)) %>%
      ungroup()
    res <- list(
      Coverage = empty(bind_rows(coverage)),
      Observed_Transitions = empty(bind_rows(obs)),
      Scaling = empty(bind_rows(scales)),
      Model_QC = empty(bind_rows(qc)),
      Transition_HR = empty(h),
      DAT_Global_LR = empty(l),
      Optimization_Log = empty(bind_rows(attempts)),
      Fit_Errors = empty(bind_rows(errors))
    )
    saveRDS(res, file.path(out, 'dat_transition_results.rds'))
    saveRDS(fits, file.path(out, 'dat_models.rds'))
    invisible(res)
  }

  # Obtain warm-start rates and log-HR coefficients from previous nested model.
  seed_from <- function(f, terms) {
    q <- Q
    ci <- setNames(lapply(terms, function(x) rep(0, 3)), terms)
    if (!is.null(f)) {
      a <- tryCatch(
        as.matrix(qmatrix.msm(f, covariates = 'mean', ci = 'none')),
        error = function(e) NULL
      )
      if (
        !is.null(a) && all(is.finite(a[edge])) && all(a[edge] > 0)
      ) q[edge] <- a[edge]

      # hazard.msm is used only when the previous fit has usable uncertainty estimates.
      hh <- tryCatch(hazard.msm(f), error = function(e) NULL)
      if (!is.null(hh)) for (nm in intersect(terms, names(hh))) {
        b <- as.matrix(hh[[nm]])
        if (nrow(b) == 3 && all(is.finite(b[, 1])) && all(b[, 1] > 0)) ci[[nm]] <- log(b[, 1])
      }
    }
    list(q = q, ci = ci)
  }
  fit_one <- function(d, key, terms, prev = NULL, baseline = NULL, cohort) {
    message('\nFitting ', key, ' (', length(terms), ' covariates)')
    seed <- seed_from(prev, terms)
    zero <- seed_from(baseline, terms)

    # Explicit likelihood normalization prevents huge first BFGS steps.
    # All covariates have already been centered, so center=FALSE is intentional.
    configs <- list(
      list(seed = seed, method = 'BFGS', scale = 1, fn = 1),
      list(seed = seed, method = 'BFGS', scale = .8, fn = 3),
      list(seed = zero, method = 'BFGS', scale = 1.2, fn = 1),
      list(seed = seed, method = 'Nelder-Mead', scale = 1, fn = 1)
    )
    cand <- list()
    for (i in seq_along(configs)) {
      cfg <- configs[[i]]
      ww <- character()
      q <- cfg$seed$q * cfg$scale
      args <- list(
        formula = state ~time,
        subject = d$PATNO,
        data = d,
        qmatrix = q,
        obstype = 1,
        center = FALSE,
        method = cfg$method,
        control = list(
          maxit = 12000,
          reltol = 1e-10,
          fnscale = max(1000, nrow(d)) * cfg$fn
        )
      )
      if (length(terms)) {
        args$covariates <- reformulate(terms)
        args$covinits <- cfg$seed$ci
      }
      f <- tryCatch(
        withCallingHandlers(
          do.call(msm, args),
          warning = function(w) {
            ww <<- c(ww, conditionMessage(w))
            invokeRestart('muffleWarning')
          }
        ),
        error = function(e) e
      )
      ok <- !inherits(f, 'error') && isTRUE(f$opt$convergence == 0) && is.finite(f$minus2loglik)
      se <- ok && isTRUE(f$foundse)
      attempts[[length(attempts) + 1L]] <<- data.frame(
        model = key,
        attempt = i,
        method = cfg$method,
        fnscale = args$control$fnscale,
        converged = ok,
        SE_available = se,
        minus2loglik = if (ok) f$minus2loglik else NA_real_,
        message = if (inherits(f, 'error')) conditionMessage(f) else paste(unique(ww), collapse = ' | ')
      )
      message('  attempt ', i, ': convergence=', ok, '; SE=', se)
      if (ok) cand[[length(cand) + 1L]] <- f

      # At least two attempts; stop if two valid solutions agree numerically.
      valid <- Filter(function(x) isTRUE(x$foundse), cand)
      if (
        length(valid) >= 2 && diff(
          range(vapply(valid, function(x) x$minus2loglik, numeric(1)))
        ) < .001
      ) break
    }
    if (!length(cand)) {
      record_error(key, 'No converged fit')
      return(NULL)
    }
    best <- cand[[which.min(vapply(cand, function(x) x$minus2loglik, numeric(1)))]]

    # A near-identical solution with valid Hessian can replace a numerically tied solution.
    valid <- Filter(
      function(x) isTRUE(x$foundse) && x$minus2loglik <= best$minus2loglik + .001,
      cand
    )
    if (length(valid)) best <- valid[[which.min(vapply(valid, function(x) x$minus2loglik, numeric(1)))]]
    good <- isTRUE(best$foundse)
    k <- 3 * (1 + length(terms))
    qc[[key]] <<- data.frame(
      model = key,
      cohort = cohort,
      N = n_distinct(d$PATNO),
      observations = nrow(d),
      PDD = sum(d$state == 3),
      parameters = k,
      minus2loglik = best$minus2loglik,
      AIC = best$minus2loglik + 2 * k,
      SE_available = good,
      converged_starts = length(cand)
    )
    fits[[key]] <<- best
    if (!good) record_error(key, 'Hessian/SE unavailable; no inferential output')
    best
  }
  for (cohort in c('All', 'Phase1')) {
    d <- if (cohort == 'All') droplevels(z) else droplevels(filter(z, phase == '1'))
    coverage[[cohort]] <- data.frame(
      cohort = cohort,
      N = n_distinct(d$PATNO),
      observations = nrow(d),
      PDD = sum(d$state == 3)
    )
    obs[[cohort]] <- d %>%
      group_by(PATNO) %>%
      mutate(from = lag(state)) %>%
      ungroup() %>%
      filter(!is.na(from)) %>%
      count(from, to = state) %>%
      mutate(cohort = cohort, .before = 1)
    stopifnot(n_distinct(d$PATNO) == if (cohort == 'All') 1257 else 586)
    stopifnot(sum(d$state == 3) == if (cohort == 'All') 76 else 70)

    # Patient-level SD (not visit-weighted). Center at the observation-level mean
    # so qmatrix.msm(covariates='mean') matches the warm-start reference exactly.
    d$sex_num <- as.numeric(as.character(d$sex))
    d$phase_num <- as.numeric(as.character(d$phase)) - 1
    stopifnot(all(d$sex_num %in% 0 : 1), all(d$phase_num %in% 0 : 1))
    raw <- c(
      age_z = 'age5',
      edu_z = 'edu',
      sex_c = 'sex_num',
      phase_c = 'phase_num',
      caudate_z = 'caudate01',
      putamen_z = 'putamen01'
    )
    scale_map <- numeric()
    for (nm in names(raw)) {
      a <- d[[raw[[nm]]]]
      patient_a <- a[!duplicated(d$PATNO)]
      ss <- if (nm %in% c('sex_c', 'phase_c')) 1 else sd(patient_a)
      if (!is.finite(ss) || ss <= 0) stop('Invalid scale: ', nm)
      mu <- mean(a)
      d[[nm]] <- (a - mu) / ss
      scale_map[nm] <- ss
      scales[[length(scales) + 1L]] <- data.frame(
        cohort = cohort,
        term = nm,
        source = raw[[nm]],
        center = mu,
        scale = ss
      )
    }

    # First reproduce the no-covariate model on the DAT complete-case cohort.
    null <- fit_one(d, paste0(cohort, '_Null'), character(), cohort = cohort)
    if (is.null(null)) {
      checkpoint()
      next
    }
    base <- if (cohort == 'All') c('age_z', 'sex_c', 'edu_z', 'phase_c') else c('age_z', 'sex_c', 'edu_z')
    prev <- null

    # Add demographic covariates one at a time; intermediate fits are diagnostic only.
    for (j in seq_along(base)) {
      nm <- if (j == length(base)) 'Base' else paste0('Stage', j)
      f <- fit_one(
        d,
        paste(cohort, nm, sep = '_'),
        base[seq_len(j)],
        prev = prev,
        baseline = null,
        cohort = cohort
      )
      if (!is.null(f)) prev <- f
    }
    a <- fits[[paste(cohort, 'Base', sep = '_')]]
    if (is.null(a)) {
      record_error(cohort, 'Full demographic model failed; no regional adjusted models')
      checkpoint()
      next
    }
    for (nm in c('Caudate', 'Putamen')) {
      target <- if (nm == 'Caudate') 'caudate_z' else 'putamen_z'
      key <- paste(cohort, nm, sep = '_')
      b <- fit_one(
        d,
        key,
        c(base, target),
        prev = a,
        baseline = null,
        cohort = cohort
      )
      if (is.null(b) || !isTRUE(b$foundse)) {
        checkpoint()
        next
      }
      hh <- tryCatch(hazard.msm(b), error = function(e) e)
      if (inherits(hh, 'error') || is.null(hh[[target]])) {
        record_error(key, 'Cannot extract DAT hazard table')
        checkpoint()
        next
      }
      h <- as.matrix(hh[[target]])
      if (nrow(h) != 3 || ncol(h) != 3) {
        record_error(key, 'Unexpected hazard table shape')
        checkpoint()
        next
      }
      HR <- h[, 1]
      lo <- pmin(h[, 2], h[, 3])
      hi <- pmax(h[, 2], h[, 3])
      se <- (log(hi) - log(lo)) / (2 * qnorm(.975))
      valid <- is.finite(HR) & is.finite(lo) & is.finite(hi) & is.finite(se) & HR > 0 & lo >
        0 & hi > 0 & se > 0 & lo <= HR & HR <= hi
      pp <- rep(NA_real_, 3)
      pp[valid] <- 2 * pnorm(- abs(log(HR[valid]) / se[valid]))

      # Convert standardized HR to original planned unit: +0.1 SBR.
      fac <- 1 / unname(scale_map[target])
      rn <- rownames(h)
      hazards[[key]] <- data.frame(
        model = key,
        cohort = cohort,
        term = target,
        transition = tr,
        msm_transition = if (is.null(rn)) tr else rn,
        HR_per_SD = ifelse(valid, HR, NA),
        lower_SD = ifelse(valid, lo, NA),
        upper_SD = ifelse(valid, hi, NA),
        HR = ifelse(valid, HR ^ fac, NA),
        lower = ifelse(valid, lo ^ fac, NA),
        upper = ifelse(valid, hi ^ fac, NA),
        p = pp,
        valid_CI = valid
      )
      if (isTRUE(a$foundse)) {
        stat <- a$minus2loglik - b$minus2loglik
        if (stat < - 0.001) record_error(key, 'Nested model likelihood worse than base; check optimization')
        lr[[key]] <- data.frame(
          cohort = cohort,
          region = nm,
          LR = stat,
          df = 3,
          p = if (stat >= - .001) pchisq(max(stat, 0), 3, lower.tail = FALSE) else NA_real_,
          delta_AIC = 6 - stat
        )
      }
      checkpoint()
    }
    checkpoint()
  }
  res <- checkpoint()
  writeLines(
    capture.output(sessionInfo()),
    file.path(out, 'session_info.txt')
  )
  print(res$Coverage)
  print(res$Model_QC)
  print(res$Transition_HR)
  print(res$DAT_Global_LR)
  cat(
    '\nDone. Exploratory associations only; death not modeled. HR refers to +0.1 SBR unless labelled per SD.\n'
  )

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
  dat <- function(s) read('dat_transitions', 'dat_transition_results.rds', s)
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

  # Figure 4. DAT transition-specific estimates, per 0.1 SBR, and global tests.
  d <- dat('Transition_HR') %>%
    mutate(
      region = ifelse(grepl('caudate', term, ignore.case = TRUE), 'Caudate', 'Putamen'),
      cohort = factor(
        cohort,
        levels = c('All', 'Phase1'),
        labels = c('Full cohort', 'Phase 1')
      ),
      transition = factor(
        transition,
        levels = rev(c('CN -> MCI', 'MCI -> CN', 'MCI -> PDD')),
        labels = rev(c('CN to MCI', 'MCI to CN', 'MCI to PDD'))
      )
    )
  stopifnot(nrow(d) == 12, all(d$valid_CI))
  p5a <- ggplot(d, aes(HR, transition, color = region, shape = region)) +
    geom_vline(xintercept = 1, linetype = 2, color = 'grey50', linewidth = .4) +
    geom_errorbar(
      aes(xmin = lower, xmax = upper),
      width = .15,
      orientation = 'y',
      position = position_dodge(width = .45),
      linewidth = .55
    ) + geom_point(position = position_dodge(width = .45), size = 2.2) +
    facet_wrap(~cohort) +
    scale_color_manual(values = c(Caudate = '#0072B2', Putamen = '#D55E00')) +
    labs(
      x = 'Transition HR per 0.1 DAT-SBR (95% CI)',
      y = NULL,
      title = 'Transition-specific associations',
      caption = sprintf(
        'Phase 1: putamen, MCI to CN, Holm P = %.3f',
        d$p_Holm_DAT[d$cohort == 'Phase 1' & d$region == 'Putamen' & d$transition == 'MCI to CN']
      )
    ) + theme(plot.caption = element_text(size = 8, hjust = 0))
  g <- dat('DAT_Global_LR') %>%
    mutate(
      cohort = factor(
        cohort,
        levels = c('All', 'Phase1'),
        labels = c('Full cohort', 'Phase 1')
      )
    )
  p5b <- ggplot(g, aes(LR, region, color = region)) +
    geom_point(size = 2.5) +
  geom_text(
    aes(label = sprintf('Holm P = %.3f', p_Holm)),
    hjust = - .12,
    size = 2.6,
    family = font,
    show.legend = FALSE
  ) +
  facet_wrap(~cohort) +
    scale_color_manual(values = c(Caudate = '#0072B2', Putamen = '#D55E00')) +
  scale_x_continuous(
    limits = c(0, max(g$LR) * 1.62),
    breaks = c(0, 5, 10, 15, 20),
    expand = expansion(mult = c(.02, 0))
  ) +
  labs(
    x = 'Likelihood ratio statistic (3 df)',
    y = NULL,
    title = 'Incremental model fit with DAT-SPECT'
  ) + theme(legend.position = 'none')
  savefig(
    (p5a / p5b) + plot_layout(heights = c(1.6, 1)) + plot_annotation(tag_levels = 'A'),
    'figure_4_dat_transitions',
    125
  )

  writeLines(capture.output(sessionInfo()), file.path(out, 'session_info_dat_transition_analysis.txt'))

})
