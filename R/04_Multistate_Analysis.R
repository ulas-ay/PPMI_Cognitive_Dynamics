# PPMI cognitive transitions and dementia
# 04 Multistate Analysis
# Run from the repository root using Rscript.

# PPMI Dementia | 04 - Panel-observed continuous-time Markov models --------------------
local({
  # PPMI Dementia | 04 - Panel-observed continuous-time Markov models
  options(stringsAsFactors = FALSE)

  # All generated files are written to the configured local output directory.
  root <- normalizePath(
    Sys.getenv('PPMI_OUTPUT_DIR', unset = file.path(getwd(), 'outputs')),
    mustWork = FALSE
  )
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(root, 'figures', 'diagnostics'), recursive = TRUE, showWarnings = FALSE)
  out <- file.path(root, 'multistate_analysis')
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  pkgs <- c('msm', 'dplyr', 'ggplot2')
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) stop(
    'Missing R packages: ',
    paste(miss, collapse = ', '),
    '. Run Rscript install_packages.R from the repository root.'
  )
  library(msm)
  library(dplyr)
  library(ggplot2)
  m <- readRDS(file.path(root, 'data_preparation', 'master_longitudinal.rds'))
  p <- readRDS(file.path(root, 'data_preparation', 'patient_level.rds'))

  # Only observed clinical states. First recorded dementia is absorbing by definition.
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
    left_join(p %>%
    select(PATNO, baseline_month, phase), by = 'PATNO') %>%
    mutate(
      time = as.numeric(visit_month - baseline_month) / 365.25,
      state = as.integer(clinical_state)
    ) %>%
    arrange(PATNO, time)
  stopifnot(
    !anyDuplicated(v[c('PATNO', 'time')]),
    n_distinct(v$PATNO) == 1310,
    sum(v$state == 3) == 82
  )
  qc <- v %>%
    group_by(PATNO) %>%
    summarise(
      ok = n() >= 2 && all(diff(time) > 0) && first(state) != 3 && sum(state == 3) <= 1 &&
      all(state != 3 | row_number() == n()),
      .groups = 'drop'
    )
  stopifnot(all(qc$ok))

  # Direct CN->PDD allowed in primary model; indirect-only model is sensitivity.
  Q <- rbind(c(0, .12, .005), c(.35, 0, .08), c(0, 0, 0))
  Qind <- Q
  Qind[1, 3] <- 0
  specs <- list(
    All_direct = list(data = v, Q = Q),
    Phase1_direct = list(data = filter(v, phase == 1), Q = Q),
    All_indirect = list(data = v, Q = Qind)
  )
  fits <- list()
  diaglist <- list()
  rates <- list()
  probs <- list()
  dwell <- list()
  obs <- list()
  errors <- list()
  labels <- c('CN', 'MCI', 'PDD')

  # Fit from several initial scales and retain best converged likelihood.
  for (nm in names(specs)) {
    z <- specs[[nm]]$data
    q <- specs[[nm]]$Q
    obs[[nm]] <- z %>%
      group_by(PATNO) %>%
      mutate(from = lag(state)) %>%
      ungroup() %>%
      filter(!is.na(from)) %>%
      count(from, to = state, name = 'n') %>%
      mutate(model = nm)
    candidates <- list()
    for (s in c(.5, 1, 2)) {
      f <- tryCatch(
        msm(
          state ~time,
          subject = PATNO,
          data = z,
          qmatrix = q * s,
          obstype = 1,
          method = 'BFGS',
          control = list(maxit = 20000, reltol = 1e-10)
        ),
        error = function(e) e
      )
      if (inherits(f, 'error')) {
        errors[[length(errors) + 1]] <- data.frame(model = nm, scale = s, message = conditionMessage(f))
        next
      }
      candidates[[length(candidates) + 1]] <- f
    }
    if (!length(candidates)) next
    converged <- vapply(
      candidates,
      function(f) isTRUE(f$opt$convergence == 0) && is.finite(f$minus2loglik),
      logical(1)
    )
    if (!any(converged)) {
      errors[[length(errors) + 1]] <- data.frame(model = nm, scale = NA_real_, message = 'No converged fit')
      next
    }
    candidates <- candidates[converged]
    f <- candidates[[which.min(vapply(candidates, function(a) a$minus2loglik, numeric(1)))]]
    fits[[nm]] <- f
    hess_ok <- isTRUE(f$foundse)
    diaglist[[nm]] <- data.frame(
      model = nm,
      patients = n_distinct(z$PATNO),
      observations = nrow(z),
      events = sum(z$state == 3),
      minus2loglik = f$minus2loglik,
      AIC = f$minus2loglik + 2 * sum(q > 0),
      convergence = f$opt$convergence,
      SE_available = hess_ok,
      converged_starts = length(candidates)
    )
    est <- qmatrix.msm(f, ci = 'none')

    # Export numeric matrices with rows/columns clearly labeled.
    tolong <- function(mat) {
      a <- expand.grid(from = labels, to = labels, stringsAsFactors = FALSE)
      a$estimate <- as.vector(as.matrix(mat))
      a
    }
    rr <- tolong(est)
    rr$lower <- rr$upper <- NA_real_
    if (hess_ok) {
      ci <- tryCatch(
        qmatrix.msm(f, ci = 'delta', sojourn = FALSE),
        error = function(e) NULL
      )
      if (is.list(ci) && all(c('L', 'U') %in% names(ci))) {
        rr$lower <- as.vector(ci$L)
        rr$upper <- as.vector(ci$U)
      }
    }
    rates[[nm]] <- rr %>%
      mutate(model = nm) %>%
      filter(from != to)
    dwell[[nm]] <- data.frame(
      model = nm,
      state = labels[1 : 2],
      mean_sojourn_years = - 1 / diag(as.matrix(est))[1 : 2]
    )
    for (t in c(1, 3, 5, 10)) {
      pp <- tolong(pmatrix.msm(f, t = t, ci = 'none'))
      pp$lower <- pp$upper <- NA_real_
      if (hess_ok) {
        set.seed(2026)
        ci <- tryCatch(
          pmatrix.msm(f, t = t, ci = 'normal', B = 1000),
          error = function(e) NULL
        )
        if (is.list(ci) && all(c('L', 'U') %in% names(ci))) {
          pp$lower <- as.vector(ci$L)
          pp$upper <- as.vector(ci$U)
        }
      }
      probs[[length(probs) + 1]] <- pp %>%
        mutate(model = nm, years = t)
    }
    saveRDS(f, file.path(out, paste0(nm, '.rds')))
  }
  if (!length(fits)) stop('No model converged. Inspect warnings in R console.')
  results <- list(
    Model_QC = bind_rows(diaglist),
    Observed_Transitions = bind_rows(obs),
    Transition_Intensities = bind_rows(rates),
    Transition_Probabilities = bind_rows(probs),
    Sojourn_Times = bind_rows(dwell),
    Fit_Errors = if (length(errors)) bind_rows(errors) else data.frame(message = 'None')
  )
  saveRDS(results, file.path(out, 'multistate_results.rds'))
  if ('All_direct' %in% names(fits)) {
    f <- fits[['All_direct']]
    plotdata <- bind_rows(
      lapply(
        seq(0, 10, by = .1),
        function(t) {
          a <- as.matrix(pmatrix.msm(f, t = t, ci = 'none'))
          data.frame(
            year = t,
            initial = rep(labels[1 : 2], each = 3),
            state = rep(labels, 2),
            probability = c(a[1,], a[2,])
          )
        }
      )
    )
    g <- ggplot(plotdata, aes(year, probability, colour = state)) +
      geom_line(linewidth = .9) +
      facet_wrap(~initial) +
      theme_classic() +
      labs(
        x = 'Years since starting cognitive state',
        y = 'Model-based state probability',
        colour = 'State'
      )
    ggsave(
      file.path(root, 'figures', 'diagnostics', 'state_probabilities.pdf'),
      g,
      width = 8,
      height = 4.5
    )
  }
  writeLines(
    capture.output(sessionInfo()),
    file.path(out, 'session_info.txt')
  )
  print(results$Model_QC)
  print(results$Transition_Intensities)
  print(
    results$Transition_Probabilities %>%
      filter(to == 'PDD', from != 'PDD')
    )
  cat(
    '\nDone. Death not modeled; probabilities are conditional on the fitted cognition-only process, not competing-risk cumulative incidence.\n'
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
  dir.create(file.path(root, 'figures', 'diagnostics'), recursive = TRUE, showWarnings = FALSE)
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
  audit <- function(s) read('data_preparation', 'data_audit.rds', s)
  ms <- function(s) read('multistate_analysis', 'multistate_results.rds', s)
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

  # FIGURE 1. Cohort and multistate model. Separate observed transitions from fitted intensities.
  f <- audit('Cohort_Flow')
  n <- function(x) f$N[match(x, f$exclusion)]
  stopifnot(sum(f$N) == 1650, n('Included') == 1310)

  # Flowchart: exclusions are a side branch, not a step in the retained cohort.
  flow <- data.frame(
    x = c(.8, 2.7, .8),
    y = c(3.5, 2.05, .60),
    label = c(
      sprintf('Source PD cohort\nn = %s', format(sum(f$N), big.mark = ',')),
      sprintf(
        'Excluded (n = %d)\nNo clinical assessment: %d\nDementia at first assessment: %d\nNo subsequent assessment: %d',
        sum(f$N) - n('Included'),
        n('No eligible clinical cognition'),
        n('Dementia at first clinical assessment'),
        n('No subsequent clinical month')
      ),
      sprintf(
        'Longitudinal cohort\nn = %s\n%d incident dementia events',
        format(n('Included'), big.mark = ','),
        audit('Summary')$value[match('Incident PDD candidates', audit('Summary')$metric)]
      )
    )
  )
  arrowhead <- grid::arrow(length = grid::unit(1.6, 'mm'), type = 'closed')
  p1a <- ggplot(flow, aes(x, y)) +
  geom_segment(
    x = .8,
    xend = .8,
    y = 3.15,
    yend = 1.15,
    inherit.aes = FALSE,
    arrow = arrowhead,
    linewidth = .45
  ) +
  geom_segment(
    x = .8,
    xend = 1.52,
    y = 2.05,
    yend = 2.05,
    inherit.aes = FALSE,
    arrow = arrowhead,
    linewidth = .45
  ) +
  geom_label(
    aes(label = label),
    size = 2.65,
    family = font,
    label.padding = grid::unit(1.4, 'mm'),
    fill = 'white',
    label.size = .3
  ) +
  coord_cartesian(xlim = c(- .1, 4.2), ylim = c(0, 4.1), clip = 'off') + theme_void(base_family = font) +
    labs(title = 'Cohort selection') +
    theme(
      plot.title = element_text(size = 9, face = 'bold'),
      plot.margin = margin(5, 6, 5, 6)
    )
  q <- ms('Transition_Intensities') %>%
    filter(model == 'All_indirect', estimate > 0) %>%
    mutate(transition = paste(from, 'to', to))
  qval <- function(a, b) {
    v <- q[q$from == a & q$to == b,]
    stopifnot(nrow(v) == 1)
    sprintf('%.3f\n(%.3f-%.3f)', v$estimate, v$lower, v$upper)
  }
  obs <- ms('Observed_Transitions') %>%
    filter(model == 'All_indirect')

  # Only allowed transitions are drawn; the 18 observed CN-to-PDD assessments
  # do not imply that the latent direct transition is identifiable.
  nodes <- data.frame(x = c(.6, 2.6, 4.6), y = 2, st = c('CN', 'MCI', 'PDD'))
  p1b <- ggplot() +
  geom_curve(
    aes(x = .95, y = 2.15, xend = 2.25, yend = 2.15),
    curvature = - .35,
    arrow = arrowhead,
    linewidth = .5
  ) +
  geom_curve(
    aes(x = 2.25, y = 1.85, xend = .95, yend = 1.85),
    curvature = - .35,
    arrow = arrowhead,
    linewidth = .5
  ) +
  geom_segment(
    aes(x = 2.95, y = 2, xend = 4.25, yend = 2),
    arrow = arrowhead,
    linewidth = .5
  ) +
  geom_label(
    data = nodes,
    aes(x, y, label = st, fill = st),
    size = 3.1,
    family = font,
    fontface = 'bold',
    color = 'white',
    label.padding = grid::unit(2, 'mm'),
    label.size = 0
  ) +
  annotate(
    'text',
    x = 1.6,
    y = 3.08,
    label = qval('CN', 'MCI'),
    family = font,
    size = 2.65
  ) +
  annotate(
    'text',
    x = 1.6,
    y = .95,
    label = qval('MCI', 'CN'),
    family = font,
    size = 2.65
  ) +
  annotate(
    'text',
    x = 3.6,
    y = 2.65,
    label = qval('MCI', 'PDD'),
    family = font,
    size = 2.65
  ) +
  scale_fill_manual(values = statecolors) +
    coord_cartesian(xlim = c(- .1, 5.3), ylim = c(.35, 3.65), clip = 'off') +
  theme_void(base_family = font) +
    theme(
      legend.position = 'none',
      plot.title = element_text(size = 9, face = 'bold'),
      plot.margin = margin(5, 6, 5, 6),
      plot.caption = element_text(size = 7.4, hjust = 0)
    ) +
  labs(
    title = 'Fitted transition intensities',
    caption = 'Annual intensities (95% CI).\nFirst dementia record treated as absorbing.'
  )
  pr <- ms('Transition_Probabilities') %>%
    filter(model == 'All_indirect', from %in% c('CN', 'MCI')) %>%
    mutate(
      from = factor(
        from,
        levels = c('CN', 'MCI'),
        labels = c('Starting in CN', 'Starting in MCI')
      ),
      to = factor(to, levels = c('CN', 'MCI', 'PDD'))
    )

  # At time zero, state occupancy is deterministic by definition.
  pr0 <- pr %>%
    distinct(from, to) %>%
    mutate(
      years = 0,
      estimate = as.numeric(
        (from == 'Starting in CN' & to == 'CN') | (from == 'Starting in MCI' & to == 'MCI')
      ),
      lower = estimate,
      upper = estimate,
      model = 'All_indirect'
    )
  pr <- bind_rows(pr, pr0) %>%
    arrange(from, to, years)
  p1c <- ggplot(pr, aes(years, estimate, color = to, shape = to, group = to)) +
    geom_line(linewidth = .55) +
    geom_errorbar(
      data = filter(pr, years > 0),
      aes(ymin = lower, ymax = upper),
      width = .12,
      linewidth = .35
    ) + geom_point(size = 1.8) +
    facet_wrap(~from) +
    scale_color_manual(values = statecolors) +
    scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1)) +
    scale_x_continuous(breaks = c(0, 1, 3, 5, 10)) +
    labs(
      x = 'Years from starting state',
      y = 'State probability',
      title = 'Model-based state occupancy',
      caption = 'Death is not included as a competing event.'
    ) + theme(plot.caption = element_text(size = 7.5, hjust = 0))
  savefig(
    ((p1a | p1b) / p1c) + plot_layout(heights = c(1, 1.05)) + plot_annotation(tag_levels = 'A'),
    'figure_1_cognitive_transitions',
    150
  )

  writeLines(capture.output(sessionInfo()), file.path(out, 'session_info_multistate_analysis.txt'))

})
