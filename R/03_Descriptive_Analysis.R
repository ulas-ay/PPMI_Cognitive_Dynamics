# PPMI cognitive transitions and dementia
# 03 Descriptive Analysis
# Run from the repository root using Rscript.

# PPMI Dementia | 03 - Descriptive analysis (no hypothesis tests) --------------------
local({
  # PPMI Dementia | 03 - Descriptive analysis (no hypothesis tests)
  options(stringsAsFactors = FALSE)

  # All generated files are written to the configured local output directory.
  root <- normalizePath(
    Sys.getenv('PPMI_OUTPUT_DIR', unset = file.path(getwd(), 'outputs')),
    mustWork = FALSE
  )
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(root, 'figures', 'diagnostics'), recursive = TRUE, showWarnings = FALSE)
  out <- file.path(root, 'descriptive_analysis')
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  pkgs <- c('dplyr', 'ggplot2')
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop(
    'Missing R packages: ',
    paste(missing, collapse = ', '),
    '. Run Rscript install_packages.R from the repository root.'
  )
  library(dplyr)
  library(ggplot2)
  p <- readRDS(file.path(root, 'data_preparation', 'patient_level.rds'))
  m <- readRDS(file.path(root, 'data_preparation', 'master_longitudinal.rds'))
  r <- readRDS(file.path(root, 'cognitive_history', 'risk_intervals.rds'))
  stopifnot(
    all(r$tstop > r$tstart),
    !anyDuplicated(r[c('PATNO', 'tstart')]),
    sum(r$event) == sum(p$incident_pdd)
  )
  r <- r %>%
    arrange(PATNO, tstart) %>%
    mutate(py = tstop - tstart)
  last <- r %>%
    group_by(PATNO) %>%
    slice_tail(n = 1) %>%
    ungroup()
  entry <- r %>%
    group_by(PATNO) %>%
    slice_head(n = 1) %>%
    ungroup()
  b <- p %>%
    filter(included) %>%
    left_join(last %>%
    select(PATNO, risk_end = tstop), by = 'PATNO') %>%
    left_join(entry %>%
    select(PATNO, risk_start = tstart), by = 'PATNO') %>%
    mutate(risk_years = risk_end - risk_start)
  bl <- m %>%
    filter(EVENT_ID == 'BL', PATNO %in% b$PATNO) %>%
    select(PATNO, moca, NP1COG, PDAQ27, MSEADLG)
  stopifnot(!anyDuplicated(bl$PATNO))
  b <- left_join(b, bl, by = 'PATNO')

  # Continuous variables: mean/SD, median/IQR and missingness; no significance testing.
  vars <- c(
    'baseline_age',
    'education',
    'baseline_caudate',
    'baseline_putamen',
    'moca',
    'NP1COG',
    'PDAQ27',
    'MSEADLG',
    'risk_years'
  )
  base_summary <- function(z, label) {
    bind_rows(
      lapply(
        vars,
        function(v) {
          x <- z[[v]]
          x <- x[!is.na(x)]
          data.frame(
            group = label,
            variable = v,
            N = nrow(z),
            available = length(x),
            missing = nrow(z) - length(x),
            mean = if (length(x)) mean(x) else NA_real_,
            SD = if (length(x) > 1) sd(x) else NA_real_,
            median = if (length(x)) median(x) else NA_real_,
            Q1 = if (length(x)) unname(quantile(x, .25)) else NA_real_,
            Q3 = if (length(x)) unname(quantile(x, .75)) else NA_real_
          )
        }
      )
    )
  }
  groups <- list(
    Overall = b,
    Phase1 = filter(b, phase == 1),
    Phase2 = filter(b, phase == 2),
    Observed_PDD = filter(b, incident_pdd),
    No_observed_PDD = filter(b, !incident_pdd)
  )
  continuous <- bind_rows(
    lapply(names(groups), function(g) base_summary(groups[[g]], g))
  )
  categorical <- bind_rows(
    lapply(
      names(groups),
      function(g) {
        z <- groups[[g]]
        bind_rows(
          lapply(
            c('sex', 'baseline_clinical', 'baseline_test', 'entry_state', 'phase'),
            function(v) {
              z %>%
                count(level = as.character(.data[[v]]), name = 'n') %>%
                mutate(group = g, variable = v, percent = 100 * n / nrow(z))
              }
            )
          )
        }
      )
    )

  # Crude event rates. Poisson CIs are descriptive, not adjusted for within-person dependence.
  rates <- function(z, v, definition) {
    z %>%
      group_by(state = .data[[v]]) %>%
      summarise(
        patients = n_distinct(PATNO),
        intervals = n(),
        events = sum(event),
        person_years = sum(py),
        .groups = 'drop'
      ) %>%
      rowwise() %>%
      mutate(
        rate = 100 * events / person_years,
        lower = 100 * poisson.test(events, T = person_years)$conf.int[1],
        upper = 100 * poisson.test(events, T = person_years)$conf.int[2],
        definition = definition
      ) %>%
      ungroup()
    }
  state_rates <- bind_rows(
    rates(r, 'clinical_dynamic', 'Clinical'),
    rates(r, 'test_dynamic', 'Test')
  )
  phase_rates <- bind_rows(
    lapply(
      sort(unique(r$phase)),
      function(ph) {
        z <- filter(r, phase == ph)
        bind_rows(
          rates(z, 'clinical_dynamic', 'Clinical'),
          rates(z, 'test_dynamic', 'Test')
        ) %>%
          mutate(phase = ph)
        }
      )
    )

  # Actual observed clinical transitions up to first dementia, not carried-forward intervals.
  vis <- m %>%
    filter(
      included,
      eligible_visit,
      !is.na(visit_month),
      visit_month >= entry_month,
      is.na(first_dementia_month) | visit_month <= first_dementia_month,
      !is.na(clinical_state)
    ) %>%
    distinct(PATNO, visit_month, clinical_state) %>%
    arrange(PATNO, visit_month)
  stopifnot(!anyDuplicated(vis[c('PATNO', 'visit_month')]))
  trans <- vis %>%
    group_by(PATNO) %>%
    mutate(
      from = lag(clinical_state),
      to = clinical_state,
      gap_days = as.numeric(visit_month - lag(visit_month))
    ) %>%
    ungroup() %>%
    filter(!is.na(from))
  transition_counts <- trans %>%
    group_by(from, to) %>%
    summarise(
      transitions = n(),
      patients = n_distinct(PATNO),
      median_gap_days = median(gap_days),
      .groups = 'drop'
    )

  # Common risk sets for nested comparisons; all base covariates retained.
  flag <- list(
    Clinical_current = !is.na(r$clinical_current),
    Clinical_history_MoCA = complete.cases(r[c('clinical_current', 'clinical_burden', 'current_moca')]),
    Test_history_MoCA = complete.cases(r[c('test_current', 'test_burden', 'current_moca')]),
    Clinical_history_DAT = complete.cases(
      r[c(
        'clinical_current',
        'clinical_burden',
        'current_moca',
        'baseline_caudate'
      )]
    ),
    Test_history_DAT = complete.cases(
      r[c('test_current', 'test_burden', 'current_moca', 'baseline_caudate')]
    )
  )
  coverage <- bind_rows(
    lapply(
      names(flag),
      function(g) {
        z <- r[flag[[g]],]
        data.frame(
          model = g,
          patients = n_distinct(z$PATNO),
          intervals = nrow(z),
          events = sum(z$event),
          person_years = sum(z$py)
        )
      }
    )
  )

  # Audit long carry-forward intervals and potential persistent-state definition lag.
  qc <- bind_rows(
    lapply(
      c('clinical', 'test'),
      function(k) {
        age <- r[[paste0(k, '_age_days')]]
        curr <- r[[paste0(k, '_current')]]
        run <- r[[paste0(k, '_consecutive_days')]]
        elapsed <- r$py * 365.25
        old <- !is.na(age) & age + elapsed > 548
        crossing <- !is.na(curr) & curr == 1 & !is.na(run) & run < 365.25 & run + elapsed >
          365.25
        data.frame(
          definition = k,
          intervals_extending_beyond_18months = sum(old),
          events_in_these_intervals = sum(r$event[old]),
          intervals_crossing_persistence_threshold = sum(crossing),
          events_in_crossing_intervals = sum(r$event[crossing])
        )
      }
    )
  )

  # Actual assessment gaps, useful for later interval-censoring sensitivity analyses.
  gaps <- trans %>%
    summarise(
      N = n(),
      median_days = median(gap_days),
      Q1 = quantile(gap_days, .25),
      Q3 = quantile(gap_days, .75),
      over_18months = sum(gap_days > 548),
      max_days = max(gap_days)
    )

  # Descriptive plot; state refers to the status known at the start of each interval.
  plotdata <- state_rates %>%
    filter(!is.na(state)) %>%
    mutate(
      state = factor(
        state,
        levels = c('Never-MCI CN', 'Reverted CN', 'Recent MCI', 'Persistent MCI')
      )
    )
  g <- ggplot(plotdata, aes(state, rate, colour = definition, group = definition)) +
    geom_point(position = position_dodge(width = .45), size = 2.5) +
    geom_errorbar(
      aes(ymin = lower, ymax = upper),
      position = position_dodge(width = .45),
      width = .15
    ) + labs(
      x = NULL,
      y = 'Dementia events per 100 person-years',
      colour = 'Definition'
    ) + theme_classic(base_size = 12) +
    theme(axis.text.x = element_text(angle = 20, hjust = 1))
  ggsave(
    file.path(root, 'figures', 'diagnostics', 'crude_dementia_rates.pdf'),
    g,
    width = 8,
    height = 5
  )
  saveRDS(
    list(
      Baseline_Continuous = continuous,
      Baseline_Categorical = categorical,
      State_Rates = state_rates,
      Phase_State_Rates = phase_rates,
      Observed_Transitions = transition_counts,
      Model_Coverage = coverage,
      Carry_Forward_QC = qc,
      Clinical_Gaps = gaps
    ),
    file.path(out, 'descriptive_results.rds')
  )
  writeLines(
    capture.output(sessionInfo()),
    file.path(out, 'session_info.txt')
  )
  print(state_rates)
  print(coverage)
  print(qc)
  cat('\nDone: ', out, '\nNo hypothesis tests performed.\n', sep = '')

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
  desc <- function(s) read('descriptive_analysis', 'descriptive_results.rds', s)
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

  # Supplementary Figure 1. Dynamic phenotype incidence; excludes unknown states.
  s <- desc('State_Rates') %>%
    filter(
      state %in% c('Never-MCI CN', 'Reverted CN', 'Recent MCI', 'Persistent MCI')
    ) %>%
    mutate(
      state = factor(
        state,
        levels = rev(c('Never-MCI CN', 'Reverted CN', 'Recent MCI', 'Persistent MCI'))
      )
    )
  s <- s %>%
    mutate(
      definition = factor(
        definition,
        levels = c('Clinical', 'Test'),
        labels = c('Clinical classification', 'Test-based classification')
      ),
      ypos = as.numeric(state)
    )
  right2 <- max(s$upper) * 1.08
  p2 <- ggplot(s, aes(rate, ypos)) +
    geom_segment(
      aes(x = lower, xend = upper, yend = ypos),
      linewidth = .6,
      color = '#444444'
    ) + geom_point(aes(shape = definition, color = definition), size = 2.3) +
  geom_text(
    aes(x = right2 + 1.5, label = sprintf('%.2f', rate)),
    hjust = 1,
    size = 2.6,
    family = font
  ) +
  geom_text(
    aes(x = right2 + 5.1, label = events),
    hjust = 1,
    size = 2.6,
    family = font
  ) +
  annotate(
    'text',
    x = right2 + 1.5,
    y = 4.65,
    label = 'Rate',
    hjust = 1,
    size = 2.5,
    family = font,
    fontface = 'bold'
  ) +
  annotate(
    'text',
    x = right2 + 5.1,
    y = 4.65,
    label = 'Events',
    hjust = 1,
    size = 2.5,
    family = font,
    fontface = 'bold'
  ) + facet_wrap(~definition) +
  scale_color_manual(
    values = c(
      'Clinical classification' = '#D55E00',
      'Test-based classification' = '#0072B2'
    )
  ) +
  scale_y_continuous(breaks = 1 : 4, labels = levels(s$state), limits = c(.55, 4.95)) +
  scale_x_continuous(
    limits = c(0, right2 + 5.8),
    breaks = c(0, 5, 10, 15),
    expand = expansion(mult = c(.02, 0))
  ) +
  labs(x = 'Dementia events per 100 person-years (95% CI)', y = NULL) +
    theme(legend.position = 'none')
  savefig(p2, 'supplementary_figure_1_dynamic_phenotypes', 95)

  writeLines(capture.output(sessionInfo()), file.path(out, 'session_info_descriptive_analysis.txt'))

})
