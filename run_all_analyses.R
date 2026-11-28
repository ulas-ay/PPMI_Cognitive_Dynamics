# Run the complete analysis pipeline in separate R processes.
# Usage: Rscript run_all_analyses.R (from the repository root).

scripts <- c(
  "01_Data_Preparation.R",
  "02_Cognitive_History.R",
  "03_Descriptive_Analysis.R",
  "04_Multistate_Analysis.R",
  "05_Cognitive_Burden_Analysis.R",
  "06_DAT_Transition_Analysis.R",
  "07_Cognitive_Discordance_Analysis.R"
)

missing <- scripts[!file.exists(scripts)]
if (length(missing)) {
  stop(
    "Run from the repository root. Missing scripts: ",
    paste(missing, collapse = ", "),
    call. = FALSE
  )
}

rscript <- file.path(R.home("bin"), "Rscript")
if (.Platform$OS.type == "windows") {
  rscript <- paste0(rscript, ".exe")
}

started <- Sys.time()

for (i in seq_along(scripts)) {
  script <- scripts[i]
  message("\n[", i, "/", length(scripts), "] Running ", script)
  stage_started <- Sys.time()

  status <- system2(
    command = rscript,
    args = shQuote(script)
  )

  if (!isTRUE(status == 0L)) {
    stop(
      "Analysis failed: ", script,
      " (exit status ", status, "). No further stages were run.",
      call. = FALSE
    )
  }

  message(
    "Completed in ",
    round(as.numeric(difftime(Sys.time(), stage_started, units = "mins")), 2),
    " minutes."
  )
}

message(
  "\nAll seven analyses completed successfully in ",
  round(as.numeric(difftime(Sys.time(), started, units = "mins")), 2),
  " minutes."
)
