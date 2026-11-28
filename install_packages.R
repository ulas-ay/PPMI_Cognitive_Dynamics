# Install the dependencies used by the seven analysis scripts.
packages <- c(
  "readxl",
  "dplyr",
  "tidyr",
  "ggplot2",
  "msm",
  "survival",
  "patchwork",
  "scales",
  "ragg",
  "systemfonts"
)

missing <- packages[!vapply(
  packages,
  requireNamespace,
  logical(1),
  quietly = TRUE
)]

if (length(missing)) {
  install.packages(missing, repos = "https://cloud.r-project.org")
}

stopifnot(all(vapply(
  packages,
  requireNamespace,
  logical(1),
  quietly = TRUE
)))

print(sessionInfo())
