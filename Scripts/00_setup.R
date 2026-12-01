# 00_setup.R -------------------------------------------------------------------
# Loads packages, reads config.yml, creates output folders, and checks API keys.
# Every other script starts with source("Scripts/00_setup.R").
#
# Run all scripts from the repository root (open the .Rproj file in RStudio,
# or setwd() to the repo folder).

if (!file.exists("config.yml")) {
  stop("config.yml not found. Set the working directory to the repository root.")
}

# Packages ---------------------------------------------------------------------
# Steps 00-02. Later scripts add their own packages here as they are written.
required_pkgs <- c(
  "yaml",      # read config.yml
  "readxl",    # read the raw taxa lists
  "dplyr", "tidyr", "stringr", "purrr", "readr", "tibble",
  "rgbif",     # GBIF backbone: spelling, synonyms, accepted names
  "taxizedb"   # local copy of NCBI taxonomy (same taxonomy GenBank and MIDORI use)
)

missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace,
                                      logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Install missing packages first:\n  install.packages(c(",
       paste0('"', missing_pkgs, '"', collapse = ", "), "))")
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)
  library(readr)
  library(tibble)
})

# Configuration ----------------------------------------------------------------
cfg <- yaml::read_yaml("config.yml")

path_raw       <- cfg$paths$raw
path_manual    <- cfg$paths$manual
path_downloads <- cfg$paths$downloads
path_processed <- cfg$paths$processed
path_outputs   <- cfg$paths$outputs

for (p in c(path_downloads, path_processed, path_outputs)) {
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
}

# API keys ---------------------------------------------------------------------
# Keys live in a .Renviron file in the repo root (gitignored), e.g.
#   ENTREZ_KEY=your_ncbi_key
#   BOLD_API_KEY=your_bold_key
# Restart R after editing .Renviron. Keys are only needed from script 03 on.
check_key <- function(env_var, needed_for) {
  if (!nzchar(Sys.getenv(env_var))) {
    message("Note: ", env_var, " is not set (needed for ", needed_for, ").")
  }
}
check_key(cfg$databases$genbank$api_key_env, "GenBank downloads, script 03")
check_key(cfg$databases$bold$api_key_env,    "BOLD downloads, script 04")

# Helpers ----------------------------------------------------------------------
# Write a CSV and report where it went.
write_out <- function(df, path) {
  readr::write_csv(df, path, na = "")
  message("Wrote ", nrow(df), " rows -> ", path)
  invisible(path)
}

# Standard ranks at or below family get the primer check (see config.yml).
rank_eligible_for_primer_check <- function(rank) {
  tolower(rank) %in% cfg$primer_check$eligible_ranks
}
