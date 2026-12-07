# run_all.R -----------------------------------------------------------------------
# Runs the pipeline scripts in order. Run from the repository root.
# Download scripts skip anything already downloaded, so rerunning is cheap.
# Uncomment later steps as they are added.

scripts <- c(
  "Scripts/01_import_taxa.R",
  "Scripts/02_resolve_names.R",
  "Scripts/03_download_genbank.R",
  "Scripts/04_bold_snapshot.R",
  "Scripts/05_download_midori.R",
  "Scripts/06_insilico_primers.R",
  "Scripts/07_summarize_coverage.R",
  "Scripts/08_figures_map.R",
  "Scripts/09_report.R"
)

for (s in scripts) {
  message("\n==== ", s, " ====")
  source(s, local = new.env())
}

sessionInfo()
