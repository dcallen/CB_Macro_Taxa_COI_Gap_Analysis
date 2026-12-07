# 09_report.R ---------------------------------------------------------------------------
# Writes Outputs/report.md (and report.html): a summary of the results, built from the outputs of scripts
# 02-08, so every number refreshes when the pipeline is rerun. The figures are embedded
# from Outputs/figures (relative links, so the report displays on GitHub).
#
# Run after script 08.

source("Scripts/00_setup.R")
suppressPackageStartupMessages(library(data.table))

proc <- function(f) file.path(path_processed, f)
outp <- function(...) file.path(path_outputs, ...)
need <- c(proc("coverage_by_entry.csv"), proc("coverage_summary.csv"), proc("primer_verdicts.csv"),
          proc("primer_mismatch_profiles.csv"), outp("tables", "gap_table.csv"),
          outp("tables", "group_summary.csv"))
missing <- need[!file.exists(need)]
if (length(missing)) stop("Run scripts 07 and 08 first; missing: ", paste(missing, collapse = ", "))

# Helpers ---------------------------------------------------------------------------------
fmt <- function(x, d = 0) formatC(x, format = "f", digits = d, big.mark = ",")
pct <- function(n, d, digits = 1) ifelse(d == 0, "NA", paste0(fmt(100 * n / d, digits), "%"))
md_table <- function(df, align = NULL) {
  df <- as.data.frame(df)
  df[] <- lapply(df, function(x) { x <- as.character(x); x[is.na(x)] <- ""; gsub("\\|", "/", x) })
  if (is.null(align)) align <- ifelse(vapply(df, \(x) all(grepl("^[0-9.,%-]*$", x)), logical(1)), "---:", "---")
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("| ", paste(align, collapse = " | "), " |"),
    apply(df, 1, \(r) paste0("| ", paste(r, collapse = " | "), " |")), "")
}
fig <- function(file, caption) {
  if (!file.exists(outp("figures", file))) return(c(paste0("*(Figure not found: ", file, ")*"), ""))
  c(paste0("![", caption, "](figures/", file, ")"), "", paste0("*", caption, "*"), "")
}
name_list <- function(x) if (length(x)) paste(sort(unique(x)), collapse = ", ") else "none"

# Inputs ------------------------------------------------------------------------------------
entries <- fread(proc("coverage_by_entry.csv"))
summ <- fread(proc("coverage_summary.csv"))
verd <- fread(proc("primer_verdicts.csv"))
prof <- fread(proc("primer_mismatch_profiles.csv"))
gaps <- fread(outp("tables", "gap_table.csv"))
grp <- fread(outp("tables", "group_summary.csv"))
primers <- fread(file.path(path_manual, cfg$manual_files$primers))
sn <- fread(proc("search_names.csv"))
gb_counts <- fread(proc("genbank_counts.csv"))
vd <- cfg$coverage$verdict
inc <- entries[excluded == FALSE]
lists <- c("MBSS", "SRBC")
in_list <- function(d, l) if (l == "MBSS") d[in_mbss == TRUE] else d[in_srbc == TRUE]
S <- function(l, ms, sc, db = NA, pr = NA, lv = NA, gp = "All groups") {
  x <- summ[list == l & group == gp & measure == ms & scope == sc]
  if (!is.na(db)) x <- x[database == db]
  if (!is.na(pr)) x <- x[pair == pr]
  if (!is.na(lv)) x <- x[level == lv]
  x
}
commit <- tryCatch(system("git rev-parse --short HEAD", intern = TRUE, ignore.stderr = TRUE),
                   error = function(e) NA, warning = function(w) NA)

# Report ------------------------------------------------------------------------------------
L <- c(
  "# COI reference coverage for Chesapeake Bay benthic macroinvertebrates",
  "",
  paste0("Generated ", format(Sys.Date(), "%d %B %Y"), " by `Scripts/09_report.R`",
         if (length(commit) && !is.na(commit[1])) paste0(" (pipeline commit `", commit[1], "`)") else "",
         ". All numbers below are computed from the pipeline outputs and refresh on rerun."),
  "",
  "## Question",
  "",
  paste0("Would DNA metabarcoding of the mitochondrial COI gene, with any of eight published primer pairs, ",
         "return database matches for the benthic macroinvertebrate taxa used in two Chesapeake Bay ",
         "biomonitoring programs: the Maryland Biological Stream Survey (MBSS) and the Susquehanna River ",
         "Basin Commission (SRBC)? For each taxon on the two lists we asked (1) whether GenBank, BOLD and ",
         "MIDORI2 hold COI reference sequences for it, including from North America; (2) whether those ",
         "references span each primer pair's amplicon, so that a metabarcoding read could be matched; and ",
         "(3) how well each primer matches the taxon's sequences in silico."),
  "",
  fig("fig1_study_extent.png",
      "Figure 1. Study extent. The MBSS list covers Maryland; the SRBC list covers the Susquehanna River Basin. Both lie within the Chesapeake Bay watershed."),
  "## Data and methods in brief",
  ""
)

# Name resolution numbers
n_entries <- nrow(entries); n_excl <- sum(entries$excluded)
lab_n <- sn[, .N, by = label]
lab <- function(x) { v <- lab_n[label == x, N]; if (length(v)) v else 0 }
n_mbss <- nrow(in_list(inc, "MBSS")); n_srbc <- nrow(in_list(inc, "SRBC"))
n_both <- nrow(inc[in_mbss == TRUE & in_srbc == TRUE])
L <- c(L,
  paste0("- **Taxa lists.** ", fmt(n_entries), " list entries (", fmt(n_mbss), " MBSS and ", fmt(n_srbc),
         " SRBC; ", fmt(n_both), " on both). ", n_excl, " entries were set aside as terrestrial or ",
         "incidental bycatch and are not counted below."),
  paste0("- **Names.** Each entry was matched to NCBI Taxonomy and the GBIF Backbone. Searches used ",
         fmt(nrow(sn)), " search names: ", fmt(lab("listed")), " listed names, ", fmt(lab("same_taxon")),
         " synonyms and alternate spellings of the same taxon, and ", fmt(lab("broader")),
         " broader or related taxa. **Strict** coverage counts only the listed names and their synonyms; ",
         "**broad** coverage also counts the broader taxa. Slash entries (e.g. *Physa/Physella*) count as ",
         "covered if any part is; informal groups (e.g. *Orthocladiinae A*) are searched one rank up, so ",
         "they are covered only under the broad scope."),
  paste0("- **Databases.** GenBank (queried ", paste(unique(range(gb_counts$query_date)), collapse = " to "),
         "; records downloaded in full up to ", fmt(cfg$databases$genbank$stage2_max_records),
         " per name, otherwise sampled); the BOLD public data package (snapshot ",
         cfg$databases$bold$snapshot_date, ", marker ", cfg$databases$bold$marker, "); and MIDORI2 ",
         cfg$databases$midori$release, " (", cfg$databases$midori$marker, ", ", cfg$databases$midori$variant,
         ", ", cfg$databases$midori$selection, "). Pooled counts remove duplicates across databases by ",
         "GenBank accession. North American records are those from ",
         paste(cfg$geography$countries, collapse = ", "), " (GenBank and BOLD; MIDORI2 carries no locality)."),
  paste0("- **Primer check.** Up to ", fmt(cfg$primer_check$max_seqs_per_taxon), " sequences per search name ",
         "and database (entries at family level and below) were aligned to the closest of ",
         length(cfg$primer_check$references), " complete reference COI genes to locate each primer site. ",
         "Mismatches were counted against each sequence's own bases (degenerate primer bases match any ",
         "compatible base; inosine as N). A primer **fits** a sequence with at most ", vd$max_mismatches_ok,
         " mismatches. Per entry and pair the verdict is **good** if at least ", vd$good_min_pct,
         "% of scored sequences fit the worse primer and under ", vd$good_max_pct_3prime,
         "% have a mismatch in the 3 bases at the 3' end; **moderate** if at least ", vd$moderate_min_pct,
         "% fit; **poor** otherwise; and **not assessable** with fewer than ", vd$min_scored,
         " scored sequences. Each primer is rated separately and the pair takes the worse rating, or the ",
         "rating of the one primer that could be scored."),
  "")

# Primer table
pt <- primers[, .(Forward = primer[direction == "F"], Reverse = primer[direction == "R"],
                  `Amplicon (bp)` = amplicon_bp_published[1],
                  References = paste(unique(primer_reference), collapse = "; ")), by = .(Pair = pair_name)]
L <- c(L, "Table 1. Primer pairs (amplicon length excludes primers).", "", md_table(pt))

# Coverage -------------------------------------------------------------------------------------
L <- c(L, "## Results", "", "### Reference records", "")
cov_rows <- rbindlist(lapply(lists, function(l) rbindlist(lapply(c("strict", "broad"), function(sc) {
  get1 <- function(db) { x <- S(l, "has COI records", sc, db); paste0(x$n, " (", fmt(x$pct, 1), "%)") }
  na <- S(l, "has North American records", sc, "pooled")
  b100 <- S(l, "record band (pooled)", sc, "pooled", lv = "100+")
  data.table(List = l, Scope = sc, Entries = S(l, "has COI records", sc, "pooled")$n_entries,
             GenBank = get1("genbank"), BOLD = get1("bold"), MIDORI2 = get1("midori"),
             Pooled = get1("pooled"), `North American (pooled)` = paste0(na$n, " (", fmt(na$pct, 1), "%)"),
             `100+ records` = paste0(fmt(b100$pct, 1), "%"))
}))))
ms <- S("MBSS", "has COI records", "strict", "pooled"); ss <- S("SRBC", "has COI records", "strict", "pooled")
mn <- S("MBSS", "has North American records", "strict", "pooled")
sna <- S("SRBC", "has North American records", "strict", "pooled")
no_rec <- gaps[gap == "No COI records", entry]
no_own <- gaps[grepl("own name", gap), entry]
no_na <- gaps[gap == "No North American records", entry]
L <- c(L,
  paste0("Reference coverage is close to complete. Under the strict scope, ", fmt(ms$pct, 1), "% of MBSS entries and ",
         fmt(ss$pct, 1), "% of SRBC entries have at least one COI record in the pooled databases, and ",
         fmt(mn$pct, 1), "% and ", fmt(sna$pct, 1), "% have at least one from North America (Table 2). ",
         "Each database alone covers nearly as much, so pooling adds little; most entries are well ",
         "represented, with 100 or more records (Figure 2)."),
  "",
  "Table 2. Entries with COI records, by database and scope.", "", md_table(cov_rows),
  fig("fig2_record_depth.png", "Figure 2. Pooled COI records per list entry, by group (strict search names)."),
  fig("fig3_coverage_by_database.png", "Figure 3. Entries with COI records in each database, pooled, and pooled from North America, by group (strict search names)."),
  "**Gaps.**", "",
  paste0("- No COI records in any database, even under broad names (", length(no_rec), "): ", name_list(no_rec), "."),
  paste0("- No records under their own name, but covered by broader or related names (", length(no_own), "): ",
         name_list(no_own), ". These are informal groups searched one rank up, or old names whose taxa are ",
         "now filed under another name."),
  paste0("- Records exist, but none from North America (", length(no_na), "): ", name_list(no_na), "."),
  "", "The full list is in `Outputs/tables/gap_table.csv`.", "")

# Amplicon coverage and primer verdicts ---------------------------------------------------------
L <- c(L, "### Amplicon coverage and primer fit", "")
pair_order <- unique(primers$pair_name)
vt <- rbindlist(lapply(lists, function(l) {
  v <- in_list(verd[scope == "strict"], l)
  v[, .(List = l, Entries = .N, `Amplicon covered` = pct(sum(amplicon_covered), .N),
        Good = pct(sum(verdict == "good"), .N), Moderate = pct(sum(verdict == "moderate"), .N),
        Poor = pct(sum(verdict == "poor"), .N), `Not assessable` = pct(sum(verdict == "not assessable"), .N),
        good_n = sum(verdict == "good") / .N),
    by = .(Pair = pair_name)]
}))
vt[, Pair := factor(Pair, levels = pair_order)]
setorder(vt, List, Pair)
best <- vt[List == "MBSS"][which.max(good_n)]
worst <- vt[List == "MBSS"][which.min(good_n)]
amp_min <- min(as.numeric(sub("%", "", vt$`Amplicon covered`)))
# groups where the best pair is weak
gcols <- grep("^pct_good_", names(grp), value = TRUE)
best_col <- paste0("pct_good_", best$Pair)
weak <- grp[list == "MBSS" & get(best_col) < 75, group]
L <- c(L,
  paste0("For entries at family level and below, at least ", fmt(amp_min, 1), "% have a reference sequence ",
         "spanning each pair's amplicon (Table 3), so amplicon length matters little for whether a read ",
         "can be matched. Primer fit differs much more between pairs. Among MBSS entries, **", best$Pair,
         "** is rated good for ", best$Good, " of entries and **", worst$Pair, "** for ", worst$Good,
         " (Figure 4). ",
         if (length(weak)) paste0("Even ", best$Pair, " falls below 75% good for: ", name_list(weak), ".") else
           paste0(best$Pair, " is rated good for at least 75% of entries in every group.")),
  "",
  "Table 3. Amplicon coverage and primer verdicts by pair (strict search names, entries at family level and below).", "",
  md_table(vt[, !"good_n"]),
  fig("fig4_primer_verdicts.png", "Figure 4. Share of entries rated good for each primer pair, by group (top), and the overall split of verdicts (bottom)."))

# Primer mismatch profiles
pp <- merge(prof, unique(primers[, .(primer, direction)]), by = c("primer", "direction"))
pp[, fit := (n_0 + n_1_2) / n_scored]
setorder(pp, direction, -fit)
pt2 <- pp[, .(Primer = primer, Direction = direction, `Sequences scored` = fmt(n_scored),
              `0 mismatches` = pct(n_0, n_scored), `<= 2` = pct(n_0 + n_1_2, n_scored),
              `> 4` = pct(n_gt4, n_scored), `3' mismatch` = pct(n_3prime, n_scored))]
thin <- pp[n_scored < 0.1 * max(n_scored), primer]
top3p <- pp[which.max(n_3prime / n_scored)]
L <- c(L,
  paste0("Across all scored sequences (Table 4, Figure 5), the primer with the most 3'-end mismatches is **",
         top3p$primer, "** (", pct(top3p$n_3prime, top3p$n_scored), " of sequences). ",
         if (length(thin)) paste0(name_list(thin), " sit at the ends of the 658-bp barcode region, which most ",
                                  "barcode sequences omit because the Folmer primers are trimmed off; they could ",
                                  "only be scored on longer sequences, mainly whole mitochondrial genomes, so their ",
                                  "results rest on far fewer sequences and pair verdicts involving them mostly ",
                                  "reflect the other primer.") else ""),
  "",
  "Table 4. Mismatches per primer over all scored sequences (de-duplicated across databases).", "",
  md_table(pt2),
  fig("fig5_primer_mismatch_profiles.png", "Figure 5. Mismatch profile of each primer, with the share of sequences with a mismatch in the 3' end."))

# Group summary (appendix-style) ------------------------------------------------------------------
gs <- copy(grp)
setnames(gs, gcols, sub("^pct_good_", "Good: ", gcols))
setnames(gs, c("list", "group", "n_entries", "pct_records_strict", "pct_records_broad",
               "pct_north_america_strict", "pct_100plus_strict"),
         c("List", "Group", "Entries", "Records (strict) %", "Records (broad) %",
           "North American (strict) %", "100+ records %"))
L <- c(L, "### By group", "",
  "Table 5. Coverage and percentage of entries rated good per primer pair, by list and group (strict search names).", "",
  md_table(gs))

# Caveats and sources -------------------------------------------------------------------------------
L <- c(L, "## Caveats", "",
  "- Coverage means at least one reference sequence; it does not guarantee that a read would be assigned to the right taxon, which also depends on how distinct the taxon's sequences are from its relatives and on the classifier.",
  "- Amplicon coverage and primer verdicts come from samples of up to 1,000 sequences per search name and database, so a missing amplicon for a large name is a sample result, not proof of absence.",
  paste0("- GenBank records were downloaded in full only up to ", fmt(cfg$databases$genbank$stage2_max_records),
         " per name; pooled counts that include a larger name are lower bounds. Entries above family level have query counts only."),
  "- In silico mismatches are a guide to amplification, not a substitute for testing: PCR tolerance depends on annealing conditions, mismatch position and type, and primer degeneracy.",
  "- MIDORI2 has no locality, so North American coverage rests on GenBank and BOLD.",
  "",
  "## Data sources", "",
  "- GenBank (NCBI Nucleotide), queried with E-utilities via rentrez.",
  paste0("- BOLD public data package, snapshot ", cfg$databases$bold$snapshot_date,
         ". Ratnasingham S et al. (2024). BOLD v4: A Centralized Bioinformatics Platform for DNA-Based Biodiversity Data. In DNA Barcoding: Methods and Protocols, pp. 403–441. New York, NY: Springer US."),
  paste0("- MIDORI2 ", cfg$databases$midori$release, " (https://doi.org/", cfg$databases$midori$doi,
         "). Leray M, Knowlton N, Machida RJ (2022). Environmental DNA 4:894–907. https://doi.org/10.1002/edn3.303"),
  "- NCBI Taxonomy (via taxizedb) and the GBIF Backbone Taxonomy for name resolution; US Census and USGS Watershed Boundary Dataset for the map.",
  paste0("- Primers: ", paste(unique(paste0(primers$primer_reference,
                                            ifelse(is.na(primers$primer_doi) | primers$primer_doi == "", "",
                                                   paste0(" (https://doi.org/", primers$primer_doi, ")")))),
                               collapse = "; "), "."),
  "",
  "Full methods, settings and code: see `README.md` and `config.yml` in this repository.")

writeLines(L, outp("report.md"))
message("Wrote ", outp("report.md"))

# HTML version: one self-contained file (figures embedded), readable in any browser.
# Needs rmarkdown and pandoc, both of which come with RStudio.
if (requireNamespace("rmarkdown", quietly = TRUE) && rmarkdown::pandoc_available()) {
  css <- tempfile(fileext = ".css")
  writeLines(c(
    "body { font-size: 15px; line-height: 1.55; }",
    ".main-container { max-width: 1100px; }",
    "h1.title { display: none; }",
    "table { display: block; overflow-x: auto; font-size: 0.82em; margin-bottom: 1.5em; }",
    "table th { background: #f2f2f2; position: sticky; top: 0; }",
    "table td, table th { padding: 3px 8px !important; white-space: nowrap; }",
    "img { max-width: 100%; height: auto; display: block; margin: 0.5em auto; }",
    "p > em { color: #555; }"), css)
  ok <- tryCatch({
    rmarkdown::render(
      outp("report.md"),
      output_format = rmarkdown::html_document(
        toc = TRUE, toc_float = TRUE, toc_depth = 3, self_contained = TRUE, theme = "flatly",
        css = css, pandoc_args = c("--metadata", "pagetitle=COI reference coverage report")),
      output_file = "report.html", output_dir = path_outputs, quiet = TRUE)
    TRUE
  }, error = function(e) { message("HTML not written: ", conditionMessage(e)); FALSE })
  if (ok) message("Wrote ", outp("report.html"))
} else {
  message("HTML skipped: rmarkdown or pandoc not found (run from RStudio, which includes both).")
}
