# 07_summarize_coverage.R ---------------------------------------------------------
# Brings the results of scripts 02-06 together for each list entry (MBSS and SRBC).
#
# For every entry, under the strict search names (listed + same_taxon) and the broad
# ones (all, including broader taxa):
#   - COI records per database and pooled, with duplicates removed across databases by
#     GenBank accession (BOLD records without an accession count as BOLD-only);
#   - records from North America (GenBank and BOLD; MIDORI2 has no locality, but a
#     MIDORI2 sequence counts if the same accession is North American in GenBank/BOLD);
#   - a record-count band (0, 1-9, 10-99, 100+);
#   - for entries at family level and below: for each primer pair, whether any sampled
#     reference sequence spans the amplicon, and a primer verdict (good / moderate /
#     poor / not assessable) from the pooled, de-duplicated scored sequences.
# Entries are combined over their search names, so the slash rule (covered if any
# part is covered) and the up-a-rank rule for informal groups carry through. Entries
# excluded in name_overrides.csv (bycatch) are listed but left out of the totals.
#
# Caveats carried into the outputs:
#   - GenBank records were downloaded in full only up to 5,000 per name (script 03);
#     counts that include a sampled name are lower bounds (flagged).
#   - Entries above family were not downloaded record by record: their counts are the
#     database query counts, cannot be pooled, and have no amplicon or primer results.
#   - Amplicon coverage and primer results come from up to 1,000 sampled sequences per
#     search name and database, so "no amplicon coverage" for a large name is a sample
#     result, not proof that no such reference exists.
#
# Outputs (Data/Processed):
#   coverage_by_entry.csv    one row per entry
#   primer_verdicts.csv      entry x scope (strict/broad) x primer pair
#   coverage_summary.csv     totals by list and group, strict and broad (long format)
#   gaps.csv                 entries lacking records, North American records, or amplicon coverage
#   primer_mismatch_profiles.csv  mismatch bins per primer over all scored sequences

source("Scripts/00_setup.R")
if (!requireNamespace("data.table", quietly = TRUE)) stop('Install data.table: install.packages("data.table")')
suppressPackageStartupMessages(library(data.table))

cv <- cfg$coverage
vd <- cv$verdict
countries <- cfg$geography$countries
dbs <- c("genbank", "bold", "midori")
proc <- function(f) file.path(path_processed, f)
strip_version <- function(x) sub("\\.[0-9]+$", "", x)

# Entries, units and search names ---------------------------------------------------------
taxa <- fread(proc("taxa_combined.csv"), colClasses = "character")
cw <- fread(proc("name_crosswalk.csv"), colClasses = "character",
            select = c("unit_id", "taxon_id", "excluded", "primer_check", "rank_final",
                       "ncbi_taxid", "query_role"))
sn <- fread(proc("search_names.csv"), colClasses = "character")

entry_info <- cw[, .(excluded = all(excluded == "TRUE"),
                     primer_checked = any(primer_check == "TRUE"),
                     rank = rank_final[query_role == "entry"][1],
                     ncbi_taxid = na.omit(ncbi_taxid[ncbi_taxid != ""])[1]), by = taxon_id]
entry_info[is.na(rank) | rank == "", rank := NA]

# Higher taxa for grouping: MBSS columns, else NCBI taxonomy of the entry
need <- taxa[mbss_class == "" | mbss_order == "", taxon_id]
ncbi_ids <- unique(na.omit(entry_info[taxon_id %in% need, ncbi_taxid]))
ncbi_hi <- if (length(ncbi_ids)) {
  cls <- taxizedb::classification(ncbi_ids, db = "ncbi")
  rbindlist(lapply(names(cls), function(id) {
    d <- cls[[id]]
    if (!is.data.frame(d)) return(NULL)
    pick <- function(r) { x <- d$name[d$rank == r]; if (length(x)) x[1] else NA_character_ }
    data.table(ncbi_taxid = id, n_phylum = pick("phylum"), n_class = pick("class"),
               n_order = pick("order"))
  }))
} else data.table(ncbi_taxid = character(), n_phylum = character(), n_class = character(),
                  n_order = character())
entries <- merge(taxa[, .(taxon_id, list_name, entry_type, in_mbss, in_srbc, mbss_phylum,
                          mbss_class, mbss_order)],
                 entry_info, by = "taxon_id", all.x = TRUE)
entries <- merge(entries, ncbi_hi, by = "ncbi_taxid", all.x = TRUE)
blank_to <- function(a, b) ifelse(is.na(a) | a == "", b, a)
entries[, `:=`(phylum = blank_to(mbss_phylum, n_phylum),
               class = blank_to(mbss_class, n_class),
               order = blank_to(mbss_order, n_order))]
# Reporting group: order for insects, class (else phylum) for everything else
entries[, group := fifelse(class %in% "Insecta" & !is.na(order) & order != "", order,
                           blank_to(blank_to(class, phylum), "Unresolved"))]
entries[, c("mbss_phylum", "mbss_class", "mbss_order", "n_phylum", "n_class", "n_order") := NULL]
setorder(entries, taxon_id)

# Search names that count for each entry, by scope
sn_use <- merge(sn, cw[, .(unit_id, excluded)], by = "unit_id")[excluded != "TRUE"]
scope_names <- rbind(
  unique(sn_use[counts_strict == "TRUE", .(taxon_id, search_name, scope = "strict")]),
  unique(sn_use[counts_broad == "TRUE", .(taxon_id, search_name, scope = "broad")]))

# Records per database ----------------------------------------------------------------------
# One row per search name x record key (accession without version, else BOLD process ID)
message("Reading record tables...")
gb <- fread(proc("genbank_records.csv"), select = c("search_name", "accession", "country_name",
                                                     "download_mode"), colClasses = "character")
gb_sampled <- unique(gb[download_mode == "sampled", search_name])
gb <- unique(gb[, .(search_name, key = strip_version(accession),
                    na = country_name %in% countries, db = "genbank")])

bo <- fread(proc("bold_records.csv"), select = c("search_name", "processid", "insdc_acs",
                                                  "country/ocean"), colClasses = "character")
setnames(bo, "country/ocean", "country")
bo[, acc := strip_version(trimws(sub("[|,;].*$", "", insdc_acs)))]
bo[, key := fifelse(is.na(acc) | acc == "", processid, acc)]
bold_key <- unique(bo[, .(processid, key)])                     # for the primer results
bo <- unique(bo[, .(search_name, key, na = country %in% countries, db = "bold")])

mi <- fread(proc("midori_records.csv"), select = c("search_name", "accession"),
            colClasses = "character")
mi <- unique(mi[, .(search_name, key = strip_version(accession), na = FALSE, db = "midori")])

recs <- rbind(gb, bo, mi)
rm(gb, bo, mi); invisible(gc())
# A key is North American if any database says so
recs[, na := any(na), by = key]

# Query counts (all search names, including those above family)
qc <- rbind(
  fread(proc("genbank_counts.csv"), select = c("search_name", "n_records"))[, .(search_name, n = n_records, n_na = NA_real_, db = "genbank")],
  fread(proc("bold_counts.csv"), select = c("search_name", "n_records", "n_north_america"))[, .(search_name, n = n_records, n_na = n_north_america, db = "bold")],
  fread(proc("midori_counts.csv"), select = c("search_name", "n_records"))[, .(search_name, n = n_records, n_na = NA_real_, db = "midori")])

# Per entry x scope x database
er <- merge(scope_names, recs, by = "search_name", allow.cartesian = TRUE)
per_db <- er[, .(n = uniqueN(key), n_na = uniqueN(key[na])), by = .(taxon_id, scope, db)]
pooled <- er[, .(n = uniqueN(key), n_na = uniqueN(key[na])), by = .(taxon_id, scope)][, db := "pooled"]
rm(er); invisible(gc())

# Query-count fallback: the largest single-name count (a lower bound of the entry total)
eq <- merge(scope_names, qc, by = "search_name", allow.cartesian = TRUE)
q_max <- eq[, .(q_n = max(n, na.rm = TRUE), q_na = suppressWarnings(max(n_na, na.rm = TRUE))),
            by = .(taxon_id, scope, db)]
q_max[!is.finite(q_na), q_na := NA]
lower_bound <- unique(scope_names[search_name %in% gb_sampled, .(taxon_id, scope)])[, lb := TRUE]

counts <- merge(q_max, per_db, by = c("taxon_id", "scope", "db"), all = TRUE)
counts <- merge(counts, entries[, .(taxon_id, primer_checked)], by = "taxon_id")
counts[, `:=`(n = fifelse(primer_checked, pmax(coalesce(as.numeric(n), 0), coalesce(q_n, 0)),
                          coalesce(q_n, 0)),
              n_na = fifelse(primer_checked, pmax(as.numeric(n_na), q_na, na.rm = TRUE), q_na))]
counts[db == "midori", n_na := NA]
pooled <- merge(pooled, entries[, .(taxon_id, primer_checked)], by = "taxon_id", all.y = FALSE)
# above family: no record-level pooling; pooled = largest database count (lower bound)
pooled_hi <- counts[primer_checked == FALSE, .(n = max(n), n_na = suppressWarnings(max(n_na, na.rm = TRUE))),
                    by = .(taxon_id, scope)][, db := "pooled"]
pooled_hi[!is.finite(n_na) | n_na == 0, n_na := NA]   # GenBank locality unknown above family
# pooled can be no smaller than any one database (GenBank query counts exceed the
# downloaded records for sampled names)
db_max <- counts[, .(n_max = max(n), n_na_max = suppressWarnings(max(n_na, na.rm = TRUE))),
                 by = .(taxon_id, scope)]
pooled <- merge(pooled, db_max, by = c("taxon_id", "scope"), all.x = TRUE)
pooled[, `:=`(n = pmax(as.numeric(n), n_max, na.rm = TRUE),
              n_na = pmax(as.numeric(n_na), fifelse(is.finite(n_na_max), n_na_max, NA_real_), na.rm = TRUE))]
counts <- rbind(counts[, .(taxon_id, scope, db, n, n_na)],
                pooled[primer_checked == TRUE, .(taxon_id, scope, db, n, n_na)],
                pooled_hi[, .(taxon_id, scope, db, n, n_na)])
# genbank and pooled counts that include a sampled GenBank name are lower bounds
counts <- merge(counts, lower_bound, by = c("taxon_id", "scope"), all.x = TRUE)
counts[, lower_bound := (db %in% c("genbank", "pooled") & !is.na(lb)) | !taxon_id %in% entries[primer_checked == TRUE, taxon_id]]
counts[, lb := NULL]
# fill entries/scopes/databases with no records at all
grid <- CJ(taxon_id = entries$taxon_id, scope = c("strict", "broad"), db = c(dbs, "pooled"))
counts <- merge(grid, counts, by = c("taxon_id", "scope", "db"), all.x = TRUE)
counts[is.na(n), n := 0]
counts[is.na(lower_bound), lower_bound := FALSE]
counts[db %in% c("genbank", "bold", "pooled") & is.na(n_na) & n == 0, n_na := 0]
band <- function(n) {
  b <- cv$record_bands
  as.character(cut(n, c(-Inf, b - 0.5, Inf),
                   labels = c("0", paste0(b[-length(b)], "-", b[-1] - 1), paste0(b[length(b)], "+"))))
}
counts[, band := band(n)]

# Primer results per entry ---------------------------------------------------------------------
message("Reading primer check results...")
pcs <- fread(proc("primer_check_sequences.csv.gz"),
             select = c("database", "search_name", "seq_id", "poor_alignment", "pair_id",
                        "amplicon_covered", "f_scored", "f_mm", "f_mm_3p",
                        "r_scored", "r_mm", "r_mm_3p"))
# record key for de-duplication across databases (BOLD: process ID -> GenBank accession)
pcs[, key := strip_version(seq_id)]
pcs[database == "bold", key := bold_key$key[match(seq_id, bold_key$processid)]]
pcs[database == "bold" & is.na(key), key := seq_id]

pairs <- fread(file.path(path_manual, cfg$manual_files$primers), colClasses = "character")[
  , .(fwd = primer[direction == "F"], rev = primer[direction == "R"]), by = .(pair_id, pair_name)]

# Mismatch profile of each primer over all scored sequences (de-duplicated across
# databases and search names), for script 08
prim_long <- rbind(
  merge(pcs[f_scored == TRUE, .(pair_id, key, mm = f_mm, mm3p = f_mm_3p)],
        pairs[, .(pair_id, primer = fwd)], by = "pair_id")[, direction := "F"],
  merge(pcs[r_scored == TRUE, .(pair_id, key, mm = r_mm, mm3p = r_mm_3p)],
        pairs[, .(pair_id, primer = rev)], by = "pair_id")[, direction := "R"])
prim_long <- unique(prim_long, by = c("primer", "key"))
profiles <- prim_long[, .(n_scored = .N, n_0 = sum(mm == 0), n_1_2 = sum(mm %between% c(1, 2)),
                          n_3_4 = sum(mm %between% c(3, 4)), n_gt4 = sum(mm > 4),
                          n_3prime = sum(mm3p, na.rm = TRUE)), by = .(primer, direction)]
write_out(as_tibble(profiles), proc("primer_mismatch_profiles.csv"))
rm(prim_long)

ep <- merge(scope_names, pcs, by = "search_name", allow.cartesian = TRUE)
rm(pcs); invisible(gc())
# one row per entry x scope x pair x record (a record sampled under two names or from two
# databases is counted once)
ep <- unique(ep, by = c("taxon_id", "scope", "pair_id", "key"))
ok <- vd$max_mismatches_ok
primer_stats <- function(scored, mm, mm3p) {
  n <- sum(scored)
  list(n_scored = n,
       pct_fit = if (n) round(100 * sum(mm[scored] <= ok) / n, 1) else NA_real_,
       pct_3prime = if (n) round(100 * sum(mm3p[scored], na.rm = TRUE) / n, 1) else NA_real_,
       median_mm = if (n) as.numeric(median(mm[scored])) else NA_real_)
}
pv <- ep[, c(
  list(n_seqs = .N, n_poor_alignment = sum(poor_alignment),
       n_amplicon_covered = sum(amplicon_covered),
       n_amplicon_genbank = sum(amplicon_covered & database == "genbank"),
       n_amplicon_bold = sum(amplicon_covered & database == "bold"),
       n_amplicon_midori = sum(amplicon_covered & database == "midori")),
  setNames(primer_stats(f_scored, f_mm, f_mm_3p), paste0("f_", c("n_scored", "pct_fit", "pct_3prime", "median_mm"))),
  setNames(primer_stats(r_scored, r_mm, r_mm_3p), paste0("r_", c("n_scored", "pct_fit", "pct_3prime", "median_mm")))
), by = .(taxon_id, scope, pair_id)]
rm(ep); invisible(gc())

rate <- function(n, fit, p3) {
  fifelse(n < vd$min_scored, "not assessable",
          fifelse(fit >= vd$good_min_pct & p3 < vd$good_max_pct_3prime, "good",
                  fifelse(fit >= vd$moderate_min_pct, "moderate", "poor")))
}
lv <- c("good", "moderate", "poor", "not assessable")
pv[, `:=`(f_verdict = rate(f_n_scored, f_pct_fit, f_pct_3prime),
          r_verdict = rate(r_n_scored, r_pct_fit, r_pct_3prime))]
pv[, verdict := {
  f <- match(f_verdict, lv); r <- match(r_verdict, lv)
  both <- f < 4 & r < 4
  lv[fifelse(both, pmax(f, r), pmin(f, r))]
}]
pv[, verdict_note := fifelse(verdict == "not assessable", "",
                     fifelse(f_verdict == "not assessable", "reverse primer only",
                     fifelse(r_verdict == "not assessable", "forward primer only", "both primers")))]

# complete grid for entries checked at family level and below (missing = no sequences)
pgrid <- CJ(taxon_id = entries[primer_checked == TRUE & excluded == FALSE, taxon_id],
            scope = c("strict", "broad"), pair_id = pairs$pair_id)
pv <- merge(pgrid, pv, by = c("taxon_id", "scope", "pair_id"), all.x = TRUE)
fill0 <- c("n_seqs", "n_poor_alignment", "n_amplicon_covered", "n_amplicon_genbank",
           "n_amplicon_bold", "n_amplicon_midori", "f_n_scored", "r_n_scored")
for (cn in fill0) set(pv, which(is.na(pv[[cn]])), cn, 0L)
pv[is.na(verdict), `:=`(f_verdict = "not assessable", r_verdict = "not assessable",
                        verdict = "not assessable", verdict_note = "no sequences")]
pv[, amplicon_covered := n_amplicon_covered > 0]
pv <- merge(pv, pairs, by = "pair_id")
pv <- merge(entries[, .(taxon_id, list_name, in_mbss, in_srbc, group)], pv, by = "taxon_id")
setcolorder(pv, c("taxon_id", "list_name", "in_mbss", "in_srbc", "group", "scope", "pair_id",
                  "pair_name", "fwd", "rev", "amplicon_covered", "verdict", "verdict_note"))
setorder(pv, taxon_id, -scope, pair_id)
write_out(as_tibble(pv), proc("primer_verdicts.csv"))

# Coverage by entry (wide) ---------------------------------------------------------------------
wide_counts <- dcast(counts, taxon_id ~ scope + db, value.var = c("n", "n_na", "band", "lower_bound"),
                     sep = "_")
keep <- c("taxon_id",
          unlist(lapply(c("strict", "broad"), function(s) c(
            paste0("n_", s, "_", c(dbs, "pooled")),
            paste0("n_na_", s, "_", c("genbank", "bold", "pooled")),
            paste0("band_", s, "_pooled"),
            paste0("lower_bound_", s, "_pooled")))))
wide_counts <- wide_counts[, ..keep]
amp_wide <- dcast(pv, taxon_id ~ scope + pair_id, value.var = "amplicon_covered", sep = "_")
setnames(amp_wide, -1, paste0("amplicon_", names(amp_wide)[-1]))
ver_wide <- dcast(pv, taxon_id ~ scope + pair_id, value.var = "verdict", sep = "_")
setnames(ver_wide, -1, paste0("verdict_", names(ver_wide)[-1]))
by_entry <- Reduce(function(a, b) merge(a, b, by = "taxon_id", all.x = TRUE),
                   list(entries, wide_counts, amp_wide, ver_wide))
for (s in c("strict", "broad")) {
  set(by_entry, j = paste0("covered_", s), value = by_entry[[paste0("n_", s, "_pooled")]] > 0)
  set(by_entry, j = paste0("covered_na_", s), value = by_entry[[paste0("n_na_", s, "_pooled")]] > 0)
}
setcolorder(by_entry, c("taxon_id", "list_name", "entry_type", "in_mbss", "in_srbc", "rank",
                        "phylum", "class", "order", "group", "excluded", "primer_checked",
                        "covered_strict", "covered_broad", "covered_na_strict", "covered_na_broad"))
by_entry[, ncbi_taxid := NULL]
write_out(as_tibble(by_entry), proc("coverage_by_entry.csv"))

# Summary by list and group (long) -------------------------------------------------------------
inc <- entries[excluded == FALSE]
lists <- rbind(inc[in_mbss == "TRUE", .(taxon_id, list = "MBSS", group)],
               inc[in_srbc == "TRUE", .(taxon_id, list = "SRBC", group)],
               inc[, .(taxon_id, list = "Both lists combined", group)])
lists <- rbind(lists, lists[, .(taxon_id, list, group = "All groups")])
summ_counts <- merge(lists, counts, by = "taxon_id", allow.cartesian = TRUE)
s1 <- summ_counts[, .(n_entries = uniqueN(taxon_id), n = sum(n > 0)),
                  by = .(list, group, scope, database = db)][, measure := "has COI records"]
s2 <- summ_counts[db %in% c("genbank", "bold", "pooled"),
                  .(n_entries = uniqueN(taxon_id), n = sum(n_na > 0, na.rm = TRUE)),
                  by = .(list, group, scope, database = db)][, measure := "has North American records"]
s3 <- summ_counts[db == "pooled", .(n_entries = uniqueN(taxon_id), n = .N),
                  by = .(list, group, scope, database = db, level = band)][, measure := "record band (pooled)"]
summ_pv <- merge(lists, pv[, .(taxon_id, scope, pair_name, amplicon_covered, verdict)],
                 by = "taxon_id", allow.cartesian = TRUE)
s4 <- summ_pv[, .(n_entries = uniqueN(taxon_id), n = sum(amplicon_covered)),
              by = .(list, group, scope, pair = pair_name)][, measure := "amplicon covered (pooled)"]
s5 <- summ_pv[, .(n_entries = uniqueN(taxon_id), n = .N),
              by = .(list, group, scope, pair = pair_name, level = verdict)][, measure := "primer verdict"]
# denominators for bands and verdicts: all entries in that list/group/scope
s3[, n_entries := sum(n), by = .(list, group, scope)]
s5[, n_entries := sum(n), by = .(list, group, scope, pair)]
summ <- rbind(s1, s2, s3, s4, s5, fill = TRUE)
summ[, pct := round(100 * n / n_entries, 1)]
setcolorder(summ, c("list", "group", "scope", "measure", "database", "pair", "level",
                    "n_entries", "n", "pct"))
setorder(summ, list, group, -scope, measure, database, pair, level)
write_out(as_tibble(summ), proc("coverage_summary.csv"))

# Gaps --------------------------------------------------------------------------------------------
gap_rows <- list(
  by_entry[excluded == FALSE & !covered_strict, .(taxon_id, gap = "no COI records (strict)")],
  by_entry[excluded == FALSE & !covered_broad, .(taxon_id, gap = "no COI records (broad)")],
  by_entry[excluded == FALSE & covered_strict & !covered_na_strict,
           .(taxon_id, gap = "no North American records (strict)")],
  pv[amplicon_covered == FALSE, .(taxon_id, gap = paste0("no amplicon coverage: ", pair_name,
                                                         " (", scope, ")"))])
gaps <- merge(rbindlist(gap_rows),
              entries[, .(taxon_id, list_name, in_mbss, in_srbc, rank, group)], by = "taxon_id")
setcolorder(gaps, c("taxon_id", "list_name", "in_mbss", "in_srbc", "rank", "group", "gap"))
setorder(gaps, gap, group, list_name)
write_out(as_tibble(gaps), proc("gaps.csv"))

# Console summary -----------------------------------------------------------------------------------
message("\nCoverage summary (entries, excluding ", sum(entries$excluded), " bycatch exclusions)")
for (l in c("MBSS", "SRBC")) {
  x <- summ[list == l & group == "All groups" & measure == "has COI records" & database == "pooled"]
  y <- summ[list == l & group == "All groups" & measure == "has North American records" & database == "pooled"]
  message(sprintf("  %s: %d entries | COI records: strict %d (%.0f%%), broad %d (%.0f%%) | North American (strict): %d (%.0f%%)",
                  l, x[scope == "strict", n_entries], x[scope == "strict", n], x[scope == "strict", pct],
                  x[scope == "broad", n], x[scope == "broad", pct], y[scope == "strict", n], y[scope == "strict", pct]))
}
message("  Entries with no COI records (strict): ",
        paste(by_entry[excluded == FALSE & !covered_strict, list_name], collapse = ", "))
