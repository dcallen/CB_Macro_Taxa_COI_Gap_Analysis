# 04_bold_snapshot.R -------------------------------------------------------------
# Extracts COI reference records from a BOLD public data package (quarterly
# snapshot) for every search name produced by script 02.
#
# The snapshot is one very large table (~35 GB unpacked) inside a .tar.gz in
# Data/Raw. It is read in a single streaming pass, straight out of the archive,
# without unpacking it to disk. During that pass the script:
#   - keeps only COI-5P records from Animalia (marker set in config.yml)
#   - matches each record's taxonomy (phylum ... genus, incl. subfamily and tribe)
#     to the search names, by exact name in the matching rank column
#   - counts records, North American records and BINs for every search name
#     (including orders and classes, which get counts only)
#   - saves record details for entries at family level and below
#   - keeps a random sample of up to max_seqs_per_taxon sequences per search name
#     for the primer check (reservoir sampling, fixed seed), so not every sequence
#     has to be stored
# The pass takes a while (roughly 30-60 min) but runs once: its results are cached
# in Data/Downloads/bold/ and reused until the snapshot in config.yml changes.
#
# Outputs:
#   Data/Processed/bold_counts.csv       records, North American records, BINs per search name
#   Data/Processed/bold_records.csv      one row per search name x record (family level and
#                                        below); gitignored because of its size
#   Data/Downloads/bold/sample_fasta/    sampled sequences for script 06
#   Data/Downloads/bold/pass_log.txt     snapshot, date, lines read, records kept

source("Scripts/00_setup.R")

if (!requireNamespace("data.table", quietly = TRUE)) {
  stop('Install data.table: install.packages("data.table")')
}
suppressPackageStartupMessages(library(data.table))

bd <- cfg$databases$bold
pc <- cfg$primer_check
snapshot <- file.path(path_raw, bd$snapshot_file)
if (!file.exists(snapshot)) stop("BOLD snapshot not found: ", snapshot)

dir_bold <- file.path(path_downloads, "bold")
dir.create(file.path(dir_bold, "sample_fasta"), recursive = TRUE, showWarnings = FALSE)
tag <- tools::file_path_sans_ext(tools::file_path_sans_ext(bd$snapshot_file))  # e.g. BOLD_Public.02-Oct-2026
subset_file <- file.path(dir_bold, paste0(tag, "_subset.tsv"))
counts_file <- file.path(dir_bold, paste0(tag, "_counts.csv"))
done_file   <- file.path(dir_bold, paste0(tag, "_pass_done.txt"))

rank_cols <- c("phylum", "class", "order", "family", "subfamily", "tribe", "genus")
keep_cols <- c("processid", "bin_uri", "kingdom", rank_cols, "species", "identification_rank",
               "country/ocean", "province/state", "coord", "collection_date_start",
               "nuc_basecount", "insdc_acs", "marker_code", "sequence_upload_date")
na_countries <- unlist(cfg$geography$countries)

# Search names ------------------------------------------------------------------------
search_names <- read_csv(file.path(path_processed, "search_names.csv"),
                         col_types = cols(.default = "c"))
crosswalk <- read_csv(file.path(path_processed, "name_crosswalk.csv"),
                      col_types = cols(.default = "c"))
names_tbl <- search_names |>
  left_join(select(crosswalk, unit_id, primer_check), by = "unit_id") |>
  group_by(search_name) |>
  summarise(eligible = any(primer_check == "TRUE"), .groups = "drop")
all_names <- names_tbl$search_name
eligible_names <- names_tbl$search_name[names_tbl$eligible]

# Streaming pass ------------------------------------------------------------------------
if (!file.exists(done_file)) {
  message("Streaming ", bd$snapshot_file, " (one pass; this takes a while)...")
  t0 <- Sys.time()
  con <- pipe(paste("tar -xzOf", shQuote(snapshot), shQuote(bd$snapshot_member)), "r")
  header <- strsplit(readLines(con, n = 1), "\t", fixed = TRUE)[[1]]
  stopifnot(all(c(keep_cols, "nuc") %in% header))

  # running totals per search name
  n_total <- setNames(integer(length(all_names)), all_names)
  n_na    <- n_total
  bins    <- setNames(vector("list", length(all_names)), all_names)
  # reservoir samples (eligible names only)
  K <- pc$max_seqs_per_taxon
  res_seen <- setNames(integer(length(eligible_names)), eligible_names)
  res_id   <- setNames(vector("list", length(eligible_names)), eligible_names)
  res_seq  <- res_id
  set.seed(pc$seed)

  if (file.exists(subset_file)) file.remove(subset_file)
  lines_read <- 0; rows_kept <- 0; bad_rows <- 0; first <- TRUE
  marker_pat <- paste0("\t", bd$marker, "\t")

  repeat {
    lines <- readLines(con, n = bd$chunk_lines, warn = FALSE)
    if (length(lines) == 0) break
    lines_read <- lines_read + length(lines)
    # cheap text pre-filter before parsing: right marker and kingdom
    lines <- lines[grepl(marker_pat, lines, fixed = TRUE) &
                   grepl("\tAnimalia\t", lines, fixed = TRUE)]
    if (length(lines) == 0) next

    dt <- data.table::fread(text = c(paste(header, collapse = "\t"), lines),
                            sep = "\t", quote = "", colClasses = "character",
                            na.strings = c("", "None"), fill = TRUE, showProgress = FALSE)
    ok <- dt$marker_code %in% bd$marker & dt$kingdom %in% "Animalia"
    bad_rows <- bad_rows + sum(is.na(dt$marker_code))
    dt <- dt[ok]
    if (nrow(dt) == 0) next

    # which search names each record matches (any rank column)
    hit_any <- rep(FALSE, nrow(dt)); hit_elig <- hit_any
    is_na_country <- dt[["country/ocean"]] %in% na_countries
    for (rc in rank_cols) {
      v <- dt[[rc]]
      m <- v %in% all_names
      if (!any(m)) next
      hit_any <- hit_any | m
      tb <- table(v[m]);            n_total[names(tb)] <- n_total[names(tb)] + as.integer(tb)
      tb <- table(v[m & is_na_country])
      if (length(tb)) n_na[names(tb)] <- n_na[names(tb)] + as.integer(tb)
      sel <- m & !is.na(dt$bin_uri)
      if (any(sel)) {
        by_name <- split(dt$bin_uri[sel], v[sel])
        for (nm in names(by_name)) bins[[nm]] <- union(bins[[nm]], by_name[[nm]])
      }
      e <- v %in% eligible_names
      hit_elig <- hit_elig | e
      # reservoir sampling of sequences, in file order (reproducible with the seed)
      for (nm in unique(v[e])) {
        idx <- which(v == nm)
        for (i in idx) {
          res_seen[nm] <- res_seen[nm] + 1L
          n <- res_seen[nm]
          if (n <= K) {
            res_id[[nm]][n] <- dt$processid[i]; res_seq[[nm]][n] <- dt$nuc[i]
          } else {
            j <- sample.int(n, 1)
            if (j <= K) { res_id[[nm]][j] <- dt$processid[i]; res_seq[[nm]][j] <- dt$nuc[i] }
          }
        }
      }
    }

    keep <- dt[hit_elig, ..keep_cols]
    if (nrow(keep)) {
      data.table::fwrite(keep, subset_file, sep = "\t", append = !first, col.names = first)
      first <- FALSE
      rows_kept <- rows_kept + nrow(keep)
    }
    if (lines_read %% (bd$chunk_lines * 10) == 0) {
      message("  ", format(lines_read, big.mark = ","), " lines read, ",
              format(rows_kept, big.mark = ","), " records kept (",
              round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
    }
  }
  close(con)

  # Save pass results
  counts <- tibble(search_name = all_names,
                   n_records = as.integer(n_total[all_names]),
                   n_north_america = as.integer(n_na[all_names]),
                   n_bins = map_int(bins[all_names], length))
  write_csv(counts, counts_file, na = "")
  for (nm in eligible_names) {
    if (res_seen[nm] == 0) next
    writeLines(paste0(">", res_id[[nm]], " ", nm, "\n", toupper(gsub("-", "", res_seq[[nm]]))),
               file.path(dir_bold, "sample_fasta", paste0(str_replace_all(nm, "[^A-Za-z0-9]+", "_"),
                                                          ".fasta")))
  }
  writeLines(c(
    paste("Snapshot:", bd$snapshot_file, "| snapshot date:", bd$snapshot_date),
    paste("Pass run:", format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
    paste("Lines read:", lines_read, "| records kept (family level and below):", rows_kept,
          "| unparseable rows:", bad_rows),
    paste("Marker:", bd$marker, "| kingdom: Animalia | seed:", pc$seed,
          "| sequences sampled per name:", K),
    paste("Minutes:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1))
  ), done_file)
  file.copy(done_file, file.path(dir_bold, "pass_log.txt"), overwrite = TRUE)
  message("Pass finished: ", format(rows_kept, big.mark = ","), " records kept")
} else {
  message("Using cached BOLD pass (", basename(done_file), "). Delete it to rerun.")
}

# Outputs ---------------------------------------------------------------------------
counts <- read_csv(counts_file, col_types = cols(.default = "c")) |>
  mutate(across(starts_with("n_"), as.integer)) |>
  left_join(names_tbl, by = "search_name") |>
  rename(stage2_eligible = eligible) |>
  mutate(snapshot = bd$snapshot_file, snapshot_date = bd$snapshot_date)
write_out(counts, file.path(path_processed, "bold_counts.csv"))

# One row per search name x record, for entries at family level and below
subset <- data.table::fread(subset_file, sep = "\t", quote = "", colClasses = "character",
                            na.strings = c("", "None"), showProgress = FALSE)
records <- map(rank_cols, function(rc) {
  s <- subset[subset[[rc]] %in% eligible_names]
  if (nrow(s) == 0) return(NULL)
  s[, `:=`(search_name = s[[rc]], matched_rank = rc)]
}) |>
  data.table::rbindlist(fill = TRUE)
data.table::setcolorder(records, c("search_name", "matched_rank"))
data.table::fwrite(records, file.path(path_processed, "bold_records.csv"))
message("Wrote ", format(nrow(records), big.mark = ","), " rows -> ",
        file.path(path_processed, "bold_records.csv"))

message("\nBOLD summary (", bd$snapshot_file, ")")
message("  Search names with records: ", sum(counts$n_records > 0), " of ", nrow(counts))
message("  Records for entries at family level and below: ",
        format(n_distinct(records$processid), big.mark = ","))
