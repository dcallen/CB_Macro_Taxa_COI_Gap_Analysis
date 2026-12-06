# 03_download_genbank.R ------------------------------------------------------------
# Counts and downloads COI reference records from the NCBI Nucleotide database
# (GenBank) for every search name produced by script 02.
#
# Stage 1 (always): number of records matching the COI search for each search name.
# Stage 2 (when stage2: true in config.yml): for entries at family level and below,
#   downloads the full records (or, above stage2_max_records, a random sample of
#   that many records spread through the result list), extracts the COI feature (CDS if annotated,
#   otherwise gene), keeps features >= min_feature_length, records metadata, and
#   saves a random sample of up to max_seqs_per_taxon sequences for script 06.
#
# Search: the terms in config.yml (COI, CO1, COX1, "cytochrome c oxidase subunit I")
# in all record fields, restricted by NCBI taxon ID (with child taxa) when the
# search name is an NCBI scientific name, otherwise by organism name within Metazoa.
#
# Everything is cached in Data/Downloads/genbank/ (one file per search name), so
# reruns skip names already done. Every query is logged with its exact search
# string, date and record count.
#
# Outputs:
#   Data/Processed/genbank_counts.csv     stage 1: records per search name
#   Data/Processed/genbank_records.csv    stage 2: one row per retained COI feature
#   Data/Processed/genbank_stage2_summary.csv  stage 2: per search name, whether it was
#                                         downloaded in full or sampled, and counts
#   Data/Downloads/genbank/sample_fasta/  stage 2: sampled sequences for script 06
#
# Requires an NCBI API key (ENTREZ_KEY in .Renviron) for full speed.

source("Scripts/00_setup.R")
source("Scripts/functions_names.R")
source("Scripts/functions_genbank.R")

for (p in c("rentrez", "xml2")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Install ", p, ": install.packages(\"", p, "\")")
}

gb <- cfg$databases$genbank
dir_gb <- file.path(path_downloads, "genbank")
dir.create(file.path(dir_gb, "records"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(dir_gb, "sample_fasta"), recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(dir_gb, "query_log.csv")

log_query <- function(search_name, stage, term, count) {
  row <- tibble(search_name, stage, term, count, query_time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  write_csv(row, log_file, append = file.exists(log_file), na = "")
}

if (!nzchar(Sys.getenv(gb$api_key_env))) {
  message("No NCBI API key found: requests will be limited to 3 per second.")
}

# Search names and which entries they belong to ------------------------------------------
search_names <- read_csv(file.path(path_processed, "search_names.csv"),
                         col_types = cols(.default = "c"))
crosswalk <- read_csv(file.path(path_processed, "name_crosswalk.csv"),
                      col_types = cols(.default = "c"))

# A search name gets stage 2 if any entry it belongs to is eligible for the primer check
names_tbl <- search_names |>
  left_join(select(crosswalk, unit_id, primer_check), by = "unit_id") |>
  group_by(search_name) |>
  summarise(stage2_eligible = any(primer_check == "TRUE"), .groups = "drop")

taxids <- taxids_for_names(names_tbl$search_name, resolved = resolved_taxids(crosswalk))
names_tbl <- names_tbl |>
  left_join(taxids, by = "search_name") |>
  mutate(method = case_when(is.na(taxid) ~ "organism name within Metazoa",
                            resolved ~ "NCBI taxon ID (chosen in script 02 among homonyms)",
                            TRUE ~ "NCBI taxon ID"),
         term = pmap_chr(list(search_name, taxid), build_query,
                         search_terms = unlist(gb$search_terms)))

# Stage 1: counts ---------------------------------------------------------------------------
counts_cache <- file.path(dir_gb, "counts_cache.csv")
cached <- if (file.exists(counts_cache)) read_csv(counts_cache, col_types = cols(.default = "c")) else
  tibble(term = character(), n_records = character(), query_date = character())
todo <- filter(names_tbl, !term %in% cached$term)

if (nrow(todo) > 0) {
  message("Stage 1: counting records for ", nrow(todo), " search names (",
          nrow(names_tbl) - nrow(todo), " cached)")
  for (i in seq_len(nrow(todo))) {
    res <- with_retry(\() rentrez::entrez_search(db = "nuccore", term = todo$term[i], retmax = 0))
    row <- tibble(term = todo$term[i], n_records = as.character(res$count),
                  query_date = as.character(Sys.Date()))
    write_csv(row, counts_cache, append = file.exists(counts_cache), na = "")
    log_query(todo$search_name[i], "1 (count)", todo$term[i], res$count)
    if (i %% 100 == 0) message("  ", i, " / ", nrow(todo))
  }
  cached <- read_csv(counts_cache, col_types = cols(.default = "c"))
}

counts <- names_tbl |>
  left_join(distinct(cached, term, .keep_all = TRUE), by = "term") |>
  mutate(n_records = as.integer(n_records)) |>
  select(search_name, method, taxid, term, n_records, query_date, stage2_eligible)
write_out(counts, file.path(path_processed, "genbank_counts.csv"))

message("\nStage 1 summary")
message("  Search names: ", nrow(counts), " | with any records: ", sum(counts$n_records > 0, na.rm = TRUE))
message("  Records to download in stage 2 (family level and below, upper bound): ",
        format(sum(counts$n_records[counts$stage2_eligible], na.rm = TRUE), big.mark = ","))
message("  Largest stage 2 search names:")
print(counts |> filter(stage2_eligible) |> arrange(desc(n_records)) |>
        select(search_name, n_records) |> head(15))

if (!isTRUE(gb$stage2)) {
  message("\nStage 2 is off (stage2: false in config.yml). Review the counts above, then set it to true.")
} else {

# Stage 2: records -------------------------------------------------------------------------
pc <- cfg$primer_check
stage2 <- filter(counts, stage2_eligible, n_records > 0)
message("\nStage 2: downloading records for ", nrow(stage2), " search names")

for (i in seq_len(nrow(stage2))) {
  nm <- stage2$search_name[i]
  out_csv <- file.path(dir_gb, "records", paste0(safe_name(nm), ".csv"))
  summ_file <- file.path(dir_gb, "records", paste0(safe_name(nm), ".summary"))
  if (file.exists(out_csv)) {                         # already done, unless the query changed
    old_summ <- if (file.exists(summ_file)) read_csv(summ_file, col_types = cols(.default = "c")) else NULL
    old_term <- if ("term" %in% names(old_summ)) old_summ$term else NULL
    redo <- if (!is.null(old_term)) !identical(old_term, stage2$term[i]) else
      grepl("script 02", stage2$method[i])            # summaries from before terms were saved
    if (!redo) next
    message("  ", nm, ": search changed, downloading again")
  }

  # Batches are saved as they arrive, so an interrupted download resumes
  part_dir <- file.path(dir_gb, "records", paste0(safe_name(nm), "_parts"))
  dir.create(part_dir, showWarnings = FALSE)
  hist <- with_retry(\() rentrez::entrez_search(db = "nuccore", term = stage2$term[i],
                                                use_history = TRUE, retmax = 0))
  log_query(nm, "2 (records)", stage2$term[i], hist$count)

  # Full download up to the cap; above it, a random sample of non-overlapping batches
  # spread through the result list (GenBank returns records roughly by date, so one
  # contiguous block would be biased toward one period).
  sampled <- hist$count > gb$stage2_max_records
  if (sampled) {
    bsize <- gb$sample_batch_size
    block_starts <- seq(0, hist$count - 1, by = bsize)
    set.seed(pc$seed)
    starts <- sort(sample(block_starts, min(length(block_starts),
                                            ceiling(gb$stage2_max_records / bsize))))
  } else {
    bsize <- gb$fetch_batch_size
    starts <- seq(0, hist$count - 1, by = bsize)
  }
  message("  [", i, "/", nrow(stage2), "] ", nm, ": ", format(hist$count, big.mark = ","),
          " records", if (sampled) paste0(" (sampling ", length(starts) * bsize, ")") else "",
          " in ", length(starts), " batches")

  for (s in starts) {
    part <- file.path(part_dir, sprintf("batch_%09d.csv", s))
    if (file.exists(part)) next
    xml <- with_retry(\() rentrez::entrez_fetch(db = "nuccore", web_history = hist$web_history,
                                                rettype = "gb", retmode = "xml",
                                                retstart = s, retmax = bsize))
    recs <- parse_gbset(xml, feature_names = unlist(gb$feature_names),
                        product_regex = gb$feature_product_regex,
                        min_len = gb$min_feature_length)
    if (nrow(recs) == 0) recs <- tibble(accession = character())
    write_csv(recs, part, na = "")
  }

  recs <- list.files(part_dir, full.names = TRUE) |>
    map(\(f) read_csv(f, col_types = cols(.default = "c"))) |>
    bind_rows() |>
    distinct(accession, .keep_all = TRUE) |>
    mutate(search_name = nm, query_date = as.character(Sys.Date()),
           download_mode = if (sampled) "sampled" else "all",
           n_records_total = hist$count, .before = 1)

  write_csv(tibble(search_name = nm, n_records_total = hist$count,
                   download_mode = if (sampled) "sampled" else "all",
                   n_records_fetched = min(hist$count, length(starts) * bsize),
                   n_coi_features = nrow(recs), query_date = as.character(Sys.Date()),
                   term = stage2$term[i]),
            summ_file, na = "")

  # Random sample (fixed seed per search name) for the primer check in script 06
  set.seed(pc$seed)
  samp <- if (nrow(recs) > pc$max_seqs_per_taxon) {
    recs[sort(sample(nrow(recs), pc$max_seqs_per_taxon)), ]
  } else recs
  write_fasta(samp, file.path(dir_gb, "sample_fasta", paste0(safe_name(nm), ".fasta")))

  write_csv(select(recs, -sequence), out_csv, na = "")   # metadata (sequences kept in FASTA)
  unlink(part_dir, recursive = TRUE)
}

# Combine metadata for all search names
records <- list.files(file.path(dir_gb, "records"), pattern = "\\.csv$", full.names = TRUE) |>
  map(\(f) read_csv(f, col_types = cols(.default = "c"))) |>
  bind_rows()
write_out(records, file.path(path_processed, "genbank_records.csv"))
summ <- list.files(file.path(dir_gb, "records"), pattern = "\\.summary$", full.names = TRUE) |>
  map(\(f) read_csv(f, col_types = cols(.default = "c"))) |>
  bind_rows()
write_out(summ, file.path(path_processed, "genbank_stage2_summary.csv"))
message("Sampled (more than ", gb$stage2_max_records, " records): ",
        sum(summ$download_mode == "sampled"), " search names")
message("Stage 2: ", format(nrow(records), big.mark = ","), " COI features from ",
        n_distinct(records$accession), " records")
}
