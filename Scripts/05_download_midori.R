# 05_download_midori.R ------------------------------------------------------------
# Counts MIDORI2 COI reference sequences for every search name produced by script 02,
# and saves a random sample of sequences per search name for the primer check.
#
# MIDORI2 is a curated set of metazoan (and other eukaryote) mitochondrial sequences
# taken from GenBank, with NCBI taxonomy. The release used is downloaded once by hand
# from Zenodo and put in Data/Raw, still zipped (see README and config.yml). This
# script reads two files from inside the zip:
#   ...CO1_QIIME.taxon.gz   one line per sequence: ID <tab> k__...;p__...;...;s__...
#   ...CO1_QIIME.fasta.gz   the sequences
# Each taxonomy level is "Name_taxid" (NCBI taxon ID). Where NCBI has no taxon at a
# level, MIDORI fills it with a placeholder such as "order_Vannellidae_95227"; those
# placeholder names are treated as blank.
#
# Matching follows the GenBank search in script 03:
#   - a search name that is a single metazoan NCBI taxon is matched by taxon ID, so a
#     record counts if that ID appears anywhere in its lineage (child taxa included);
#   - MIDORI lineages only carry phylum, class, order, family, genus and species. For
#     other ranks (subfamily, tribe, superfamily, subgenus, species group, ...) the
#     taxon is expanded to its member genera (or species, below genus) in the local
#     NCBI taxonomy, and records of those members are counted;
#   - a search name that is not an NCBI taxon is matched by exact name at any level,
#     among metazoan records only (it rarely matches, since MIDORI uses NCBI names).
#
# MIDORI2 has no collection locality, so there are no North American counts.
#
# Outputs:
#   Data/Processed/midori_counts.csv               sequences, accessions and species per search name
#   Data/Processed/midori_records.csv              one row per search name x sequence (family level
#                                                  and below); gitignored because of its size
#   Data/Processed/midori_genbank_comparison.csv   MIDORI2 vs the GenBank download of script 03
#   Data/Downloads/midori/sample_fasta/            sampled sequences for script 06
#   Data/Downloads/midori/midori_log.txt           release, files, counts, date

source("Scripts/00_setup.R")
source("Scripts/functions_names.R")
source("Scripts/functions_genbank.R")

if (!requireNamespace("data.table", quietly = TRUE)) {
  stop('Install data.table: install.packages("data.table")')
}
suppressPackageStartupMessages(library(data.table))

md <- cfg$databases$midori
pc <- cfg$primer_check
zip_file <- file.path(path_raw, md$zip_file)
if (!file.exists(zip_file)) stop("MIDORI2 zip not found: ", zip_file)

dir_md <- file.path(path_downloads, "midori")
dir.create(file.path(dir_md, "sample_fasta"), recursive = TRUE, showWarnings = FALSE)
levels_md <- c("kingdom", "phylum", "class", "order", "family", "genus", "species")
direct_ranks <- levels_md[-1]                     # NCBI ranks MIDORI lineages carry

# Unzip the two files to a temporary folder (deleted when R closes) -------------------
tmp <- file.path(tempdir(), "midori")
dir.create(tmp, showWarnings = FALSE)
utils::unzip(zip_file, files = c(md$taxon_member, md$fasta_member),
             exdir = tmp, junkpaths = TRUE)
taxon_gz <- file.path(tmp, basename(md$taxon_member))
fasta_gz <- file.path(tmp, basename(md$fasta_member))

# Taxonomy table (parsed once per release, then cached) ---------------------------------
tax_cache <- file.path(dir_md, paste0("midori_", md$release, "_", md$marker, "_taxonomy.rds"))
if (!file.exists(tax_cache)) {
  message("Parsing MIDORI2 taxonomy (", basename(md$taxon_member), ")...")
  tx <- data.table::as.data.table(readr::read_tsv(
    taxon_gz, col_names = c("record_id", "taxonomy"), col_types = "cc",
    quote = "", progress = FALSE))
  tx[, (levels_md) := data.table::tstrsplit(taxonomy, ";", fixed = TRUE, keep = 1:7)]
  tx[, taxonomy := NULL]
  for (lv in levels_md) {
    v <- sub("^[a-z]__", "", tx[[lv]])
    taxid <- suppressWarnings(as.integer(sub("^.*_", "", v)))
    nm <- sub("_[0-9]+$", "", v)
    nm[grepl("^(phylum|class|order|family|genus)_", nm)] <- NA     # placeholder level
    data.table::set(tx, j = paste0(lv, "_taxid"), value = taxid)
    data.table::set(tx, j = lv, value = nm)
  }
  # GenBank accession.version, e.g. "MH535936.1" from "MH535936.1.<1.>890"
  tx[, accession := sub("^([^.]+\\.[0-9]+).*$", "\\1", record_id)]
  saveRDS(tx, tax_cache)
} else {
  message("Using cached MIDORI2 taxonomy (", basename(tax_cache), ")")
  tx <- readRDS(tax_cache)
}
if (anyDuplicated(tx$record_id)) warning("Duplicate sequence IDs in the MIDORI2 taxonomy file")

# Metazoan records: phylum is one of the metazoan phyla in NCBI taxonomy
metazoan_phyla <- taxizedb::downstream(33208, db = "ncbi", downto = "phylum",
                                       verbose = FALSE)[[1]]
metazoan_phyla <- as.integer(metazoan_phyla$childtaxa_id)
tx[, metazoan := phylum_taxid %in% metazoan_phyla]
message("MIDORI2 ", md$release, " ", md$marker, ": ",
        format(nrow(tx), big.mark = ","), " sequences, ",
        format(sum(tx$metazoan), big.mark = ","), " metazoan")

# Search names -------------------------------------------------------------------------
search_names <- read_csv(file.path(path_processed, "search_names.csv"),
                         col_types = cols(.default = "c"))
crosswalk <- read_csv(file.path(path_processed, "name_crosswalk.csv"),
                      col_types = cols(.default = "c"))
names_tbl <- search_names |>
  left_join(select(crosswalk, unit_id, primer_check), by = "unit_id") |>
  group_by(search_name) |>
  summarise(stage2_eligible = any(primer_check == "TRUE"), .groups = "drop")

# Same rule as script 03: a single metazoan NCBI taxon with exactly this name
taxids <- taxids_for_names(names_tbl$search_name, resolved = resolved_taxids(crosswalk)) |>
  select(search_name, taxid)
ranks <- ncbi_lineages(taxids$taxid) |> select(taxid = id, ncbi_rank)
names_tbl <- names_tbl |>
  left_join(taxids, by = "search_name") |>
  left_join(ranks, by = "taxid") |>
  mutate(match_method = case_when(
    is.na(taxid)                 ~ "name (not an NCBI taxon)",
    ncbi_rank %in% direct_ranks  ~ "NCBI taxon ID",
    TRUE                         ~ "NCBI taxon ID, via member taxa"
  ))

# Expand taxa at ranks MIDORI does not carry to their member genera (or species)
expand_ids <- function(id, rank) {
  below_genus <- rank %in% c("subgenus", "species group", "species subgroup", "section",
                             "series")
  downto <- if (below_genus) "species" else "genus"
  d <- tryCatch(taxizedb::downstream(id, db = "ncbi", downto = downto, verbose = FALSE,
                                     ambiguous_nodes = TRUE, ambiguous_species = TRUE)[[1]],
                error = function(e) NULL)
  if (!is.data.frame(d) || nrow(d) == 0) return(integer())
  as.integer(d$childtaxa_id[d$rank == downto])
}
target <- names_tbl |>
  filter(!is.na(taxid)) |>
  mutate(ids = map2(taxid, ncbi_rank, \(id, rk) {
    if (rk %in% direct_ranks) as.integer(id) else expand_ids(id, rk)
  })) |>
  select(search_name, ids) |>
  tidyr::unnest(ids) |>
  rename(taxid = ids) |>
  as.data.table()
names_tbl <- names_tbl |>
  left_join(count(as_tibble(target), search_name, name = "n_member_taxa"), by = "search_name") |>
  mutate(n_member_taxa = if_else(match_method == "NCBI taxon ID, via member taxa",
                                 coalesce(n_member_taxa, 0L), NA_integer_))

# Matching -------------------------------------------------------------------------------
# One row per search name x sequence. A sequence matching a search name at more than one
# level (e.g. a placeholder level repeating a taxon ID) is kept once.
tx[, row := .I]
hits <- list()
for (lv in direct_ranks) {
  id_col <- paste0(lv, "_taxid")
  m <- merge(tx[, .(row, taxid = get(id_col))], target, by = "taxid", allow.cartesian = TRUE)
  if (nrow(m)) hits[[length(hits) + 1]] <- m[, .(search_name, row, matched_level = lv)]
}
name_only <- names_tbl$search_name[names_tbl$match_method == "name (not an NCBI taxon)"]
for (lv in direct_ranks) {
  m <- tx[metazoan == TRUE & get(lv) %in% name_only, .(search_name = get(lv), row)]
  if (nrow(m)) hits[[length(hits) + 1]] <- m[, matched_level := lv]
}
hits <- data.table::rbindlist(hits)
data.table::setorder(hits, search_name, row)
hits <- unique(hits, by = c("search_name", "row"))
hits[, `:=`(accession = tx$accession[row], species_taxid = tx$species_taxid[row])]

counts <- hits[, .(n_records = .N, n_accessions = uniqueN(accession),
                   n_species = uniqueN(species_taxid)), by = search_name]
counts <- names_tbl |>
  left_join(as_tibble(counts), by = "search_name") |>
  mutate(across(c(n_records, n_accessions, n_species), \(x) coalesce(x, 0L)),
         release = md$release, marker = md$marker, variant = md$variant,
         selection = md$selection) |>
  select(search_name, match_method, taxid, ncbi_rank, n_member_taxa, n_records,
         n_accessions, n_species, stage2_eligible, release, marker, variant, selection)
write_out(counts, file.path(path_processed, "midori_counts.csv"))

# Random sample per eligible search name (fixed seed, same as scripts 03 and 04) ----------
eligible <- sort(counts$search_name[counts$stage2_eligible & counts$n_records > 0])
set.seed(pc$seed)
samples <- data.table::rbindlist(lapply(eligible, function(nm) {
  r <- hits$row[hits$search_name == nm]
  if (length(r) > pc$max_seqs_per_taxon) r <- sort(r[sample.int(length(r), pc$max_seqs_per_taxon)])
  data.table(search_name = nm, row = r)
}))

# Stream the FASTA once: sequence lengths for all records, sequences for the samples
message("Reading sequences (", basename(md$fasta_member), ")...")
wanted <- unique(samples$row)
id_to_row <- setNames(tx$row, tx$record_id)
seq_len_all <- integer(nrow(tx))
seq_kept <- character(nrow(tx))
con <- gzfile(fasta_gz, "r")
carry <- character()
repeat {
  chunk <- readLines(con, n = 1e6, warn = FALSE)
  at_end <- length(chunk) == 0
  lines <- c(carry, chunk)
  if (!length(lines)) break
  is_h <- startsWith(lines, ">")
  if (!at_end) {                                  # last record may continue in the next chunk
    last_h <- max(which(is_h))
    carry <- lines[last_h:length(lines)]
    lines <- lines[seq_len(last_h - 1)]
    is_h <- is_h[seq_len(last_h - 1)]
  }
  if (length(lines)) {
    rec <- cumsum(is_h)
    rows <- id_to_row[sub("^>(\\S+).*$", "\\1", lines[is_h])]
    s_rec <- rec[!is_h]
    len <- rowsum(nchar(lines[!is_h]), s_rec, reorder = TRUE)
    seq_len_all[rows[as.integer(rownames(len))]] <- as.integer(len[, 1])
    want <- which(rows %in% wanted)
    if (length(want)) {
      sel <- s_rec %in% want
      sq <- vapply(split(lines[!is_h][sel], s_rec[sel]), paste, character(1), collapse = "")
      seq_kept[rows[as.integer(names(sq))]] <- toupper(gsub("-", "", sq))
    }
  }
  if (at_end) break
}
close(con)

# A FASTA is rewritten only when its content changes, so script 06 rescores only
# the search names whose sample changed
fasta_files <- file.path(dir_md, "sample_fasta", paste0(safe_name(eligible), ".fasta"))
unlink(setdiff(list.files(file.path(dir_md, "sample_fasta"), full.names = TRUE), fasta_files))
for (k in seq_along(eligible)) {
  r <- samples$row[samples$search_name == eligible[k]]
  txt <- unlist(strsplit(paste0(">", tx$accession[r], " ", tx$species[r], "\n", seq_kept[r]), "\n"))
  if (file.exists(fasta_files[k]) && identical(readLines(fasta_files[k]), txt)) next
  writeLines(txt, fasta_files[k])
}

# Records for entries at family level and below ------------------------------------------
elig_names <- counts$search_name[counts$stage2_eligible]
records <- hits[search_name %in% elig_names]
records <- cbind(records[, .(search_name, matched_level, record_id = tx$record_id[row],
                             accession, seq_length = seq_len_all[row])],
                 tx[records$row, .(phylum, class, order, family, genus, species, species_taxid)])
data.table::fwrite(records, file.path(path_processed, "midori_records.csv"))
message("Wrote ", format(nrow(records), big.mark = ","), " rows -> ",
        file.path(path_processed, "midori_records.csv"))

# Comparison with the GenBank download (script 03) ----------------------------------------
# MIDORI2 is built from GenBank, so its sequences should be a subset of GenBank's. For
# search names that script 03 downloaded in full, MIDORI2 accessions missing from that
# download point to records the GenBank search did not find.
gb_counts <- read_csv(file.path(path_processed, "genbank_counts.csv"),
                      col_types = cols(.default = "c")) |>
  transmute(search_name, genbank_n_records = as.integer(n_records))
comparison <- counts |>
  select(search_name, stage2_eligible, midori_n_records = n_records,
         midori_n_accessions = n_accessions) |>
  left_join(gb_counts, by = "search_name")
gb_rec_file <- file.path(path_processed, "genbank_records.csv")
if (file.exists(gb_rec_file)) {
  gb_acc <- data.table::fread(gb_rec_file, select = c("search_name", "accession", "download_mode"),
                              colClasses = "character", showProgress = FALSE)
  gb_acc <- unique(gb_acc)
  gb_mode <- unique(gb_acc[, .(search_name, genbank_download_mode = download_mode)],
                    by = "search_name")
  md_acc <- unique(records[, .(search_name, accession)])
  overlap <- merge(md_acc, gb_acc[, .(search_name, accession, in_gb = TRUE)],
                   by = c("search_name", "accession"), all.x = TRUE)
  overlap <- overlap[, .(midori_in_genbank_download = sum(!is.na(in_gb)),
                         midori_not_in_genbank_download = sum(is.na(in_gb))), by = search_name]
  gb_n <- gb_acc[, .(genbank_n_downloaded = uniqueN(accession)), by = search_name]
  comparison <- comparison |>
    left_join(as_tibble(gb_mode), by = "search_name") |>
    left_join(as_tibble(gb_n), by = "search_name") |>
    left_join(as_tibble(overlap), by = "search_name") |>
    mutate(midori_not_in_genbank_download = if_else(genbank_download_mode %in% "all",
                                                    midori_not_in_genbank_download, NA_integer_))
} else {
  message("genbank_records.csv not found: comparison uses GenBank stage 1 counts only.")
}
write_out(comparison, file.path(path_processed, "midori_genbank_comparison.csv"))

# Log ---------------------------------------------------------------------------------------
writeLines(c(
  paste("MIDORI2 release:", md$release, "| marker:", md$marker, "| variant:", md$variant,
        "| selection:", md$selection, "| DOI:", md$doi),
  paste("Zip:", md$zip_file),
  paste("Files:", md$taxon_member, "|", md$fasta_member),
  paste("Sequences:", nrow(tx), "| metazoan:", sum(tx$metazoan)),
  paste("Search names with sequences:", sum(counts$n_records > 0), "of", nrow(counts)),
  paste("Seed:", pc$seed, "| sequences sampled per name:", pc$max_seqs_per_taxon),
  paste("NCBI taxonomy (taxizedb) used for matching; run:", format(Sys.time(), "%Y-%m-%d %H:%M %Z"))
), file.path(dir_md, "midori_log.txt"))

message("\nMIDORI2 summary (", md$release, ", ", md$marker, ")")
message("  Search names with sequences: ", sum(counts$n_records > 0), " of ", nrow(counts))
message("  Matched through member taxa (subfamily, tribe, ...): ",
        sum(counts$match_method == "NCBI taxon ID, via member taxa" & counts$n_records > 0))
if ("midori_not_in_genbank_download" %in% names(comparison)) {
  message("  MIDORI2 accessions not in the full GenBank downloads: ",
          sum(comparison$midori_not_in_genbank_download, na.rm = TRUE))
}
