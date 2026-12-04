# 06_insilico_primers.R -----------------------------------------------------------
# In silico check of the eight COI primer pairs against the sampled reference
# sequences saved by scripts 03 (GenBank), 04 (BOLD) and 05 (MIDORI2): up to
# max_seqs_per_taxon sequences per search name, for entries at family level and below.
#
# For every sampled sequence the script:
#   1. aligns it to the reference COI gene it matches best (references in config.yml,
#      taken from the MIDORI2 zip), trying the reverse strand and the other references
#      for sequences that align poorly; sequences still below min_identity are flagged
#      and not scored;
#   2. records which part of COI it covers, on Drosophila yakuba numbering;
#   3. for each primer pair, records whether it covers the amplicon (the stretch between
#      the two primers, which a metabarcoding read would be matched on);
#   4. for each primer whose binding site the sequence covers in full, counts mismatches
#      between the primer and the sequence's own bases: a degenerate primer base matches
#      any compatible base, inosine counts as N, an ambiguous base in the sequence (N, R,
#      Y, ...) is counted separately rather than as a mismatch, and an insertion or
#      deletion inside the site counts as a mismatch. A mismatch in the 3 bases at the
#      primer's 3' end is flagged.
# Many sequences are the 658-bp barcode with the Folmer primers trimmed off, so the
# primers at its two ends (LCO1490, fwhF1, jgHCO2198, BR2) can only be scored on longer
# sequences. The summary therefore reports how many sequences could be scored per primer.
#
# Databases are scored separately; pooling across databases is done in script 07.
# Results are cached per database and search name in Data/Downloads/primer_check/, so a
# rerun only redoes search names whose sample changed (or all, if settings change).
#
# Outputs:
#   Data/Processed/primer_positions.csv            primer sites on D. yakuba and on each
#                                                  reference, with mismatches to each reference
#   Data/Processed/primer_check_summary.csv        per database x search name x primer pair
#   Data/Processed/primer_check_sequences.csv.gz   per sequence x primer pair (gitignored)
#   Data/Downloads/primer_check/primer_check_log.txt
#
# Needs the Bioconductor package Biostrings (and pwalign in Bioconductor 3.19 or later):
#   install.packages("BiocManager"); BiocManager::install(c("Biostrings", "pwalign"))

source("Scripts/00_setup.R")
source("Scripts/functions_genbank.R")      # safe_name()

for (p in c("Biostrings", "data.table")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    stop("Install ", p, ": see the header of this script")
  }
}
suppressPackageStartupMessages(library(data.table))
# pairwiseAlignment and friends moved from Biostrings to pwalign in Bioconductor 3.19
pw_pkg <- if (requireNamespace("pwalign", quietly = TRUE)) "pwalign" else "Biostrings"
pw <- function(f) getExportedValue(pw_pkg, f)
pairwise_alignment <- pw("pairwiseAlignment")
aln_pid            <- pw("pid")
aligned_pattern    <- pw("alignedPattern")
aligned_subject    <- pw("alignedSubject")
aln_subject        <- pw("subject")
aligned_to_ref     <- pw("aligned")        # sequence laid out along the whole reference
aln_insertion      <- pw("insertion")
subst_matrix       <- pw("nucleotideSubstitutionMatrix")

pc  <- cfg$primer_check
al  <- pc$alignment
cores <- if (.Platform$OS.type == "windows") 1L else as.integer(pc$cores)
dir_pc <- file.path(path_downloads, "primer_check")
dir.create(dir_pc, recursive = TRUE, showWarnings = FALSE)

# Reference genes ----------------------------------------------------------------------
ref_tbl <- bind_rows(lapply(pc$references, as_tibble))
ref_file <- file.path(dir_pc, "coi_references.fasta")
read_refs <- function(f) {
  r <- Biostrings::readDNAStringSet(f)
  names(r) <- sub(" .*$", "", names(r))
  r
}
refs <- if (file.exists(ref_file)) read_refs(ref_file) else NULL
if (is.null(refs) || !setequal(names(refs), ref_tbl$record_id)) {
  message("Extracting reference genes from the MIDORI2 zip...")
  md <- cfg$databases$midori
  tmp <- file.path(tempdir(), "midori")
  dir.create(tmp, showWarnings = FALSE)
  utils::unzip(file.path(path_raw, md$zip_file), files = md$fasta_member,
               exdir = tmp, junkpaths = TRUE)
  con <- gzfile(file.path(tmp, basename(md$fasta_member)), "r")
  keep <- character(); on <- FALSE
  repeat {
    lines <- readLines(con, n = 1e6, warn = FALSE)
    if (!length(lines)) break
    is_h <- startsWith(lines, ">")
    hit <- sub("^>(\\S+).*$", "\\1", lines[is_h]) %in% ref_tbl$record_id
    # each line belongs to the header above it (lines before the first header continue
    # the last record of the previous chunk)
    hk <- c(on, hit)
    keep <- c(keep, lines[hk[cumsum(is_h) + 1]])
    on <- hk[length(hk)]
  }
  close(con)
  writeLines(keep, ref_file)
  refs <- read_refs(ref_file)
  missing_refs <- setdiff(ref_tbl$record_id, names(refs))
  if (length(missing_refs)) stop("Reference records not found in MIDORI2: ",
                                 paste(missing_refs, collapse = ", "))
}
refs <- refs[ref_tbl$record_id]
num_ref <- pc$numbering_reference
smat <- subst_matrix(match = al$match, mismatch = al$mismatch, baseOnly = FALSE)
align <- function(patterns, subject, type = al$type) {
  pairwise_alignment(patterns, subject, type = type, substitutionMatrix = smat,
                     gapOpening = al$gap_opening, gapExtension = al$gap_extension)
}

# Primers --------------------------------------------------------------------------------
primers_raw <- read_csv(file.path(path_manual, cfg$manual_files$primers),
                        col_types = cols(.default = "c"))
inosine <- pc$inosine_as
# Primer as it reads on the + (coding) strand: forward as is, reverse complemented
plus_strand <- function(seq, direction) {
  s <- gsub("I", inosine, toupper(seq))
  if (direction == "R") s <- as.character(Biostrings::reverseComplement(Biostrings::DNAString(s)))
  s
}
primers <- primers_raw |>
  distinct(primer, direction, sequence_5to3) |>
  mutate(plus = map2_chr(sequence_5to3, direction, plus_strand), len = nchar(plus))
# allowed[i, b]: primer base i is compatible with nucleotide b (A, C, G, T)
nt <- c("A", "C", "G", "T")
allowed_matrix <- function(plus) {
  t(vapply(strsplit(plus, "")[[1]], function(b) {
    nt %in% strsplit(Biostrings::IUPAC_CODE_MAP[[b]], "")[[1]]
  }, logical(4)))
}
allowed <- setNames(lapply(primers$plus, allowed_matrix), primers$primer)

# Mismatches of a primer against bases at its site (+ strand, 5'->3' of the + strand)
score_site <- function(bases, n_ins, pr, direction) {
  a <- allowed[[pr]]
  idx <- match(bases, nt)
  is_gap <- bases == "-"
  amb <- is.na(idx) & !is_gap
  mm_pos <- is_gap
  ok <- !is.na(idx)
  mm_pos[ok] <- !a[cbind(which(ok), idx[ok])]
  L <- length(bases)
  # 3' end: last bases of a forward primer, first bases (on the + strand) of a reverse one
  w <- if (direction == "F") (L - pc$three_prime_window + 1):L else 1:pc$three_prime_window
  c(mm = sum(mm_pos) + n_ins, mm_3p = any(mm_pos[w]), ambig = sum(amb),
    indel = any(is_gap) || n_ins > 0)
}

# Primer sites on the numbering reference: best-matching position, checked against the
# published amplicon lengths
best_site <- function(plus, ref_seq) {
  s <- strsplit(as.character(ref_seq), "")[[1]]
  a <- allowed_matrix(plus); L <- nrow(a)
  idx <- match(s, nt)
  mm <- vapply(seq_len(length(s) - L + 1), function(i) {
    j <- idx[i:(i + L - 1)]
    sum(is.na(j)) + sum(!a[cbind(seq_len(L)[!is.na(j)], j[!is.na(j)])])
  }, numeric(1))
  c(start = which.min(mm), mm = min(mm))
}
dy <- refs[[num_ref]]
sites_dy <- primers |>
  mutate(site = map(plus, best_site, ref_seq = dy),
         dy_start = map_int(site, \(x) as.integer(x[["start"]])),
         dy_end = dy_start + len - 1L) |>
  select(primer, direction, plus, len, dy_start, dy_end)
pairs <- primers_raw |>
  group_by(pair_id, pair_name) |>
  summarise(fwd = primer[direction == "F"], rev = primer[direction == "R"],
            amplicon_bp_published = as.integer(first(amplicon_bp_published)), .groups = "drop") |>
  left_join(select(sites_dy, fwd = primer, f_end = dy_end), by = "fwd") |>
  left_join(select(sites_dy, rev = primer, r_start = dy_start), by = "rev") |>
  mutate(amplicon_bp_dy = r_start - f_end - 1L)
bad <- filter(pairs, abs(amplicon_bp_dy - amplicon_bp_published) > 6)
if (nrow(bad)) stop("Primer sites on D. yakuba do not give the published amplicon length for: ",
                    paste(bad$pair_name, collapse = ", "))

# Map D. yakuba positions onto each reference (global alignment of each reference to it)
col_maps <- function(ap, as, p_start = 1L, s_start = 1L) {
  ps <- strsplit(ap, "")[[1]]; ss <- strsplit(as, "")[[1]]
  list(p = ifelse(ps != "-", p_start - 1L + cumsum(ps != "-"), NA_integer_),
       s = ifelse(ss != "-", s_start - 1L + cumsum(ss != "-"), NA_integer_),
       pc = ps, sc = ss)
}
ref_maps <- lapply(names(refs), function(id) {
  if (id == num_ref) {
    n <- length(dy); return(list(ref_to_dy = seq_len(n), dy_to_ref = seq_len(n)))
  }
  a <- align(refs[[id]], dy, type = "global")
  m <- col_maps(as.character(aligned_pattern(a)), as.character(aligned_subject(a)))
  ref_to_dy <- integer(length(refs[[id]])); ref_to_dy[m$p[!is.na(m$p)]] <- m$s[!is.na(m$p)]
  dy_to_ref <- integer(length(dy)); dy_to_ref[m$s[!is.na(m$s)]] <- m$p[!is.na(m$s)]
  # fill positions that fall in a gap with the nearest mapped position
  fill <- function(v) { v[v == 0] <- NA; v <- data.table::nafill(v, "locf"); data.table::nafill(v, "nocb") }
  list(ref_to_dy = fill(ref_to_dy), dy_to_ref = fill(dy_to_ref))
})
names(ref_maps) <- names(refs)

# Sites in each reference's own coordinates, plus mismatches of each primer to each reference
sites_ref <- tidyr::expand_grid(record_id = names(refs), primer = sites_dy$primer) |>
  left_join(sites_dy, by = "primer") |>
  mutate(ref_start = map2_int(record_id, dy_start, \(r, p) ref_maps[[r]]$dy_to_ref[p]),
         ref_end   = map2_int(record_id, dy_end, \(r, p) ref_maps[[r]]$dy_to_ref[p]))
sites_ref$mm_to_reference <- pmap_int(sites_ref, function(record_id, primer, direction,
                                                         ref_start, ref_end, len, ...) {
  b <- strsplit(as.character(Biostrings::subseq(refs[[record_id]], ref_start, ref_end)), "")[[1]]
  if (length(b) != len) return(NA_integer_)
  as.integer(score_site(b, 0, primer, direction)[["mm"]])
})
positions_out <- sites_ref |>
  left_join(select(ref_tbl, record_id, reference = name, group), by = "record_id") |>
  mutate(dy_genome_start = dy_start + pc$numbering_genome_offset,
         dy_genome_end = dy_end + pc$numbering_genome_offset) |>
  select(primer, direction, primer_plus_strand = plus, length = len, dy_start, dy_end,
         dy_genome_start, dy_genome_end, reference, group, record_id, ref_start, ref_end,
         mm_to_reference)
write_out(positions_out, file.path(path_processed, "primer_positions.csv"))

# Per reference: site and amplicon (insert) coordinates for each pair
pair_sites <- lapply(names(refs), function(id) {
  s <- filter(sites_ref, record_id == id)
  pairs |>
    left_join(select(s, fwd = primer, f_start = ref_start, f_stop = ref_end), by = "fwd") |>
    left_join(select(s, rev = primer, r_begin = ref_start, r_stop = ref_end), by = "rev") |>
    mutate(ins_start = f_stop + 1L, ins_end = r_begin - 1L)
})
names(pair_sites) <- names(refs)

# Jobs: one per database x search name with a sample FASTA ---------------------------------
search_names <- read_csv(file.path(path_processed, "search_names.csv"), col_types = cols(.default = "c"))
crosswalk <- read_csv(file.path(path_processed, "name_crosswalk.csv"), col_types = cols(.default = "c"))
eligible <- search_names |>
  left_join(select(crosswalk, unit_id, primer_check), by = "unit_id") |>
  group_by(search_name) |>
  summarise(eligible = any(primer_check == "TRUE"), .groups = "drop") |>
  filter(eligible) |>
  pull(search_name)
dbs <- c(genbank = "genbank", bold = "bold", midori = "midori")
jobs <- tidyr::expand_grid(database = names(dbs), search_name = eligible) |>
  mutate(fasta = file.path(path_downloads, dbs[database], "sample_fasta",
                           paste0(safe_name(search_name), ".fasta")),
         cache = file.path(dir_pc, database, paste0(safe_name(search_name), ".rds"))) |>
  filter(file.exists(fasta), file.size(fasta) > 0)
for (d in names(dbs)) dir.create(file.path(dir_pc, d), showWarnings = FALSE)

# Settings that change results: a change reruns every search name
method_version <- "1"   # bump when the scoring code changes, to rescore everything
settings_key <- paste(c(method_version, names(refs), unlist(al), pc$three_prime_window, inosine,
                        unname(tools::md5sum(file.path(path_manual, cfg$manual_files$primers)))),
                      collapse = "|")
key_file <- function(cache) sub("\\.rds$", ".key", cache)
is_current <- function(cache, fasta) {
  if (!file.exists(cache) || !file.exists(key_file(cache)) ||
      file.mtime(cache) < file.mtime(fasta)) return(FALSE)
  identical(readLines(key_file(cache), warn = FALSE), settings_key)
}
jobs$done <- map2_lgl(jobs$cache, jobs$fasta, is_current)

# Scoring one database x search name ---------------------------------------------------------
score_one <- function(database, search_name, fasta, cache) {
  seqs <- Biostrings::readDNAStringSet(fasta)
  seqs <- seqs[Biostrings::width(seqs) > 0]
  ids <- sub(" .*$", "", names(seqs))
  n <- length(seqs)
  # 1. best reference for this search name, from its first few sequences
  first <- seqs[seq_len(min(n, al$n_for_reference_choice))]
  sc <- vapply(names(refs), \(r) mean(BiocGenerics::score(align(first, refs[[r]]))), numeric(1))
  ref_id <- rep(names(refs)[which.max(sc)], n)
  a <- align(seqs, refs[[ref_id[1]]])
  pid <- aln_pid(a, "PID1")
  # Each sequence laid out along the reference: one character per reference position,
  # "-" where the sequence does not reach or has a deletion. Insertions in the sequence
  # are dropped from this layout and handled separately below.
  laid <- as.character(aligned_to_ref(a))
  aln_len <- nchar(gsub("-", "", laid, fixed = TRUE))   # sequence bases aligned to the reference
  has_ins <- S4Vectors::elementNROWS(aln_insertion(a)) > 0
  alns <- vector("list", n)                       # kept only for sequences with insertions
  alns[has_ins] <- lapply(which(has_ins), \(i) a[i])
  strand <- rep("+", n)
  # 2. poorly aligned sequences: try both strands against every reference
  low <- which(pid < al$min_identity | aln_len < al$min_aligned_length)
  for (i in low) {
    cand <- list(`+` = seqs[i], `-` = Biostrings::reverseComplement(seqs[i]))
    best <- NULL
    for (st in names(cand)) for (r in names(refs)) {
      x <- align(cand[[st]], refs[[r]])
      if (is.null(best) || BiocGenerics::score(x) > best$score) {
        best <- list(score = BiocGenerics::score(x), a = x, r = r, st = st)
      }
    }
    pid[i] <- aln_pid(best$a, "PID1")
    laid[i] <- as.character(aligned_to_ref(best$a))
    aln_len[i] <- nchar(gsub("-", "", laid[i], fixed = TRUE))
    has_ins[i] <- S4Vectors::elementNROWS(aln_insertion(best$a)) > 0
    alns[i] <- list(if (has_ins[i]) best$a else NULL)
    ref_id[i] <- best$r; strand[i] <- best$st
  }
  poor <- pid < al$min_identity | aln_len < al$min_aligned_length

  # Insertions (rare in COI): count of inserted bases after each reference position
  insertions_after <- function(x, ref_len) {
    ap <- strsplit(as.character(aligned_pattern(x)), "")[[1]]
    as <- strsplit(as.character(aligned_subject(x)), "")[[1]]
    refpos <- BiocGenerics::start(aln_subject(x)) - 1L + cumsum(as != "-")
    tabulate(refpos[as == "-" & ap != "-"], nbins = ref_len)
  }

  # 3-4. coverage, amplicon and primer sites for each sequence
  out <- vector("list", n)
  for (i in seq_len(n)) {
    base_at <- strsplit(laid[i], "")[[1]]
    ins_after <- if (has_ins[i]) insertions_after(alns[[i]], length(base_at)) else
      integer(length(base_at))
    covered <- which(base_at != "-")
    cov_start <- if (length(covered)) min(covered) else NA_integer_
    cov_end <- if (length(covered)) max(covered) else NA_integer_
    ps <- pair_sites[[ref_id[i]]]
    site <- function(start, stop, pr, dirn) {
      if (poor[i] || is.na(cov_start) || cov_start > start || cov_end < stop) {
        return(c(mm = NA, mm_3p = NA, ambig = NA, indel = NA))
      }
      score_site(base_at[start:stop], sum(ins_after[start:(stop - 1)]), pr, dirn)
    }
    f <- t(mapply(site, ps$f_start, ps$f_stop, ps$fwd, "F"))
    r <- t(mapply(site, ps$r_begin, ps$r_stop, ps$rev, "R"))
    out[[i]] <- data.table(
      seq_id = ids[i], reference = ref_id[i], strand = strand[i], identity = round(pid[i], 1),
      poor_alignment = poor[i],
      cov_start_dy = ref_maps[[ref_id[i]]]$ref_to_dy[cov_start],
      cov_end_dy = ref_maps[[ref_id[i]]]$ref_to_dy[cov_end],
      pair_id = ps$pair_id,
      amplicon_covered = !poor[i] & !is.na(cov_start) & cov_start <= ps$ins_start & cov_end >= ps$ins_end,
      f_scored = !is.na(f[, "mm"]), f_mm = f[, "mm"], f_mm_3p = as.logical(f[, "mm_3p"]),
      f_ambig = f[, "ambig"], f_indel = as.logical(f[, "indel"]),
      r_scored = !is.na(r[, "mm"]), r_mm = r[, "mm"], r_mm_3p = as.logical(r[, "mm_3p"]),
      r_ambig = r[, "ambig"], r_indel = as.logical(r[, "indel"]))
  }
  res <- data.table::rbindlist(out)
  res[, `:=`(database = database, search_name = search_name)]
  data.table::setcolorder(res, c("database", "search_name"))
  saveRDS(res, cache)
  writeLines(settings_key, key_file(cache))
  invisible(nrow(res))
}

todo <- filter(jobs, !done)
message("Primer check: ", nrow(jobs), " database x search name samples (", nrow(todo),
        " to score, ", sum(jobs$done), " cached), using ", cores, " core(s)")
if (nrow(todo)) {
  t0 <- Sys.time()
  run <- function(k) {
    tryCatch({
      score_one(todo$database[k], todo$search_name[k], todo$fasta[k], todo$cache[k])
      NA_character_
    }, error = function(e) paste0(todo$database[k], " / ", todo$search_name[k], ": ",
                                  conditionMessage(e)))
  }
  # in batches, so progress can be reported
  batches <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / (cores * 10)))
  errors <- character()
  for (b in seq_along(batches)) {
    e <- if (cores > 1) {
      unlist(parallel::mclapply(batches[[b]], run, mc.cores = cores, mc.preschedule = FALSE))
    } else unlist(lapply(batches[[b]], run))
    errors <- c(errors, na.omit(e))
    message("  ", max(batches[[b]]), " / ", nrow(todo), " done (",
            round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
  }
  if (length(errors)) {
    warning(length(errors), " samples failed and will be retried on the next run:\n  ",
            paste(head(errors, 20), collapse = "\n  "))
  }
}

# Combine and summarise ----------------------------------------------------------------------
res <- data.table::rbindlist(lapply(jobs$cache[file.exists(jobs$cache)], readRDS))
if (nrow(res) == 0) stop("No samples were scored; see the warnings above.")
data.table::fwrite(res, file.path(path_processed, "primer_check_sequences.csv.gz"))
message("Wrote ", format(nrow(res), big.mark = ","), " rows -> ",
        file.path(path_processed, "primer_check_sequences.csv.gz"))

bin <- function(x) cut(x, c(-Inf, 0, 2, 4, Inf), labels = c("0", "1-2", "3-4", ">4"))
res[, pair_mm := pmax(f_mm, r_mm)]                 # worst of the two primers
summ <- res[, .(
  reference = names(which.max(table(reference))),
  n_seqs = uniqueN(seq_id),
  n_poor_alignment = sum(poor_alignment),
  n_amplicon_covered = sum(amplicon_covered),
  f_n_scored = sum(f_scored),
  f_n_0 = sum(f_mm == 0, na.rm = TRUE), f_n_1_2 = sum(bin(f_mm) == "1-2", na.rm = TRUE),
  f_n_3_4 = sum(bin(f_mm) == "3-4", na.rm = TRUE), f_n_gt4 = sum(f_mm > 4, na.rm = TRUE),
  f_n_3prime = sum(f_mm_3p, na.rm = TRUE), f_median_mm = as.numeric(median(f_mm, na.rm = TRUE)),
  r_n_scored = sum(r_scored),
  r_n_0 = sum(r_mm == 0, na.rm = TRUE), r_n_1_2 = sum(bin(r_mm) == "1-2", na.rm = TRUE),
  r_n_3_4 = sum(bin(r_mm) == "3-4", na.rm = TRUE), r_n_gt4 = sum(r_mm > 4, na.rm = TRUE),
  r_n_3prime = sum(r_mm_3p, na.rm = TRUE), r_median_mm = as.numeric(median(r_mm, na.rm = TRUE)),
  pair_n_scored = sum(f_scored & r_scored),
  pair_n_0 = sum(pair_mm == 0, na.rm = TRUE), pair_n_1_2 = sum(bin(pair_mm) == "1-2", na.rm = TRUE),
  pair_n_3_4 = sum(bin(pair_mm) == "3-4", na.rm = TRUE), pair_n_gt4 = sum(pair_mm > 4, na.rm = TRUE),
  pair_n_3prime = sum((f_mm_3p | r_mm_3p) & f_scored & r_scored, na.rm = TRUE)
), by = .(database, search_name, pair_id)]
summ <- as_tibble(summ) |>
  left_join(select(pairs, pair_id, pair_name, fwd, rev), by = "pair_id") |>
  left_join(select(ref_tbl, reference = record_id, reference_name = name), by = "reference") |>
  relocate(pair_name, fwd, rev, .after = pair_id) |>
  relocate(reference_name, .after = reference)
write_out(summ, file.path(path_processed, "primer_check_summary.csv"))

# Log --------------------------------------------------------------------------------------------
per_primer <- bind_rows(
  as_tibble(res[, .(n = uniqueN(paste(database, seq_id)[f_scored])), by = .(pair_id)]) |>
    left_join(select(pairs, pair_id, primer = fwd), by = "pair_id"),
  as_tibble(res[, .(n = uniqueN(paste(database, seq_id)[r_scored])), by = .(pair_id)]) |>
    left_join(select(pairs, pair_id, primer = rev), by = "pair_id")) |>
  distinct(primer, n)
n_seq <- uniqueN(paste(res$database, res$seq_id))
writeLines(c(
  paste("Primer check run:", format(Sys.time(), "%Y-%m-%d %H:%M %Z"), "| alignment package:", pw_pkg),
  paste("Samples (database x search name):", nrow(jobs), "| sequences:", n_seq,
        "| poorly aligned:", uniqueN(paste(res$database, res$seq_id)[res$poor_alignment])),
  paste("References:", paste(ref_tbl$name, collapse = ", ")),
  paste("Alignment:", paste(names(al), unlist(al), sep = "=", collapse = ", ")),
  "Sequences that cover each primer's site (scored):",
  paste0("  ", per_primer$primer, ": ", per_primer$n)
), file.path(dir_pc, "primer_check_log.txt"))

message("\nPrimer check summary")
message("  Sequences: ", format(n_seq, big.mark = ","), " | poorly aligned: ",
        uniqueN(paste(res$database, res$seq_id)[res$poor_alignment]))
message("  Sequences covering each primer's site:")
for (k in seq_len(nrow(per_primer))) {
  message("    ", per_primer$primer[k], ": ", format(per_primer$n[k], big.mark = ","))
}
