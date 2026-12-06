# functions_genbank.R ------------------------------------------------------------
# Helper functions for 03_download_genbank.R.

# File-safe version of a taxon name (used for cache file names)
safe_name <- function(x) str_replace_all(x, "[^A-Za-z0-9]+", "_")

# Retry a call a few times (GenBank occasionally drops requests)
with_retry <- function(expr_fn, tries = 4, wait = 3) {
  for (i in seq_len(tries)) {
    res <- tryCatch(expr_fn(), error = function(e) e)
    if (!inherits(res, "error")) return(res)
    if (i < tries) Sys.sleep(wait * i)
  }
  stop(conditionMessage(res))
}

# Query building ------------------------------------------------------------------
# COI terms in all record fields, restricted to one taxon:
#   NCBI taxon ID with all child taxa when the name is an NCBI scientific name,
#   otherwise the name itself as an organism, limited to animals.
coi_term <- function(search_terms) {
  paste0("(", paste0('"', search_terms, '"[All Fields]', collapse = " OR "), ")")
}

build_query <- function(search_name, taxid, search_terms) {
  taxon <- if (!is.na(taxid)) {
    paste0("txid", taxid, "[Organism:exp]")
  } else {
    paste0('"', search_name, '"[Organism] AND Metazoa[Organism]')
  }
  paste(taxon, "AND", coi_term(search_terms))
}

# NCBI taxon IDs for search names that are NCBI scientific names of a metazoan taxon.
# A name shared by two or more animal taxa (e.g. Branchiura: an oligochaete genus and a
# crustacean subclass; Simulium: a genus and its subgenus) uses the taxon that script 02
# chose for it (name_crosswalk.csv), when that taxon is one of the candidates. Names
# that remain ambiguous are left to the name search. Column `resolved` is TRUE where
# the taxon came from script 02.
resolved_taxids <- function(crosswalk) {
  crosswalk |>
    filter(!is.na(ncbi_taxid), ncbi_taxid != "", ncbi_name == query_name) |>
    distinct(search_name = query_name, taxid = ncbi_taxid) |>
    group_by(search_name) |>
    filter(n() == 1) |>
    ungroup()
}

taxids_for_names <- function(names, resolved = NULL) {
  cands <- ncbi_candidates(names)
  if (nrow(cands) == 0) {
    return(tibble(search_name = character(), taxid = character(), resolved = logical()))
  }
  lin <- ncbi_lineages(cands$id)
  m <- left_join(cands, lin, by = "id") |>
    filter(is_metazoan, ncbi_name == name) |>
    group_by(search_name = name) |>
    mutate(n_cand = n()) |>
    ungroup()
  single <- m |> filter(n_cand == 1) |> transmute(search_name, taxid = id, resolved = FALSE)
  multi <- m |> filter(n_cand > 1)
  if (!is.null(resolved) && nrow(multi) > 0) {
    from_02 <- multi |>
      inner_join(rename(resolved, chosen = taxid), by = "search_name") |>
      filter(id == chosen) |>
      transmute(search_name, taxid = id, resolved = TRUE)
    single <- bind_rows(single, from_02)
  }
  single
}

# Parsing GenBank XML (GBSeq format) ---------------------------------------------------
xml_txt <- function(node, xpath) {
  v <- xml2::xml_text(xml2::xml_find_first(node, xpath))
  if (length(v) == 0 || is.na(v) || v == "") NA_character_ else v
}

feature_quals <- function(feat) {
  q <- xml2::xml_find_all(feat, "./GBFeature_quals/GBQualifier")
  setNames(xml2::xml_text(xml2::xml_find_first(q, "./GBQualifier_value")),
           xml2::xml_text(xml2::xml_find_first(q, "./GBQualifier_name")))
}

revcomp <- function(s) {
  paste(rev(strsplit(chartr("ACGTRYKMBDHVacgtrykmbdhv", "TGCAYRMKVHDBtgcayrmkvhdb", s),
                     "")[[1]]), collapse = "")
}

# Sequence of a feature from its intervals (handles joins and the complement strand)
feature_sequence <- function(feat, full_seq) {
  ivs <- xml2::xml_find_all(feat, "./GBFeature_intervals/GBInterval")
  if (length(ivs) == 0 || is.na(full_seq)) return(list(seq = NA_character_, start = NA, end = NA))
  from <- as.integer(xml2::xml_text(xml2::xml_find_first(ivs, "./GBInterval_from")))
  to   <- as.integer(xml2::xml_text(xml2::xml_find_first(ivs, "./GBInterval_to")))
  iscomp <- xml2::xml_attr(xml2::xml_find_first(ivs, "./GBInterval_iscomp"), "value") %in% "true"
  ok <- !is.na(from) & !is.na(to)
  from <- from[ok]; to <- to[ok]; iscomp <- iscomp[ok]
  if (length(from) == 0) return(list(seq = NA_character_, start = NA, end = NA))
  parts <- map_chr(seq_along(from), function(i) {
    a <- min(from[i], to[i]); b <- max(from[i], to[i])
    s <- substr(full_seq, a, b)
    if (from[i] > to[i] || iscomp[i]) revcomp(s) else s
  })
  list(seq = toupper(paste(parts, collapse = "")),
       start = min(c(from, to)), end = max(c(from, to)))
}

is_coi_feature <- function(quals, feature_names, product_regex) {
  nm <- c(quals["gene"], quals["product"], quals["gene_synonym"])
  nm <- nm[!is.na(nm)]
  if (length(nm) == 0) return(FALSE)
  any(toupper(str_squish(nm)) %in% toupper(feature_names)) ||
    any(str_detect(str_to_lower(nm), product_regex))
}

# Species / genus / higher from the organism name
taxonomic_resolution <- function(organism) {
  w <- str_split(str_squish(organism), " ")
  map_chr(w, function(v) {
    if (length(v) == 0 || all(is.na(v))) return(NA_character_)
    if (length(v) >= 2 && str_detect(v[2], "^[a-z][a-z-]+$") &&
        !v[2] %in% c("sp", "spp", "cf", "nr", "aff", "gen", "undescribed")) return("species")
    if (str_detect(v[1], "(idae|inae|ini|oidea|ptera|oda|ida)$")) return("higher")
    "genus"
  })
}

last_idae <- function(lineage) {
  map_chr(str_split(coalesce(lineage, ""), ";\\s*"), function(v) {
    f <- v[str_detect(v, "idae$")]
    if (length(f)) f[length(f)] else NA_character_
  })
}

# One GBSeq record -> one row with its COI feature (or NULL if none qualifies).
parse_gbseq <- function(rec, feature_names, product_regex, min_len) {
  full_seq <- xml_txt(rec, "./GBSeq_sequence")
  feats <- xml2::xml_find_all(rec, "./GBSeq_feature-table/GBFeature")
  keys <- xml2::xml_text(xml2::xml_find_first(feats, "./GBFeature_key"))
  quals <- map(feats, feature_quals)

  src <- which(keys == "source")[1]
  sq <- if (!is.na(src)) quals[[src]] else character()
  # NCBI renamed /country to /geo_loc_name in 2024; accept either
  country <- coalesce(unname(sq["geo_loc_name"]), unname(sq["country"]))

  coi <- which(map_lgl(quals, is_coi_feature, feature_names, product_regex))
  pick <- c(intersect(coi, which(keys == "CDS")), intersect(coi, which(keys == "gene")))[1]
  if (is.na(pick)) return(NULL)
  fs <- feature_sequence(feats[[pick]], full_seq)
  if (is.na(fs$seq) || nchar(fs$seq) < min_len) return(NULL)

  organism <- xml_txt(rec, "./GBSeq_organism")
  lineage  <- xml_txt(rec, "./GBSeq_taxonomy")
  create   <- xml_txt(rec, "./GBSeq_create-date")
  tibble(
    accession       = xml_txt(rec, "./GBSeq_accession-version"),
    organism        = organism,
    family          = last_idae(lineage),
    taxonomic_resolution = taxonomic_resolution(organism),
    feature_type    = keys[pick],
    feature_start   = fs$start,
    feature_end     = fs$end,
    seq_length      = nchar(fs$seq),
    record_length   = as.integer(xml_txt(rec, "./GBSeq_length")),
    record_year     = as.integer(str_sub(create, -4)),
    record_date     = create,
    update_date     = xml_txt(rec, "./GBSeq_update-date"),
    country         = country,
    country_name    = str_squish(str_remove(country, ":.*$")),
    lat_lon         = unname(sq["lat_lon"]),
    collection_date = unname(sq["collection_date"]),
    isolation_source = unname(sq["isolation_source"]),
    reference_title = xml_txt(rec, "./GBSeq_references/GBReference[1]/GBReference_title"),
    reference_journal = xml_txt(rec, "./GBSeq_references/GBReference[1]/GBReference_journal"),
    lineage         = lineage,
    sequence        = fs$seq
  )
}

parse_gbset <- function(xml_string, ...) {
  doc <- xml2::read_xml(xml_string)
  recs <- xml2::xml_find_all(doc, "//GBSeq")
  bind_rows(map(recs, parse_gbseq, ...))
}

write_fasta <- function(df, path) {
  if (nrow(df) == 0) { file.create(path); return(invisible(path)) }
  writeLines(paste0(">", df$accession, " ", df$organism, "\n", df$sequence), path)
  invisible(path)
}
