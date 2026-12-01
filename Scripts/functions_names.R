# functions_names.R --------------------------------------------------------------
# Helper functions for 02_resolve_names.R. Kept separate so the rules are easy to
# read (and test) on their own.

# Small utility: return a column from a data frame, or NA if it is absent.
getcol <- function(df, col) {
  if (is.null(df) || !col %in% names(df) || nrow(df) == 0) return(NA)
  df[[col]][1]
}

# 1. Expand list entries into "query units" -----------------------------------------
# One row per name that will actually be searched:
#   standard entries -> the name itself
#   slash entries    -> one row per part (Physa/Physella -> Physa, Physella)
#   informal entries -> the next valid rank up (tribe, then subfamily, then family;
#                       order set in config.yml). Each rank is taken from the MBSS
#                       columns; where MBSS leaves it blank, it is taken from the
#                       NCBI classification of the group's name-bearing taxon (the
#                       first word of the label, e.g. Thienemannimyia).
#   ncbi_ranks: optional table (anchor, rank, name) from ncbi_rank_table().
expand_query_units <- function(taxa, rank_order = c("tribe", "subfamily", "family"),
                               ncbi_ranks = NULL) {
  # MBSS higher taxa are carried along as hints for matching (NA for SRBC-only names)
  base <- taxa |>
    transmute(taxon_id, list_name, entry_type,
              mbss_tribe, mbss_subfamily, mbss_family,
              hint_phylum = mbss_phylum, hint_class = mbss_class,
              hint_order = mbss_order, hint_family = mbss_family,
              hint_subfamily = mbss_subfamily, hint_tribe = mbss_tribe,
              hint_genus = mbss_genus)

  standard <- base |>
    filter(entry_type == "standard") |>
    mutate(query_name = list_name, query_role = "entry",
           resolution_note = NA_character_)

  slash <- base |>
    filter(entry_type == "slash") |>
    mutate(part = str_split(list_name, "/")) |>
    unnest_longer(part, indices_to = "part_i") |>
    group_by(taxon_id) |>
    mutate(n_parts = n()) |>
    ungroup() |>
    mutate(
      sensu_lato = str_detect(part, "s\\.l\\.$"),
      query_name = str_squish(str_remove(part, "s\\.l\\.$")),
      query_role = "slash_part",
      resolution_note = paste0("slash part ", part_i, " of ", n_parts,
                               if_else(sensu_lato, " (listed as sensu lato)", ""))
    ) |>
    select(-part, -part_i, -n_parts, -sensu_lato)

  rank_col <- c(tribe = "mbss_tribe", subfamily = "mbss_subfamily", family = "mbss_family")
  if (is.null(ncbi_ranks)) ncbi_ranks <- tibble(anchor = character(), rank = character(),
                                                name = character())

  resolve_informal <- function(row) {
    anchor <- word(row$list_name, 1)
    for (r in rank_order) {
      mbss_val <- row[[rank_col[[r]]]]
      if (!is.na(mbss_val)) {
        return(list(name = mbss_val, note = paste0("informal group resolved to ", r, " ",
                                                   mbss_val, " (MBSS columns)")))
      }
      ncbi_val <- ncbi_ranks$name[ncbi_ranks$anchor == anchor & ncbi_ranks$rank == r]
      if (length(ncbi_val) == 1) {
        return(list(name = ncbi_val, note = paste0("informal group resolved to ", r, " ",
                                                   ncbi_val, " (NCBI; blank in MBSS)")))
      }
    }
    list(name = NA_character_, note = "informal group: no higher rank found in MBSS or NCBI")
  }

  informal <- base |> filter(entry_type == "informal")
  res <- map(seq_len(nrow(informal)), \(i) resolve_informal(informal[i, ]))
  informal <- informal |>
    mutate(query_name = map_chr(res, "name"),
           query_role = "informal_higher_rank",
           resolution_note = map_chr(res, "note"))

  bind_rows(standard, slash, informal) |>
    select(-mbss_tribe, -mbss_subfamily, -mbss_family) |>
    mutate(unit_id = paste0(taxon_id, "_", ave(taxon_id, taxon_id, FUN = seq_along)),
           .before = 1) |>
    arrange(unit_id)
}

# 2. Apply manual overrides ---------------------------------------------------------
# name_overrides.csv columns: name, action, value, label, reason, added_by, date_added
#   replace          : search `value` instead of the name
#   exclude          : drop the unit from the analysis (reason recorded)
#   review           : no change; flag for review with the reason as a note
#   accept           : no change; records that the result was reviewed and accepted,
#                      and removes the entry from the review list
#   add_search_name  : also search `value`; `label` is same_taxon (default) or broader
#   drop_search_name : do not search `value` for this entry (e.g. a wrong GBIF match)
#   relabel          : change the label of search name `value` to `label`
# `name` is matched (case-insensitive) against the list entry name first, then
# against the query name, so an override can target a whole entry or one slash part.
apply_overrides <- function(units, overrides) {
  if (!"label" %in% names(overrides)) overrides$label <- NA_character_
  ov <- overrides |>
    mutate(across(everything(), as.character),
           label = str_to_lower(str_squish(label)),
           key = str_to_lower(str_squish(name)),
           action = str_to_lower(str_squish(action)))

  bad <- setdiff(unique(ov$action), c("replace", "exclude", "review", "accept", "add_search_name",
                                       "drop_search_name", "relabel"))
  if (length(bad)) stop("Unknown override action(s): ", paste(bad, collapse = ", "))

  units <- units |>
    mutate(.k_list = str_to_lower(list_name), .k_query = str_to_lower(query_name),
           query_name_before_override = query_name,
           override_action = NA_character_, override_reason = NA_character_,
           review_note = NA_character_, excluded = FALSE,
           accepted = FALSE, accept_reason = NA_character_)

  for (i in seq_len(nrow(ov))) {
    o <- ov[i, ]
    hit <- units$.k_list == o$key
    if (!any(hit, na.rm = TRUE)) hit <- units$.k_query == o$key
    hit[is.na(hit)] <- FALSE
    if (!any(hit)) {
      message("Override not used (name not found): ", o$name)
      next
    }
    if (o$action == "replace") {
      units$query_name[hit] <- o$value
    } else if (o$action == "exclude") {
      units$excluded[hit] <- TRUE
    } else if (o$action == "review") {
      units$review_note[hit] <- o$reason
    } else if (o$action == "accept") {
      # recorded separately so it does not overwrite other actions on the same entry
      units$accepted[hit] <- TRUE
      units$accept_reason[hit] <- o$reason
    }
    if (!o$action %in% c("add_search_name", "drop_search_name", "relabel", "accept")) {
      units$override_action[hit] <- o$action
      units$override_reason[hit] <- o$reason
    }
  }

  bad_labels <- setdiff(na.omit(ov$label), c("same_taxon", "broader", "listed"))
  if (length(bad_labels)) stop("Unknown label(s): ", paste(bad_labels, collapse = ", "))

  extra_names <- ov |>
    filter(action == "add_search_name") |>
    transmute(key, search_name = value, label = coalesce(label, "same_taxon"), note = reason)
  drop_names <- ov |> filter(action == "drop_search_name") |> transmute(key, search_name = value)
  relabels <- ov |> filter(action == "relabel") |>
    transmute(key, search_name = value, label = coalesce(label, "broader"))

  list(units = select(units, -.k_list, -.k_query), extra_names = extra_names,
       drop_names = drop_names, relabels = relabels)
}

# 3. GBIF backbone matching (cached) ----------------------------------------------------
# One call per unique name, restricted to kingdom Animalia, with MBSS phylum and
# family as hints when available. Results are cached so reruns only query new names.
#
# checklist_key fixes which GBIF taxonomy is used (set in config.yml). rgbif >= 3.9
# defaults to Catalogue of Life XR, whose alphanumeric keys do not work with the
# synonym and accepted-name lookups below, so the legacy GBIF Backbone is named
# explicitly. This also keeps results reproducible if rgbif changes its default again.
#
# A HIGHERRANK match means GBIF could not find the name and returned a broader
# group instead (e.g. Chironominae for a chironomid genus). That broader group is
# recorded for transparency but never used as an accepted name or search name.
gbif_match_one <- function(name, phylum = NA, family = NA, checklist_key = NULL) {
  args <- list(name = name, kingdom = "Animalia", verbose = FALSE)
  if (!is.null(checklist_key)) args$checklistKey <- checklist_key
  if (!is.na(phylum)) args$phylum <- phylum
  if (!is.na(family) && !identical(family, name)) args$family <- family
  res <- tryCatch(do.call(rgbif::name_backbone, args), error = function(e) e)
  if (inherits(res, "error")) {
    return(tibble(gbif_error = conditionMessage(res)))
  }
  status <- getcol(res, "status")
  match_type <- getcol(res, "matchType")
  acc_key <- getcol(res, "acceptedUsageKey")
  acc_name <- getcol(res, "canonicalName")
  if (match_type %in% c("HIGHERRANK", "NONE")) {
    acc_key <- NA
    acc_name <- NA_character_
  } else if (!is.na(status) && status == "SYNONYM" && !is.na(acc_key)) {
    acc <- tryCatch(rgbif::name_usage(key = acc_key)$data, error = function(e) NULL)
    acc_name <- getcol(acc, "canonicalName")
  }
  tibble(
    gbif_usage_key     = getcol(res, "usageKey"),
    gbif_name          = getcol(res, "canonicalName"),
    gbif_rank          = str_to_lower(getcol(res, "rank")),
    gbif_status        = getcol(res, "status"),
    gbif_match_type    = getcol(res, "matchType"),
    gbif_confidence    = getcol(res, "confidence"),
    gbif_accepted_key  = if (match_type %in% c("HIGHERRANK", "NONE")) NA
                         else if (!is.na(acc_key)) acc_key else getcol(res, "usageKey"),
    gbif_accepted_name = acc_name,
    gbif_phylum        = getcol(res, "phylum"),
    gbif_class         = getcol(res, "class"),
    gbif_order         = getcol(res, "order"),
    gbif_family        = getcol(res, "family"),
    gbif_error         = NA_character_
  )
}

gbif_match_cached <- function(queries, cache_file, checklist_key = NULL) {
  # queries: data frame with query_name, hint_phylum, hint_family
  queries <- distinct(queries, query_name, hint_phylum, hint_family) |>
    filter(!is.na(query_name)) |>
    mutate(cache_key = paste(query_name, hint_phylum, hint_family, sep = "|"))

  cache <- if (file.exists(cache_file)) {
    read_csv(cache_file, col_types = cols(.default = "c"))
  } else tibble(cache_key = character())

  todo <- filter(queries, !cache_key %in% cache$cache_key)
  if (nrow(todo) > 0) {
    message("GBIF: querying ", nrow(todo), " names (", nrow(queries) - nrow(todo),
            " already cached)")
    new <- pmap(todo, function(query_name, hint_phylum, hint_family, cache_key) {
      gbif_match_one(query_name, hint_phylum, hint_family, checklist_key) |>
        mutate(cache_key = cache_key, queried_on = as.character(Sys.Date()))
    }) |>
      bind_rows() |>
      mutate(across(everything(), as.character))
    cache <- bind_rows(cache, new)
    write_csv(cache, cache_file, na = "")
  }
  queries |>
    left_join(cache, by = "cache_key") |>
    select(-cache_key)
}

# 4. NCBI taxonomy matching (local taxizedb database) -------------------------------------
# Looks up each name in NCBI taxonomy. Homonyms (the same genus name in animals
# and plants, for example) are resolved by keeping only metazoan candidates and
# scoring each by how many expected higher taxa (from MBSS and GBIF) appear in its
# lineage. Ties are flagged as ambiguous rather than guessed.
ncbi_candidates <- function(names) {
  names <- unique(na.omit(names))
  if (!length(names)) return(tibble(name = character(), id = character()))
  out <- taxizedb::name2taxid(names, db = "ncbi", out_type = "summary")
  as_tibble(out) |> mutate(id = as.character(id))
}

ncbi_lineages <- function(ids) {
  ids <- unique(na.omit(ids))
  if (!length(ids)) return(tibble())
  cls <- taxizedb::classification(ids, db = "ncbi")
  imap(cls, function(df, id) {
    if (!is.data.frame(df)) return(NULL)
    tibble(id = as.character(id),
           ncbi_name = df$name[nrow(df)],
           ncbi_rank = df$rank[nrow(df)],
           ncbi_lineage = paste(df$name, collapse = "; "),
           is_metazoan = "Metazoa" %in% df$name)
  }) |> bind_rows()
}

# Ranks (tribe, subfamily, family, ...) from the NCBI classification of each
# anchor name, used to fill blanks in the MBSS columns for informal groups.
# expected_family (from MBSS) is used to pick the right taxon among homonyms;
# anchors that cannot be matched to a single metazoan taxon are left out.
ncbi_rank_table <- function(anchors, expected_family = NA) {
  lookup <- tibble(anchor = anchors, expected_family = expected_family) |> distinct()
  cands <- ncbi_candidates(lookup$anchor)
  if (nrow(cands) == 0) return(tibble(anchor = character(), rank = character(),
                                      name = character()))
  cls <- taxizedb::classification(unique(cands$id), db = "ncbi")
  pmap(lookup, function(anchor, expected_family) {
    ids <- cands$id[cands$name == anchor]
    dfs <- Filter(\(d) is.data.frame(d) && "Metazoa" %in% d$name, cls[ids])
    if (!is.na(expected_family) && length(dfs) > 1) {
      dfs <- Filter(\(d) expected_family %in% d$name, dfs)
    }
    if (length(dfs) != 1) return(NULL)
    tibble(anchor = anchor, rank = dfs[[1]]$rank, name = dfs[[1]]$name)
  }) |> bind_rows()
}

# Ties that remain after scoring are broken by rank: first prefer the rank the
# name is expected to have (from the MBSS columns, else GBIF), then prefer a genus
# over a subgenus of the same name (e.g. Simulium vs Simulium (Simulium)).
pick_ncbi <- function(cands, expected, expected_rank = NA) {
  # cands: rows from ncbi_lineages for one name; expected: vector of higher taxa
  cands <- filter(cands, is_metazoan)
  if (nrow(cands) == 0) return(tibble(ncbi_n_candidates = 0L))
  expected <- unique(na.omit(expected))
  cands$score <- vapply(cands$ncbi_lineage, function(l) {
    sum(vapply(expected, function(e) str_detect(l, fixed(e)), logical(1)))
  }, numeric(1))
  best <- filter(cands, score == max(score))
  if (nrow(best) > 1 && !is.na(expected_rank) && any(best$ncbi_rank == expected_rank)) {
    best <- filter(best, ncbi_rank == expected_rank)
  }
  if (nrow(best) > 1 && any(best$ncbi_rank == "genus") && any(best$ncbi_rank == "subgenus")) {
    best <- filter(best, ncbi_rank != "subgenus")
  }
  tibble(ncbi_n_candidates = nrow(cands),
         ncbi_taxid   = if (nrow(best) == 1) best$id else NA_character_,
         ncbi_name    = if (nrow(best) == 1) best$ncbi_name else NA_character_,
         ncbi_rank    = if (nrow(best) == 1) best$ncbi_rank else NA_character_,
         ncbi_lineage = if (nrow(best) == 1) best$ncbi_lineage else NA_character_,
         ncbi_ambiguous = nrow(best) > 1)
}

# 5. GBIF synonyms (cached) ------------------------------------------------------------
gbif_synonyms_cached <- function(keys, cache_file) {
  keys <- unique(na.omit(as.character(keys)))
  cache <- if (file.exists(cache_file)) {
    read_csv(cache_file, col_types = cols(.default = "c"))
  } else tibble(gbif_accepted_key = character(), synonym = character(),
                synonym_rank = character())
  todo <- setdiff(keys, cache$gbif_accepted_key)
  if (length(todo) > 0) {
    message("GBIF synonyms: querying ", length(todo), " taxa")
    new <- map(todo, function(k) {
      res <- tryCatch(rgbif::name_usage(key = k, data = "synonyms", limit = 300)$data,
                      error = function(e) NULL)
      if (is.null(res) || nrow(res) == 0 || !"canonicalName" %in% names(res)) {
        return(tibble(gbif_accepted_key = k, synonym = NA_character_,
                      synonym_rank = NA_character_))
      }
      tibble(gbif_accepted_key = k,
             synonym = res$canonicalName,
             synonym_rank = str_to_lower(res$rank %||% NA_character_))
    }) |> bind_rows()
    cache <- bind_rows(cache, new)
    write_csv(cache, cache_file, na = "")
  }
  filter(cache, gbif_accepted_key %in% keys)
}
