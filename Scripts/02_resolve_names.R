# 02_resolve_names.R ---------------------------------------------------------------
# Resolves every list entry to names that can be searched in GenBank, BOLD and
# MIDORI, and records exactly how each name was handled.
#
#   1. Expand entries into query units (slash parts; informal groups -> next rank up,
#      using MBSS columns and filling blanks from NCBI)
#   2. Apply manual overrides from Data/Manual/name_overrides.csv
#   3. Match each name to the GBIF backbone (spelling, synonyms, accepted names)
#   4. Match each name to NCBI taxonomy (the taxonomy GenBank and MIDORI use)
#   5. Collect search names: list name + accepted names + synonyms + manual additions
#   6. Assign the rank used for the primer-check rule and flag anything needing review
#
# Outputs (Data/Processed/):
#   name_crosswalk.csv         one row per query unit, with every decision recorded
#   search_names.csv           all names to search for each query unit (used by 03-05),
#                              labeled listed / same_taxon / broader
#   names_needing_review.csv   the subset of the crosswalk flagged for your review
#   gbif_synonyms_dropped.csv  GBIF synonyms not searched (unrelated homonyms)
#   name_resolution_log.txt    dates, package versions and taxonomy versions
#
# Requires internet access for GBIF. The first run downloads NCBI taxonomy
# (~1-2 GB once, stored by taxizedb outside the repo) and queries GBIF for ~800
# names; later runs reuse the caches in Data/Downloads/name_resolution/.

source("Scripts/00_setup.R")
source("Scripts/functions_names.R")

cache_dir <- file.path(path_downloads, "name_resolution")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

taxa <- read_csv(file.path(path_processed, "taxa_combined.csv"),
                 col_types = cols(.default = "c"))

# NCBI taxonomy: local copy via taxizedb (downloads once, stored outside the repo)
ncbi_db_path <- taxizedb::db_download_ncbi(verbose = FALSE)
ncbi_db_date <- as.character(as.Date(file.info(ncbi_db_path)$mtime))

# 1. Query units ---------------------------------------------------------------------
# For informal groups, ranks blank in the MBSS columns are filled from NCBI,
# using the first word of the label (e.g. Thienemannimyia for "Thienemannimyia group").
informal <- filter(taxa, entry_type == "informal")
ncbi_ranks <- ncbi_rank_table(anchors = word(informal$list_name, 1),
                              expected_family = informal$mbss_family)
units <- expand_query_units(taxa, rank_order = cfg$name_resolution$informal_rank_order,
                            ncbi_ranks = ncbi_ranks)

# 2. Manual overrides ------------------------------------------------------------------
overrides <- read_csv(file.path(path_manual, cfg$manual_files$name_overrides),
                      col_types = cols(.default = "c"))
ov <- apply_overrides(units, overrides)
units <- ov$units

# 3. GBIF backbone ---------------------------------------------------------------------
gbif_key <- cfg$name_resolution$gbif_checklist_key
gbif <- gbif_match_cached(
  filter(units, !excluded) |> select(query_name, hint_phylum, hint_family),
  # cache file is tied to the checklist, so changing taxonomy starts a fresh cache
  cache_file = file.path(cache_dir, paste0("gbif_matches_", substr(gbif_key, 1, 8), ".csv")),
  checklist_key = gbif_key
)
units <- left_join(units, gbif, by = c("query_name", "hint_phylum", "hint_family"))

# GBIF ranks are only trusted when GBIF matched the name itself (not a broader group)
gbif_good <- c("EXACT", "FUZZY", "VARIANT")

# Rank each name is expected to have: from the MBSS columns where the name appears
# there, otherwise from GBIF. Used to break ties between NCBI homonyms.
same <- function(a, b) !is.na(a) & !is.na(b) & str_to_lower(a) == str_to_lower(b)
units <- units |>
  mutate(expected_rank = case_when(
    same(query_name, hint_genus)     ~ "genus",
    same(query_name, hint_tribe)     ~ "tribe",
    same(query_name, hint_subfamily) ~ "subfamily",
    same(query_name, hint_family)    ~ "family",
    same(query_name, hint_order)     ~ "order",
    same(query_name, hint_class)     ~ "class",
    same(query_name, hint_phylum)    ~ "phylum",
    gbif_match_type %in% gbif_good   ~ gbif_rank,
    TRUE ~ NA_character_
  ))

# 4. NCBI taxonomy ---------------------------------------------------------------------
lookup_names <- unique(na.omit(c(units$query_name, units$gbif_accepted_name)))
cands <- ncbi_candidates(lookup_names)
lineages <- ncbi_lineages(cands$id)
cands <- left_join(cands, lineages, by = "id")

ncbi <- units |>
  filter(!excluded, !is.na(query_name)) |>
  distinct(unit_id, query_name, gbif_accepted_name, expected_rank,
           hint_phylum, hint_class, hint_order, hint_family,
           gbif_phylum, gbif_class, gbif_order, gbif_family) |>
  pmap(function(unit_id, query_name, gbif_accepted_name, expected_rank, ...) {
    expected <- c(...)
    # try the name as listed first, then the GBIF accepted name
    # (gbif_accepted_name is blank when GBIF only matched a broader group)
    for (nm in unique(na.omit(c(query_name, gbif_accepted_name)))) {
      res <- pick_ncbi(filter(cands, name == nm), expected, expected_rank)
      if (res$ncbi_n_candidates > 0) {
        return(mutate(res, unit_id = unit_id, ncbi_matched_on = nm))
      }
    }
    tibble(unit_id = unit_id, ncbi_n_candidates = 0L)
  }) |>
  bind_rows()

units <- left_join(units, ncbi, by = "unit_id")

# Search-name labels --------------------------------------------------------------------
# Every name searched for an entry gets a label, so coverage can be reported two ways:
#   listed      the name as listed (after any manual override)          -> strict + broad
#   same_taxon  synonyms, alternate spellings, NCBI's current name for   -> strict + broad
#               the same taxon
#   broader     a lumped or higher taxon that contains the listed taxon  -> broad only
#               (e.g. Macromia for Didymops, Psychodinae for Pericomini)
# Strict coverage counts listed + same_taxon names; broad coverage counts all three.
# Defaults are set by the rules below; any label can be changed in name_overrides.csv.

rank_levels <- c("species", "subgenus", "genus", "subtribe", "tribe", "subfamily",
                 "family", "superfamily", "infraorder", "suborder", "order", "superorder",
                 "infraclass", "subclass", "class", "superclass", "subphylum", "phylum",
                 "kingdom")
rank_num <- function(r) match(str_to_lower(r), rank_levels)

units <- units |>
  mutate(
    # NCBI matched the listed name itself (possibly as an NCBI synonym of another name)
    ncbi_matched_list_name = coalesce(ncbi_matched_on == query_name, FALSE),
    # GBIF treats the listed name as a synonym of another taxon (often a lumped genus)
    gbif_lumped = gbif_status %in% c("SYNONYM", "DOUBTFUL") & !is.na(gbif_accepted_name) &
                  gbif_accepted_name != query_name,
    # entry's family under NCBI: the last "-idae" name in its NCBI lineage
    ncbi_family = map_chr(str_split(coalesce(ncbi_lineage, ""), "; "), \(v) {
      f <- v[str_detect(v, "idae$")]
      if (length(f)) f[length(f)] else NA_character_
    }),
    # family names from all three sources (MBSS may use older names, e.g. Pisidiidae)
    entry_families = pmap_chr(list(hint_family, gbif_family, ncbi_family),
                              \(...) paste(unique(na.omit(c(...))), collapse = "|"))
  )

# 5. Search names --------------------------------------------------------------------
syn <- gbif_synonyms_cached(units$gbif_accepted_key,
                            cache_file = file.path(cache_dir, paste0("gbif_synonyms_",
                                                                     substr(gbif_key, 1, 8), ".csv")))

# GBIF synonyms that NCBI treats as their own valid taxon, or that are separate entries
# on the lists, are really different taxa that GBIF lumps (e.g. Musculium under
# Sphaerium). They are kept as "broader" if they belong to the same family as the
# entry, and dropped if not: the latter are unrelated animals that happen to share an
# old name (e.g. Arenicola, a marine lugworm, listed under Amnicola).
syn_names <- unique(na.omit(syn$synonym))
syn_ncbi <- ncbi_candidates(syn_names)
syn_ncbi <- left_join(syn_ncbi, ncbi_lineages(syn_ncbi$id), by = "id") |>
  filter(is_metazoan, ncbi_name == name) |>        # synonym is an NCBI scientific name
  group_by(synonym = name) |>
  summarise(syn_lineage = paste(ncbi_lineage, collapse = " || "), .groups = "drop")
list_names <- str_to_lower(unique(na.omit(units$query_name)))

syn_units <- units |>
  filter(!excluded) |>
  select(unit_id, query_name, gbif_accepted_key, gbif_rank, gbif_lumped, entry_families) |>
  inner_join(syn, by = "gbif_accepted_key", relationship = "many-to-many") |>
  filter(!is.na(synonym), is.na(synonym_rank) | synonym_rank == gbif_rank,
         str_to_lower(synonym) != str_to_lower(query_name)) |>
  left_join(syn_ncbi, by = "synonym") |>
  mutate(
    separate_taxon = !is.na(syn_lineage) |
                     (str_to_lower(synonym) %in% list_names),
    same_family = entry_families != "" & !is.na(syn_lineage) &
                  map2_lgl(syn_lineage, entry_families, \(l, f)
                           any(str_detect(coalesce(l, ""), fixed(str_split(f, "\\|")[[1]])))),
    label = case_when(
      separate_taxon & is.na(syn_lineage) ~ "broader",         # separate list entry
      separate_taxon & same_family        ~ "broader",         # lumped genus, same family
      separate_taxon                      ~ NA_character_,     # unrelated homonym: drop
      gbif_lumped                         ~ "broader",         # synonym of a lumped taxon
      TRUE                                ~ "same_taxon"       # junior synonym / spelling
    ),
    drop_reason = if_else(is.na(label), "valid taxon in NCBI, different family (homonym)",
                          NA_character_)
  )
write_out(filter(syn_units, !is.na(drop_reason)) |>
            distinct(query_name, synonym, drop_reason),
          file.path(path_processed, "gbif_synonyms_dropped.csv"))

auto_names <- bind_rows(
  units |> transmute(unit_id, search_name = query_name, label = "listed",
                     source = "list (after overrides)"),
  # NCBI's scientific name for the matched taxon
  units |> filter(!is.na(ncbi_name), ncbi_name != query_name) |>
    transmute(unit_id, search_name = ncbi_name,
              label = case_when(
                !ncbi_matched_list_name ~ "broader",                        # reached via GBIF
                coalesce(rank_num(ncbi_rank) > rank_num(expected_rank), FALSE) ~ "broader",
                TRUE ~ "same_taxon"),                                       # NCBI synonym
              source = "NCBI name"),
  # GBIF's accepted name, when GBIF treats the listed name as a synonym
  units |> filter(gbif_lumped) |>
    transmute(unit_id, search_name = gbif_accepted_name, label = "broader",
              source = "GBIF accepted name (GBIF treats listed name as synonym)"),
  syn_units |> filter(!is.na(label)) |>
    transmute(unit_id, search_name = synonym, label, source = "GBIF synonym")
) |>
  # informal groups are searched at a higher rank, so even their query name is broader
  left_join(select(units, unit_id, query_role), by = "unit_id") |>
  mutate(label = if_else(query_role == "informal_higher_rank", "broader", label)) |>
  select(-query_role)

# Manual changes from name_overrides.csv
keyed <- units |> transmute(unit_id, key = str_to_lower(list_name))
manual_add <- keyed |>
  inner_join(ov$extra_names, by = "key", relationship = "many-to-many") |>
  transmute(unit_id, search_name, label, source = paste0("manual: ", note))
manual_drop <- keyed |>
  inner_join(ov$drop_names, by = "key", relationship = "many-to-many") |>
  select(unit_id, search_name)
manual_relabel <- keyed |>
  inner_join(ov$relabels, by = "key", relationship = "many-to-many") |>
  select(unit_id, search_name, new_label = label)

# When a GBIF accepted name is dropped as a wrong match (e.g. Ulomyia for the tribe
# Pericomini), the synonyms that came from that GBIF taxon are dropped too.
wrong_gbif <- units |>
  select(unit_id, gbif_accepted_name, gbif_lumped) |>
  inner_join(manual_drop, by = c("unit_id", "gbif_accepted_name" = "search_name")) |>
  filter(gbif_lumped) |>
  distinct(unit_id)
auto_names <- auto_names |>
  filter(!(unit_id %in% wrong_gbif$unit_id & source == "GBIF synonym"))

label_rank <- c(listed = 1, same_taxon = 2, broader = 3)
search_names <- bind_rows(auto_names, manual_add) |>
  filter(!is.na(search_name), search_name != "") |>
  semi_join(filter(units, !excluded), by = "unit_id") |>
  anti_join(manual_drop, by = c("unit_id", "search_name")) |>
  # a name reached by several routes keeps its narrowest label
  group_by(unit_id, search_name) |>
  summarise(label = label[which.min(label_rank[label])],
            source = paste(unique(source), collapse = "; "), .groups = "drop") |>
  left_join(manual_relabel, by = c("unit_id", "search_name")) |>
  mutate(source = if_else(!is.na(new_label) & new_label != label,
                          paste0(source, "; relabeled ", label, " -> ", new_label, " (manual)"),
                          source),
         label = coalesce(new_label, label),
         counts_strict = label %in% c("listed", "same_taxon"),
         counts_broad  = TRUE) |>
  select(-new_label) |>
  left_join(select(units, unit_id, taxon_id, list_name, query_name), by = "unit_id") |>
  relocate(unit_id, taxon_id, list_name, query_name, search_name, label) |>
  arrange(unit_id, match(label, names(label_rank)), search_name)

# 6. Rank, primer-check eligibility, and flags ------------------------------------------
units <- units |>
  mutate(
    rank_final = case_when(
      !is.na(ncbi_rank) & !ncbi_rank %in% c("no rank", "clade") ~ ncbi_rank,
      gbif_match_type %in% gbif_good ~ gbif_rank,
      TRUE ~ expected_rank
    ),
    primer_check = rank_eligible_for_primer_check(rank_final),
    flag_no_query_name   = is.na(query_name),
    flag_gbif_no_match   = !excluded & (is.na(gbif_match_type) | gbif_match_type == "NONE"),
    flag_gbif_fuzzy      = gbif_match_type %in% "FUZZY",
    # a GBIF higher-rank match only matters if NCBI also failed to find the name
    flag_gbif_higherrank = gbif_match_type %in% "HIGHERRANK" & coalesce(ncbi_n_candidates, 0L) == 0,
    # GBIF synonym status only matters when NCBI did not match the listed name
    flag_gbif_synonym    = gbif_status %in% c("SYNONYM", "DOUBTFUL") & !ncbi_matched_list_name,
    flag_ncbi_no_match   = !excluded & coalesce(ncbi_n_candidates, 0L) == 0,
    flag_ncbi_ambiguous  = coalesce(ncbi_ambiguous, FALSE),
    flag_name_differs    = !is.na(ncbi_name) & ncbi_name != query_name,
    flag_rank_unknown    = !excluded & is.na(rank_final),
    flag_informal        = query_role == "informal_higher_rank",
    flag_review_note     = !is.na(review_note)
  )

# Different standard list entries that resolve to the same NCBI taxon (e.g. a
# spelling variant, or Ceratopsyche vs Hydropsyche if NCBI treats them as one).
# Overlaps involving slash parts or informal groups are expected and not flagged.
# The shares_taxon_with column is kept for every such case (it links the two lists);
# only cases not already explained by a "replace" override are flagged for review.
shared <- units |>
  filter(!is.na(ncbi_taxid), query_role == "entry") |>
  group_by(ncbi_taxid) |>
  filter(n_distinct(taxon_id) > 1) |>
  summarise(shares_taxon_with = paste(unique(list_name), collapse = " | "),
            unexplained = n_distinct(taxon_id[override_action %in% NA]) > 1,
            .groups = "drop")
units <- units |>
  left_join(shared, by = "ncbi_taxid") |>
  mutate(flag_shared_taxon = query_role == "entry" & coalesce(unexplained, FALSE)) |>
  select(-unexplained)

flag_cols <- grep("^flag_", names(units), value = TRUE)
units <- units |>
  mutate(
    flags = pmap_chr(across(all_of(flag_cols)), function(...) {
      f <- c(...)
      paste(str_remove(flag_cols[f %in% TRUE], "^flag_"), collapse = "; ")
    }),
    # informal groups are expected; flag them for review only if something else is off.
    # Entries marked "accept" in name_overrides.csv have been reviewed already.
    needs_review = flags != "" & flags != "informal" & !accepted
  )

# Outputs ----------------------------------------------------------------------------
crosswalk <- units |>
  select(unit_id, taxon_id, list_name, entry_type, query_role, resolution_note,
         query_name_before_override, override_action, override_reason, review_note,
         accepted, accept_reason,
         excluded, query_name,
         gbif_name, gbif_rank, gbif_status, gbif_match_type, gbif_confidence,
         gbif_accepted_name, gbif_accepted_key,
         ncbi_matched_on, ncbi_taxid, ncbi_name, ncbi_rank, ncbi_n_candidates, ncbi_lineage,
         rank_final, primer_check, shares_taxon_with, flags, needs_review,
         starts_with("hint_"), gbif_error)

write_out(crosswalk,    file.path(path_processed, "name_crosswalk.csv"))
write_out(search_names, file.path(path_processed, "search_names.csv"))
write_out(filter(crosswalk, needs_review),
          file.path(path_processed, "names_needing_review.csv"))

writeLines(c(
  paste("Name resolution run:", format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
  paste("R:", R.version.string),
  paste("rgbif:", as.character(packageVersion("rgbif"))),
  paste("taxizedb:", as.character(packageVersion("taxizedb"))),
  paste("NCBI taxonomy (taxizedb) downloaded:", ncbi_db_date),
  paste("GBIF checklist:", gbif_key, "(legacy GBIF Backbone) via rgbif::name_backbone"),
  paste("Query units:", nrow(crosswalk),
        "| excluded:", sum(crosswalk$excluded),
        "| needing review:", sum(crosswalk$needs_review),
        "| primer-check eligible:", sum(crosswalk$primer_check, na.rm = TRUE))
), file.path(path_processed, "name_resolution_log.txt"))

message("\nQuery units: ", nrow(crosswalk),
        " | needing review: ", sum(crosswalk$needs_review),
        " | eligible for primer check: ", sum(crosswalk$primer_check, na.rm = TRUE))
print(count(crosswalk, rank_final, primer_check) |> arrange(desc(n)))
