# 01_import_taxa.R -------------------------------------------------------------
# Reads the MBSS and SRBC taxa lists from Data/Raw (never modified), standardizes
# name formatting, and combines them into one table with source flags.
#
# Output: Data/Processed/taxa_combined.csv  (one row per unique list entry)

source("Scripts/00_setup.R")

# Name formatting ---------------------------------------------------------------
# MBSS names are ALL CAPS ("ABLABESMYIA", "ORTHOCLADIINAE A", "PHYSA/PHYSELLA").
# Convert to standard capitalization: first letter of each slash part capitalized,
# trailing morphotype letters (A-D) kept upper case, "SL" written as "s.l.".
clean_part <- function(p) {
  p <- str_to_lower(str_squish(p))
  p <- str_replace(p, "\\bsl\\b", "s.l.")
  p <- str_replace(p, " ([a-d])$", toupper)    # Orthocladiinae A
  str_replace(p, "^[a-z]", toupper)            # capitalize first letter
}

clean_name <- function(x) {
  vapply(str_split(str_squish(x), "/"),
         function(parts) paste(clean_part(parts), collapse = "/"),
         character(1))
}

# MBSS ---------------------------------------------------------------------------
mbss_cfg <- cfg$taxa_lists$mbss
mbss_raw <- readxl::read_excel(file.path(path_raw, mbss_cfg$file),
                               sheet = mbss_cfg$sheet)

# The MBSS "Other_Taxa" column mixes subfamilies (ending -inae), tribes (-ini) and
# occasional other labels (e.g. "Mollusca"); keep only real subfamily names.
mbss <- mbss_raw |>
  transmute(
    mbss_name_original = .data[[mbss_cfg$name_column]],
    list_name          = clean_name(mbss_name_original),
    mbss_phylum    = Phylum,
    mbss_class     = Class,
    mbss_order     = Order,
    mbss_family    = Family,
    mbss_subfamily = if_else(str_detect(Other_Taxa, "inae$"), Other_Taxa, NA_character_),
    mbss_tribe     = coalesce(Tribe,
                              if_else(str_detect(Other_Taxa, "ini$"), Other_Taxa, NA_character_)),
    mbss_genus     = Genus,
    mbss_ffg       = FFG,
    mbss_fam_tv    = FAM_TV,
    mbss_habit     = Habit,
    mbss_tolval07  = FinalTolVal07,
    mbss_comment   = str_squish(Comment),
    mbss_year_added = Year_Added,
    mbss_not_for_bibi = str_detect(coalesce(Comment, ""),
                                   regex("do not use for bibi", ignore_case = TRUE))
  )

stopifnot(!anyDuplicated(mbss$list_name))

# SRBC ---------------------------------------------------------------------------
srbc_cfg <- cfg$taxa_lists$srbc
# The SRBC sheet has two blank columns and a note in the header row; only the
# name and count columns are used.
srbc_raw <- readxl::read_excel(file.path(path_raw, srbc_cfg$file),
                               sheet = srbc_cfg$sheet,
                               .name_repair = "unique_quiet")

srbc <- srbc_raw |>
  transmute(
    srbc_name_original = .data[[srbc_cfg$name_column]],
    list_name          = clean_name(srbc_name_original),
    srbc_occurrences   = as.integer(.data[[srbc_cfg$count_column]])
  ) |>
  filter(!is.na(srbc_name_original)) |>
  mutate(srbc_prop_samples = srbc_occurrences / srbc_cfg$n_samples)

stopifnot(!anyDuplicated(srbc$list_name))

# Combine ------------------------------------------------------------------------
# Join on the cleaned name. Names that differ only by spelling or synonymy
# (e.g., Ceratopsyche vs Hydropsyche) are NOT merged here; that is handled in
# script 02, where every name is resolved against NCBI and GBIF.
taxa <- full_join(mbss, srbc, by = "list_name") |>
  mutate(
    in_mbss = !is.na(mbss_name_original),
    in_srbc = !is.na(srbc_name_original),
    entry_type = case_when(
      str_detect(list_name, "/") ~ "slash",
      str_detect(list_name, regex("( [A-D]$| genus [A-D]$| group$)",
                                  ignore_case = TRUE)) ~ "informal",
      TRUE ~ "standard"
    )
  ) |>
  arrange(list_name) |>
  mutate(taxon_id = sprintf("T%04d", row_number()), .before = 1) |>
  relocate(list_name, entry_type, in_mbss, in_srbc, mbss_name_original,
           srbc_name_original, srbc_occurrences, srbc_prop_samples, .after = taxon_id)

write_out(taxa, file.path(path_processed, "taxa_combined.csv"))

# Summary ------------------------------------------------------------------------
message("\nEntries: ", nrow(taxa),
        " | MBSS: ", sum(taxa$in_mbss),
        " | SRBC: ", sum(taxa$in_srbc),
        " | both: ", sum(taxa$in_mbss & taxa$in_srbc))
print(count(taxa, entry_type))
