# 08_figures_map.R --------------------------------------------------------------------
# Figures and tables from the coverage results of script 07.
#
#   Fig 1  Study extent map: Chesapeake Bay watershed with state boundaries inside it,
#          Maryland (MBSS) and the Susquehanna River Basin (SRBC) highlighted, and an
#          eastern US inset. No site points.
#   Fig 2  Record depth by group: share of entries with 0, 1-9, 10-99 and 100+ COI records.
#   Fig 3  Coverage by database: % of entries with records in GenBank, BOLD, MIDORI2 and
#          pooled, and pooled North American records, by group.
#   Fig 4  Primer pairs by group: % of entries rated "good" (heatmap), with the overall
#          split of verdicts per pair.
#   Fig 5  Mismatch profile of each primer over all scored sequences, with the number of
#          sequences each primer could be scored on.
# Figures 2-4 use the strict search names; broad versions are saved with "_broad" for a
# supplement. Each figure is saved as PNG and PDF in Outputs/figures.
#
# Tables (Outputs/tables):
#   gap_table.csv       entries with no COI records, or none from North America
#   group_summary.csv   per list x group: entries, coverage, record depth, primer verdicts
#
# Reporting groups, map settings and figure size are in config.yml (figures:).
# Needs: ggplot2, patchwork, sf, tigris, nhdplusTools
#   install.packages(c("ggplot2", "patchwork", "sf", "tigris", "nhdplusTools"))

source("Scripts/00_setup.R")
for (p in c("ggplot2", "patchwork", "sf", "data.table")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Install ", p, ": see the header of this script")
}
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(data.table) })

fg <- cfg$figures
dir_fig <- file.path(path_outputs, "figures"); dir.create(dir_fig, recursive = TRUE, showWarnings = FALSE)
dir_tab <- file.path(path_outputs, "tables");  dir.create(dir_tab, recursive = TRUE, showWarnings = FALSE)
proc <- function(f) file.path(path_processed, f)
save_fig <- function(p, name, height, width = fg$width_in) {
  for (ext in c("png", "pdf")) {
    ggsave(file.path(dir_fig, paste0(name, ".", ext)), p, width = width, height = height,
           dpi = fg$dpi, bg = "white")
  }
  message("  ", name)
}
theme_set(theme_minimal(base_size = 9) +
            theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
                  legend.position = "bottom", plot.title.position = "plot"))
okabe <- c(good = "#009E73", moderate = "#E69F00", poor = "#D55E00", `not assessable` = "grey80")

# Entries and reporting groups ------------------------------------------------------------
entries <- fread(proc("coverage_by_entry.csv"))[excluded == FALSE]
taxa <- fread(proc("taxa_combined.csv"), colClasses = "character")
cw <- fread(proc("name_crosswalk.csv"), colClasses = "character",
            select = c("taxon_id", "ncbi_lineage"))
lin <- cw[ncbi_lineage != "", .(ncbi_lineage = ncbi_lineage[1]), by = taxon_id]
tax_text <- merge(taxa[, .(taxon_id, list_name, mbss_phylum, mbss_class, mbss_order, mbss_family)],
                  lin, by = "taxon_id", all.x = TRUE)
tax_text[, tokens := lapply(paste(list_name, mbss_phylum, mbss_class, mbss_order, mbss_family,
                                  ncbi_lineage, sep = ";"),
                            \(x) unique(trimws(unlist(strsplit(x, "[;/ ]+")))))]
group_levels <- vapply(fg$groups, \(g) g$group, character(1))
assign_group <- function(tok, name) {
  if (!is.null(fg$group_overrides[[name]])) return(fg$group_overrides[[name]])
  for (g in fg$groups) if (length(g$match) && any(unlist(g$match) %in% tok)) return(g$group)
  group_levels[length(group_levels)]
}
tax_text[, report_group := mapply(assign_group, tokens, list_name)]
entries <- merge(entries, tax_text[, .(taxon_id, report_group)], by = "taxon_id")
entries[, report_group := factor(report_group, levels = group_levels)]

# One row per entry per list it is on
by_list <- rbind(entries[in_mbss == TRUE][, list := "MBSS"], entries[in_srbc == TRUE][, list := "SRBC"])
by_list[, list := factor(list, levels = c("MBSS", "SRBC"))]
n_lab <- by_list[, .(n_group = .N), by = .(list, report_group)]
# group labels with entry counts, per list
lab_fun <- function(d) {
  d <- merge(d, n_lab, by = c("list", "report_group"))
  d[, group_lab := factor(paste0(report_group, " (", n_group, ")"))]
  d
}

# Fig 1: study extent map ------------------------------------------------------------------
message("Figures:")
mp <- fg$map
dir_b <- file.path(path_downloads, "boundaries"); dir.create(dir_b, showWarnings = FALSE)
cached <- function(file, fetch) {
  f <- file.path(dir_b, file)
  if (file.exists(f)) return(sf::st_read(f, quiet = TRUE))
  x <- fetch()
  sf::st_write(x, f, quiet = TRUE)
  x
}
map_ok <- tryCatch({
  for (p in c("tigris", "nhdplusTools")) if (!requireNamespace(p, quietly = TRUE)) stop("install ", p)
  states <- cached(paste0("states_cb_", mp$census_year, ".gpkg"), function() {
    options(tigris_use_cache = FALSE)
    tigris::states(cb = TRUE, resolution = "5m", year = mp$census_year, progress_bar = FALSE)
  })
  hucs <- cached("chesapeake_huc4.gpkg", function() {
    nhdplusTools::get_huc(id = unlist(mp$chesapeake_huc4), type = "huc04")
  })
  TRUE
}, error = function(e) { message("  Map skipped (boundaries unavailable: ", conditionMessage(e), ")"); FALSE })

if (map_ok) {
  sf::sf_use_s2(FALSE)
  crs <- 5070                                                      # CONUS Albers
  states <- sf::st_transform(sf::st_make_valid(states), crs)
  hucs <- sf::st_transform(sf::st_make_valid(hucs), crs)
  huc_col <- intersect(c("huc4", "HUC4", "huc_4"), names(hucs))[1]
  ws <- sf::st_union(hucs) |> sf::st_make_valid()
  srb <- sf::st_union(hucs[hucs[[huc_col]] == mp$susquehanna_huc4, ])
  md <- states[states$STUSPS == mp$mbss_state, ]
  # land inside the watershed (cartographic state boundaries leave the Bay as water)
  land <- suppressWarnings(sf::st_intersection(states[, "STUSPS"], ws))
  land <- land[sf::st_dimension(land) == 2, ]
  lab <- suppressWarnings(sf::st_point_on_surface(
    land |> dplyr::group_by(STUSPS) |> dplyr::summarise(.groups = "drop")))
  areas <- rbind(sf::st_sf(area = "MBSS (Maryland)", geometry = sf::st_geometry(md)),
                 sf::st_sf(area = "SRBC (Susquehanna River Basin)", geometry = srb))
  areas$area <- factor(areas$area, levels = c("MBSS (Maryland)", "SRBC (Susquehanna River Basin)"))
  bb <- sf::st_bbox(sf::st_buffer(sf::st_union(ws, sf::st_union(md)), 15000))   # whole of Maryland in view
  main <- ggplot() +
    geom_sf(data = sf::st_sf(geometry = ws), fill = "#d4e6f1", colour = NA) +            # water
    geom_sf(data = land, fill = "grey96", colour = "grey55", linewidth = 0.25) +
    geom_sf(data = areas, aes(fill = area), colour = NA, alpha = 0.45) +
    geom_sf(data = sf::st_sf(geometry = ws), fill = NA, colour = "grey20", linewidth = 0.6) +
    geom_sf_text(data = lab, aes(label = STUSPS), size = 2.6, colour = "grey30") +
    scale_fill_manual(values = c("MBSS (Maryland)" = "#E69F00",
                                 "SRBC (Susquehanna River Basin)" = "#0072B2"), name = NULL) +
    coord_sf(xlim = bb[c(1, 3)], ylim = bb[c(2, 4)], expand = FALSE) +
    labs(caption = "Outline: Chesapeake Bay watershed (USGS WBD HUC-4 0205-0208). Boundaries: US Census, USGS.") +
    theme_void(base_size = 9) +
    theme(legend.position = "bottom", plot.caption = element_text(size = 6, colour = "grey40"))
  east <- states[states$STUSPS %in% unlist(mp$inset_states), ]
  inset <- ggplot() +
    geom_sf(data = east, fill = "grey92", colour = "grey70", linewidth = 0.15) +
    geom_sf(data = sf::st_sf(geometry = ws), fill = "grey30", colour = NA) +
    theme_void() + theme(panel.border = element_rect(fill = NA, colour = "grey50", linewidth = 0.3),
                         panel.background = element_rect(fill = "white", colour = NA))
  fig1 <- main + inset_element(inset, left = 0.0, bottom = 0.68, right = 0.3, top = 1.0)
  save_fig(fig1, "fig1_study_extent", height = 7.5)
}

# Figures 2-4, strict and broad --------------------------------------------------------------
verdicts <- fread(proc("primer_verdicts.csv"))
verdicts <- merge(verdicts, entries[, .(taxon_id, report_group)], by = "taxon_id")
pair_order <- unique(fread(file.path(path_manual, cfg$manual_files$primers))[, pair_name])

for (sc in c("strict", "broad")) {
  sfx <- if (sc == "strict") "" else "_broad"
  col <- function(x) paste0(x, "_", sc)

  # Fig 2: record depth
  d2 <- by_list[, .(list, report_group, band = get(paste0("band_", sc, "_pooled")))]
  d2 <- d2[, .N, by = .(list, report_group, band)]
  d2[, pct := 100 * N / sum(N), by = .(list, report_group)]
  d2[, band := factor(band, levels = c("100+", "10-99", "1-9", "0"))]
  d2 <- lab_fun(d2)
  d2[, group_lab := factor(group_lab, levels = rev(unique(group_lab[order(report_group)])))]
  fig2 <- ggplot(d2, aes(pct, group_lab, fill = band)) +
    geom_col(width = 0.75) +
    facet_wrap(~list, scales = "free_y") +
    scale_fill_manual(values = c(`100+` = "#08519c", `10-99` = "#4292c6", `1-9` = "#9ecae1", `0` = "#d9d9d9"),
                      name = "COI records (pooled)", breaks = c("0", "1-9", "10-99", "100+")) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.03)), labels = \(x) paste0(x, "%")) +
    labs(x = "Share of list entries", y = NULL,
         title = paste0("COI reference records per list entry (", sc, " search names)"))
  save_fig(fig2, paste0("fig2_record_depth", sfx), height = 5)

  # Fig 3: coverage by database
  d3 <- rbindlist(list(
    by_list[, .(list, report_group, measure = "GenBank", v = get(paste0("n_", sc, "_genbank")) > 0)],
    by_list[, .(list, report_group, measure = "BOLD", v = get(paste0("n_", sc, "_bold")) > 0)],
    by_list[, .(list, report_group, measure = "MIDORI2", v = get(paste0("n_", sc, "_midori")) > 0)],
    by_list[, .(list, report_group, measure = "Pooled", v = get(col("covered")))],
    by_list[, .(list, report_group, measure = "Pooled, North American", v = get(col("covered_na")) %in% TRUE)]))
  d3 <- d3[, .(pct = 100 * mean(v)), by = .(list, report_group, measure)]
  d3[, measure := factor(measure, levels = c("GenBank", "BOLD", "MIDORI2", "Pooled", "Pooled, North American"))]
  d3 <- lab_fun(d3)
  d3[, group_lab := factor(group_lab, levels = rev(unique(group_lab[order(report_group)])))]
  fig3 <- ggplot(d3, aes(pct, group_lab, colour = measure, shape = measure)) +
    geom_point(size = 1.8, alpha = 0.85) +
    facet_wrap(~list, scales = "free_y") +
    scale_colour_manual(values = c(GenBank = "#56B4E9", BOLD = "#E69F00", MIDORI2 = "#CC79A7",
                                   Pooled = "black", `Pooled, North American` = "#009E73"), name = NULL) +
    scale_shape_manual(values = c(GenBank = 16, BOLD = 17, MIDORI2 = 15, Pooled = 1,
                                  `Pooled, North American` = 4), name = NULL) +
    scale_x_continuous(labels = \(x) paste0(x, "%")) +
    labs(x = "Entries with at least one COI record", y = NULL,
         title = paste0("Coverage by database (", sc, " search names)"))
  save_fig(fig3, paste0("fig3_coverage_by_database", sfx), height = 5)

  # Fig 4: primer verdicts
  v <- verdicts[scope == sc]
  v_list <- rbind(v[in_mbss == TRUE][, list := "MBSS"], v[in_srbc == TRUE][, list := "SRBC"])
  v_list[, `:=`(list = factor(list, levels = c("MBSS", "SRBC")),
                pair_name = factor(pair_name, levels = pair_order),
                report_group = factor(report_group, levels = group_levels))]
  h <- v_list[, .(pct_good = 100 * mean(verdict == "good"), n = .N), by = .(list, report_group, pair_name)]
  h[, report_group := factor(report_group, levels = rev(group_levels))]
  heat <- ggplot(h, aes(pair_name, report_group, fill = pct_good)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = round(pct_good), colour = pct_good > 55), size = 2.1, show.legend = FALSE) +
    facet_wrap(~list) +
    scale_fill_viridis_c(option = "mako", direction = -1, limits = c(0, 100), name = "% of entries rated good") +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15")) +
    labs(x = NULL, y = NULL) +
    theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())
  overall <- v_list[, .N, by = .(list, pair_name, verdict)]
  overall[, `:=`(pct = 100 * N / sum(N), verdict = factor(verdict, levels = rev(names(okabe)))),
          by = .(list, pair_name)]
  bars <- ggplot(overall, aes(pct, pair_name, fill = verdict)) +
    geom_col(width = 0.7) +
    facet_wrap(~list) +
    scale_y_discrete(limits = rev(pair_order)) +
    scale_fill_manual(values = okabe, name = "Primer verdict", breaks = names(okabe)) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.03)), labels = \(x) paste0(x, "%")) +
    labs(x = "Share of entries (family level and below)", y = NULL)
  fig4 <- heat / bars + plot_layout(heights = c(3, 1.2)) +
    plot_annotation(title = paste0("In silico primer fit by group (", sc, " search names)"),
                    caption = paste0("Good: >= ", cfg$coverage$verdict$good_min_pct, "% of scored sequences with <= ",
                                     cfg$coverage$verdict$max_mismatches_ok, " mismatches on the worse primer and < ",
                                     cfg$coverage$verdict$good_max_pct_3prime, "% with a 3' mismatch."))
  save_fig(fig4, paste0("fig4_primer_verdicts", sfx), height = 8.5)
}

# Fig 5: mismatch profile per primer --------------------------------------------------------------
prof <- fread(proc("primer_mismatch_profiles.csv"))
primers_tbl <- unique(fread(file.path(path_manual, cfg$manual_files$primers))[, .(primer, direction)])
prof <- merge(prof, primers_tbl, by = c("primer", "direction"))
pl <- melt(prof, id.vars = c("primer", "direction", "n_scored", "n_3prime"),
           measure.vars = c("n_0", "n_1_2", "n_3_4", "n_gt4"), variable.name = "bin", value.name = "n")
pl[, `:=`(pct = 100 * n / n_scored,
          bin = factor(bin, levels = rev(c("n_0", "n_1_2", "n_3_4", "n_gt4")),
                       labels = rev(c("0", "1-2", "3-4", ">4"))))]
prof[, label := paste0(primer, " (", direction, ")  n = ", format(n_scored, big.mark = ","))]
ord <- prof[order(direction, -n_0 / n_scored), label]
pl <- merge(pl, prof[, .(primer, direction, label)], by = c("primer", "direction"))
pl[, label := factor(label, levels = rev(ord))]
prof[, label := factor(label, levels = rev(ord))]
fig5a <- ggplot(pl, aes(pct, label, fill = bin)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = c(`0` = "#08519c", `1-2` = "#6baed6", `3-4` = "#fdae6b", `>4` = "#d94801"),
                    name = "Mismatches", breaks = c("0", "1-2", "3-4", ">4")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.03)), labels = \(x) paste0(x, "%")) +
  labs(x = "Share of scored sequences", y = NULL)
fig5b <- ggplot(prof, aes(100 * n_3prime / n_scored, label)) +
  geom_col(width = 0.75, fill = "grey45") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.03)), labels = \(x) paste0(x, "%")) +
  labs(x = "With a 3' mismatch", y = NULL) +
  theme(axis.text.y = element_blank())
fig5 <- fig5a + fig5b + plot_layout(widths = c(3, 1), guides = "collect") +
  plot_annotation(title = "Primer mismatches against reference sequences",
                  caption = "n = sequences that cover the primer's binding site (de-duplicated across databases).")
save_fig(fig5, "fig5_primer_mismatch_profiles", height = 4.5)

# Tables ---------------------------------------------------------------------------------------------
gap <- rbind(
  entries[covered_broad == FALSE, .(taxon_id, list_name, report_group, gap = "No COI records")],
  entries[covered_broad == TRUE & covered_strict == FALSE,
          .(taxon_id, list_name, report_group, gap = "No records under its own name (covered by broader or related names)")],
  entries[covered_strict == TRUE & covered_na_strict %in% FALSE,
          .(taxon_id, list_name, report_group, gap = "No North American records")])
gap <- merge(gap, entries[, .(taxon_id, in_mbss, in_srbc, rank)], by = "taxon_id")
gap[, lists := fifelse(in_mbss & in_srbc, "MBSS, SRBC", fifelse(in_mbss, "MBSS", "SRBC"))]
gap <- gap[order(gap, report_group, list_name), .(gap, group = report_group, entry = list_name, rank, lists)]
write_out(as_tibble(gap), file.path(dir_tab, "gap_table.csv"))

vs <- verdicts[scope == "strict"]
vs <- rbind(vs[in_mbss == TRUE][, list := "MBSS"], vs[in_srbc == TRUE][, list := "SRBC"])
good <- dcast(vs[, .(pct_good = round(100 * mean(verdict == "good"), 1)), by = .(list, report_group, pair_name)],
              list + report_group ~ pair_name, value.var = "pct_good")
setnames(good, -(1:2), paste0("pct_good_", names(good)[-(1:2)]))
gs <- by_list[, .(n_entries = .N,
                  pct_records_strict = round(100 * mean(covered_strict), 1),
                  pct_records_broad = round(100 * mean(covered_broad), 1),
                  pct_north_america_strict = round(100 * mean(covered_na_strict %in% TRUE), 1),
                  pct_100plus_strict = round(100 * mean(band_strict_pooled == "100+"), 1)),
              by = .(list, report_group)]
gs <- merge(gs, good, by = c("list", "report_group"), all.x = TRUE)
setorder(gs, list, report_group)
setnames(gs, "report_group", "group")
write_out(as_tibble(gs), file.path(dir_tab, "group_summary.csv"))

message("Figures in ", dir_fig, "; tables in ", dir_tab)
