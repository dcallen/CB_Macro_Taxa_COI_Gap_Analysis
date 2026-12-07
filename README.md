# Chesapeake Bay macroinvertebrate COI reference gap analysis

Would DNA metabarcoding of COI detect the benthic macroinvertebrate taxa used in
Chesapeake Bay watershed biomonitoring? This pipeline cross-references the
Maryland Biological Stream Survey (MBSS) and Susquehanna River Basin Commission
(SRBC) taxa lists against COI reference sequences in GenBank, BOLD and MIDORI2,
and checks in silico whether those sequences cover the amplicons of eight
commonly used COI primer pairs.

## Status

| Step | Script | Status |
|---|---|---|
| Import and combine taxa lists | `Scripts/01_import_taxa.R` | done |
| Resolve names (NCBI, GBIF, manual overrides) | `Scripts/02_resolve_names.R` | done; all names reviewed |
| Download GenBank COI | `Scripts/03_download_genbank.R` | done (stage 1 counts, stage 2 records) |
| Extract BOLD COI from snapshot | `Scripts/04_bold_snapshot.R` | done |
| Download MIDORI2 COI | `Scripts/05_download_midori.R` | done |
| In silico primer check | `Scripts/06_insilico_primers.R` | done |
| Coverage summaries | `Scripts/07_summarize_coverage.R` | done |
| Figures and study extent map | `Scripts/08_figures_map.R` | done |
| Results report | `Scripts/09_report.R` | done |

## Running it

1. Open `CB_Macro_Taxa_COI_Gap_Analysis.Rproj` in RStudio. This sets the working directory to the repo root, which all scripts expect.
2. First time only: install packages and lock versions with renv:
   ```r
   install.packages("renv")
   renv::init()      # records package versions in renv.lock (commit that file)
   ```
   Later, `renv::restore()` recreates the same package versions on any machine.
3. API keys (needed from script 03 on) go in your personal `~/.Renviron` file (open it with `usethis::edit_r_environ()`), outside the repo, so they are never committed. Each user adds their own keys:
   ```
   ENTREZ_KEY=your_ncbi_api_key
   ```
4. Run everything with `source("run_all.R")`, or run scripts one at a time in order.

Script 03 runs in two stages. Stage 1 counts COI records in GenBank for every search
name. After reviewing those totals, set `stage2: true` under `databases: genbank:` in
`config.yml` and rerun to download full records for entries at family level and below.
Script 03 needs the `rentrez` and `xml2` packages: `install.packages(c("rentrez", "xml2"))`.

Script 04 reads a BOLD public data package (quarterly snapshot) that you download once:
create a free BOLD account, go to BOLD Data Packages (https://boldsystems.org/?p=21708),
download the snapshot named in `config.yml` (currently BOLD_Public.02-Oct-2026, "Data package
(tar.gz compressed)") and put the .tar.gz in `Data/Raw` without unpacking it. The file is several
GB and is gitignored. Script 04 needs the `data.table` package and reads the archive in one
streaming pass (roughly 30-60 minutes, run once; results are cached).

Script 05 reads the MIDORI2 reference set, also downloaded once by hand: from the Zenodo
record for the release named in `config.yml` (currently GB274, https://doi.org/10.5281/zenodo.24122066),
download `MIDORI2_GB274_QIIME_sp.zip` and put it in `Data/Raw` without unzipping it (about
600 MB, gitignored). The script uses the CO1 files in its `uniq` folder: all unique sequences per
species, with names such as "sp." and "cf." kept. MIDORI2 sequences carry NCBI taxon IDs, so
search names are matched by taxon ID like the GenBank search; subfamilies, tribes and other ranks
MIDORI2 does not carry are matched through their member genera in NCBI taxonomy. MIDORI2 has no
collection locality, so there are no North American counts. The script also compares MIDORI2
accessions with the GenBank download from script 03 (`midori_genbank_comparison.csv`).

Script 06 checks the eight primer pairs against the sequences sampled by scripts 03-05 (up to
1,000 per search name and database). Each sequence is aligned to the closest of nine complete
reference COI genes listed in `config.yml` (Drosophila yakuba as the numbering standard, plus
Chironomus, a mayfly, stonefly and caddisfly, Hyalella, Physella, Musculium and Tubifex; unionid
mussels are left out because of their doubly inherited mitochondrial genomes). The references only
locate the primer sites; mismatches are counted against each sequence's own bases. For every
sequence and primer pair the script records whether the sequence covers the amplicon and, for each
primer whose binding site it covers, the number of mismatches and whether one falls in the last
3 bases at the 3' end. Most barcode sequences have the Folmer primers trimmed off, so the primers at
the ends of the barcode region (LCO1490, fwhF1, jgHCO2198, BR2) can only be scored on longer
sequences; the summary reports how many sequences were scored for each primer. Databases are kept
separate here and pooled in script 07. Script 06 needs Biostrings and pwalign from Bioconductor:
```r
install.packages("BiocManager")
BiocManager::install(c("Biostrings", "pwalign"))
```
It aligns about 860,000 sequences, which takes roughly an hour on 4 cores (set `cores` under
`primer_check` in `config.yml`); results are cached, so later runs only redo what changed.

Script 07 brings everything together for each list entry, under the strict and broad search
names: COI records per database and pooled (duplicates removed across databases by GenBank
accession), North American records, a record-count band (0, 1-9, 10-99, 100+), and, for entries at
family level and below, whether a reference spans each primer pair's amplicon and a primer verdict.
A primer "fits" a sequence with at most 2 mismatches; the verdict is good (at least 90% of scored
sequences fit and under 10% have a 3' mismatch), moderate (at least 50% fit), poor, or not
assessable (fewer than 5 scored sequences). Each primer is rated separately and the pair gets the
worse of the two, or the one that could be assessed. These thresholds are in `config.yml`. Informal
groups are only ever searched at a broader rank, so they count as covered under the broad scope
only. Outputs: `coverage_by_entry.csv`, `primer_verdicts.csv`, `coverage_summary.csv` and `gaps.csv`.

Script 08 makes the figures and tables in `Outputs/`: a study extent map (Chesapeake Bay
watershed with state boundaries inside it, Maryland for MBSS and the Susquehanna River Basin for
SRBC highlighted; MBSS sites are too dense to map usefully, so no site points are shown), record
depth by group, coverage by database, primer verdicts by group, and the mismatch profile of each
primer; plus `gap_table.csv` and `group_summary.csv`. Figures use the strict search names; broad
versions are saved with `_broad`. Reporting groups are defined in `config.yml` (`figures:`).
Boundaries come from the US Census (tigris) and the USGS Watershed Boundary Dataset (nhdplusTools)
and are cached in `Data/Downloads/boundaries`:
```r
install.packages(c("ggplot2", "patchwork", "sf", "tigris", "nhdplusTools"))
```

Script 09 writes `Outputs/report.md`, a summary of the results with the figures embedded, and `Outputs/report.html`, a self-contained copy that opens in any browser (needs rmarkdown and pandoc, which come with RStudio). Every
number in it is computed from the outputs of scripts 02-08, so it refreshes when the pipeline is rerun.

Script 02 needs internet access. On its first run it downloads a local copy of NCBI
taxonomy (via taxizedb, stored outside the repo) and queries GBIF for every name.
Results are cached in `Data/Downloads/name_resolution/`, so later runs only query new names.

## Folder layout

```
config.yml             all settings (thresholds, caps, database releases)
run_all.R              runs the scripts in order
Scripts/               numbered pipeline scripts + helper functions
Data/Raw/              original taxa lists and site list; never modified
Data/Manual/           hand-edited inputs, tracked in git:
  primers.csv            primer sequences, amplicon lengths, citations
  name_overrides.csv     spelling fixes, exclusions, extra search names, review notes
Data/Downloads/        database downloads and caches (gitignored; re-created by scripts)
Data/Processed/        cleaned tables produced by the scripts
Outputs/               figures and summary tables
Papers/                primer source papers
```

## Decisions (set in config.yml)

- Slash entries (e.g. Physa/Physella): each part searched separately; the entry counts as covered if any part is covered.
- Informal groups (e.g. Orthocladiinae A): searched at the next valid rank up (tribe, then subfamily, then family), taken from the MBSS columns or, where MBSS leaves a rank blank, from NCBI taxonomy; flagged as resolved to a higher rank.
- Taxonomy: every name is matched to NCBI taxonomy (used by GenBank and MIDORI) and the GBIF backbone; synonyms and accepted names are added as extra search names. Spelling fixes and judgment calls go in `Data/Manual/name_overrides.csv`, each with a reason.
- Primer check: run only for entries resolved to family or below; higher ranks get record counts only. Up to 1,000 sequences per taxon (random, fixed seed).
- Primer mismatches: raw counts kept; summarized as 0, 1–2, 3–4, >4, plus a flag for any mismatch in the last 3 bases at the 3' end. Inosine treated as N.
- Geography: counts reported in total and for North America.
- Strict vs broad coverage: every search name is labeled `listed` (the name on the list), `same_taxon` (synonyms, alternate spellings, NCBI's current name for the same taxon) or `broader` (a lumped or higher taxon, e.g. Macromia for Didymops). Strict coverage counts listed + same_taxon names; broad coverage counts all of them. Informal groups are searched at a higher rank, so they only count toward broad coverage.

## Reviewing name resolution

After script 02, check `Data/Processed/names_needing_review.csv`. For each flagged name,
add a row to `Data/Manual/name_overrides.csv`:

| action | effect |
|---|---|
| `replace` | search `value` instead of the listed name |
| `exclude` | drop the entry from the analysis (reason recorded) |
| `add_search_name` | also search `value`, e.g. an older name the databases still use; set `label` to `same_taxon` (default) or `broader` |
| `drop_search_name` | do not search `value` for this entry, e.g. a wrong match from GBIF |
| `relabel` | change the label of search name `value` to `label` (`same_taxon` or `broader`) |
| `review` | no change; keeps the note visible in the review table |
| `accept` | no change; records that you reviewed the result and accepted it, and removes it from the review table |

Then rerun script 02. The full record of how every name was handled is in
`Data/Processed/name_crosswalk.csv`.

## Primer pairs

| Pair | Forward | Reverse | Amplicon (bp) |
|---|---|---|---|
| B/ArR5 | B | ArR5 | 310 |
| LCO1490/230_R | LCO1490 | 230_R | 229 |
| Leray | mlCOIintF | jgHCO2198 | 313 |
| BF1/BR2 | BF1 | BR2 | 316 |
| BF2/BR2 | BF2 | BR2 | 421 |
| fwhF1/fwhR1 | fwhF1 | fwhR1 | 178 |
| fwhF2/fwhR2n | fwhF2 | fwhR2n | 205 |
| fwhF2/EPTDr2n | fwhF2 | EPTDr2n | 142 |

Sequences and full citations are in `Data/Manual/primers.csv`. Primer sets follow
Hajibabaei et al. (2019, PLOS ONE 14:e0220953) and Leese et al. (2021, Environmental DNA 3:261–276).

## Data sources

- GenBank (NCBI Nucleotide), queried with E-utilities via rentrez; query strings and dates are logged in `Data/Downloads/genbank/query_log.csv`.
- BOLD public data package, snapshot of 02-Oct-2026 (`BOLD_Public.02-Oct-2026.tar.gz`). Cite BOLD as: Ratnasingham S, Wei C, Chan D, Agda J, Agda J, Ballesteros-Mejia L, Ait Boutou H, El Bastami Z M, Ma E, Manjunath R, Rea D, Ho C, Telfer A, McKeowan J, Rahulan M, Steinke C, Dorsheimer J, Milton M, Hebert PDN (2024). BOLD v4: A Centralized Bioinformatics Platform for DNA-Based Biodiversity Data. In DNA Barcoding: Methods and Protocols, pp. 403–441. Chapter 26. New York, NY: Springer US. https://bench2.boldsystems.org/libhtml_v3/static/BOLD4_2024.pdf
- MIDORI2 reference database, release GB274, CO1, UNIQ NUC_SP QIIME files (Zenodo, https://doi.org/10.5281/zenodo.24122066). Cite MIDORI2 as: Leray M, Knowlton N, Machida RJ (2022). MIDORI2: A collection of quality controlled, preformatted, and regularly updated reference databases for taxonomic assignment of eukaryotic mitochondrial sequences. Environmental DNA 4:894–907. https://doi.org/10.1002/edn3.303
- NCBI Taxonomy (local copy via taxizedb) and the GBIF Backbone Taxonomy (checklist key in `config.yml`) for name resolution.
