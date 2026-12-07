# COI reference coverage for Chesapeake Bay benthic macroinvertebrates

Generated 07 December 2026 by `Scripts/09_report.R`. All numbers below are computed from the pipeline outputs and refresh on rerun.

## Question

Would DNA metabarcoding of the mitochondrial COI gene, with any of eight published primer pairs, return database matches for the benthic macroinvertebrate taxa used in two Chesapeake Bay biomonitoring programs: the Maryland Biological Stream Survey (MBSS) and the Susquehanna River Basin Commission (SRBC)? For each taxon on the two lists we asked (1) whether GenBank, BOLD and MIDORI2 hold COI reference sequences for it, including from North America; (2) whether those references span each primer pair's amplicon, so that a metabarcoding read could be matched; and (3) how well each primer matches the taxon's sequences in silico.

![Figure 1. Study extent. The MBSS list covers Maryland; the SRBC list covers the Susquehanna River Basin. Both lie within the Chesapeake Bay watershed.](figures/fig1_study_extent.png)

*Figure 1. Study extent. The MBSS list covers Maryland; the SRBC list covers the Susquehanna River Basin. Both lie within the Chesapeake Bay watershed.*

## Data and methods in brief

- **Taxa lists.** 798 list entries (750 MBSS and 352 SRBC; 314 on both). 10 entries were set aside as terrestrial or incidental bycatch and are not counted below.
- **Names.** Each entry was matched to NCBI Taxonomy and the GBIF Backbone. Searches used 2,152 search names: 795 listed names, 1,215 synonyms and alternate spellings of the same taxon, and 142 broader or related taxa. **Strict** coverage counts only the listed names and their synonyms; **broad** coverage also counts the broader taxa. Slash entries (e.g. *Physa/Physella*) count as covered if any part is; informal groups (e.g. *Orthocladiinae A*) are searched one rank up, so they are covered only under the broad scope.
- **Databases.** GenBank (queried 2026-11-17 to 2026-12-04; records downloaded in full up to 5,000 per name, otherwise sampled); the BOLD public data package (snapshot 2026-10-02, marker COI-5P); and MIDORI2 GB274 (CO1, NUC_SP, uniq). Pooled counts remove duplicates across databases by GenBank accession. North American records are those from United States, USA, Canada, Mexico (GenBank and BOLD; MIDORI2 carries no locality).
- **Primer check.** Up to 1,000 sequences per search name and database (entries at family level and below) were aligned to the closest of 9 complete reference COI genes to locate each primer site. Mismatches were counted against each sequence's own bases (degenerate primer bases match any compatible base; inosine as N). A primer **fits** a sequence with at most 2 mismatches. Per entry and pair the verdict is **good** if at least 90% of scored sequences fit the worse primer and under 10% have a mismatch in the 3 bases at the 3' end; **moderate** if at least 50% fit; **poor** otherwise; and **not assessable** with fewer than 5 scored sequences. Each primer is rated separately and the pair takes the worse rating, or the rating of the one primer that could be scored.

Table 1. Primer pairs (amplicon length excludes primers).

| Pair | Forward | Reverse | Amplicon (bp) | References |
| --- | --- | --- | ---: | --- |
| B/ArR5 | B | ArR5 | 310 | Hajibabaei M et al. 2012. BMC Ecology 12:28; Gibson J et al. 2014. PNAS 111:8007-8012 |
| LCO1490/230_R | LCO1490 | 230_R | 229 | Folmer O et al. 1994. Mol Mar Biol Biotechnol 3:294-299; Gibson J et al. 2015. PLOS ONE 10:e0138432 |
| mlCOIintF/jgHCO2198 (Leray) | mlCOIintF | jgHCO2198 | 313 | Leray M et al. 2013. Frontiers in Zoology 10:34; Geller J et al. 2013. Mol Ecol Resour 13:851-861 |
| BF1/BR2 | BF1 | BR2 | 316 | Elbrecht V & Leese F 2017. Front Environ Sci 5:11 |
| BF2/BR2 | BF2 | BR2 | 421 | Elbrecht V & Leese F 2017. Front Environ Sci 5:11 |
| fwhF1/fwhR1 | fwhF1 | fwhR1 | 178 | Vamos E et al. 2017. Metabarcoding and Metagenomics 1:e14625 |
| fwhF2/fwhR2n | fwhF2 | fwhR2n | 205 | Vamos E et al. 2017. Metabarcoding and Metagenomics 1:e14625 |
| fwhF2/EPTDr2n | fwhF2 | EPTDr2n | 142 | Vamos E et al. 2017. Metabarcoding and Metagenomics 1:e14625; Leese F et al. 2021. Environmental DNA 3:261-276 |

## Results

### Reference records

Reference coverage is close to complete. Under the strict scope, 97.6% of MBSS entries and 99.4% of SRBC entries have at least one COI record in the pooled databases, and 93.5% and 97.4% have at least one from North America (Table 2). Each database alone covers nearly as much, so pooling adds little; most entries are well represented, with 100 or more records (Figure 2).

Table 2. Entries with COI records, by database and scope.

| List | Scope | Entries | GenBank | BOLD | MIDORI2 | Pooled | North American (pooled) | 100+ records |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: |
| MBSS | strict | 750 | 719 (95.9%) | 714 (95.2%) | 713 (95.1%) | 732 (97.6%) | 701 (93.5%) | 73.7% |
| MBSS | broad | 750 | 737 (98.3%) | 729 (97.2%) | 737 (98.3%) | 742 (98.9%) | 715 (95.3%) | 76.1% |
| SRBC | strict | 352 | 346 (98.3%) | 343 (97.4%) | 344 (97.7%) | 350 (99.4%) | 343 (97.4%) | 78.1% |
| SRBC | broad | 352 | 348 (98.9%) | 347 (98.6%) | 348 (98.9%) | 351 (99.7%) | 346 (98.3%) | 79.3% |

![Figure 2. Pooled COI records per list entry, by group (strict search names).](figures/fig2_record_depth.png)

*Figure 2. Pooled COI records per list entry, by group (strict search names).*

![Figure 3. Entries with COI records in each database, pooled, and pooled from North America, by group (strict search names).](figures/fig3_coverage_by_database.png)

*Figure 3. Entries with COI records in each database, pooled, and pooled from North America, by group (strict search names).*

**Gaps.**

- No COI records in any database, even under broad names (8): Adicrophleps, Cantopelopia, Merycomyia, Micromenetus, Platysmittia, Tetragoneuria, Trepaxonemata, Unniella.
- No records under their own name, but covered by broader or related names (11): Empididae genus A, Orthocladiinae A, Orthocladiinae B, Orthocladiinae C, Orthocladiinae D, Polycentropus group, Stygonectes, Symposiocladius, Tanytarsini genus A, Thienemannimyia group, Zoraena. These are informal groups searched one rank up, or old names whose taxa are now filed under another name.
- Records exist, but none from North America (27): Anchytarsus, Apsectrotanypus, Batracobdella, Bethbilbeckia, Deronectes, Derovatellus, Doithrix, Ellipteroides, Georthocladius, Gonielmis, Guttipelopia, Heterotanytarsus, Hydrobia, Kloosia, Lipsothrix, Mesosmittia, Mooreobdella, Nymphomyia, Omisus, Orimarga, Padunia, Paracricotopus, Parasmittia, Probezzia, Scleroprocta, Suphisellus, Ulomorpha.

The full list is in `Outputs/tables/gap_table.csv`.

### Amplicon coverage and primer fit

For entries at family level and below, at least 96.1% have a reference sequence spanning each pair's amplicon (Table 3), so amplicon length matters little for whether a read can be matched. Primer fit differs much more between pairs. Among MBSS entries, **B/ArR5** is rated good for 93.6% of entries and **mlCOIintF/jgHCO2198 (Leray)** for 34.4% (Figure 4). Even B/ArR5 falls below 75% good for: Bivalvia, Other invertebrates.

Table 3. Amplicon coverage and primer verdicts by pair (strict search names, entries at family level and below).

| Pair | List | Entries | Amplicon covered | Good | Moderate | Poor | Not assessable |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B/ArR5 | MBSS | 720 | 97.2% | 93.6% | 0.3% | 1.4% | 4.7% |
| LCO1490/230_R | MBSS | 720 | 96.1% | 50.4% | 7.1% | 37.6% | 4.9% |
| mlCOIintF/jgHCO2198 (Leray) | MBSS | 720 | 96.9% | 34.4% | 54.6% | 6.1% | 4.9% |
| BF1/BR2 | MBSS | 720 | 96.9% | 88.6% | 6.0% | 0.6% | 4.9% |
| BF2/BR2 | MBSS | 720 | 96.7% | 87.9% | 6.0% | 1.2% | 4.9% |
| fwhF1/fwhR1 | MBSS | 720 | 96.1% | 87.4% | 6.9% | 0.7% | 5.0% |
| fwhF2/fwhR2n | MBSS | 720 | 97.4% | 45.1% | 46.2% | 3.8% | 4.9% |
| fwhF2/EPTDr2n | MBSS | 720 | 97.4% | 41.1% | 27.4% | 26.7% | 4.9% |
| B/ArR5 | SRBC | 333 | 99.7% | 97.0% | 0.3% | 1.5% | 1.2% |
| LCO1490/230_R | SRBC | 333 | 99.4% | 54.7% | 4.5% | 39.3% | 1.5% |
| mlCOIintF/jgHCO2198 (Leray) | SRBC | 333 | 99.7% | 29.1% | 59.2% | 10.2% | 1.5% |
| BF1/BR2 | SRBC | 333 | 99.7% | 91.6% | 6.6% | 0.3% | 1.5% |
| BF2/BR2 | SRBC | 333 | 99.4% | 91.6% | 5.7% | 1.2% | 1.5% |
| fwhF1/fwhR1 | SRBC | 333 | 99.4% | 88.9% | 8.7% | 0.9% | 1.5% |
| fwhF2/fwhR2n | SRBC | 333 | 99.7% | 41.4% | 50.5% | 6.6% | 1.5% |
| fwhF2/EPTDr2n | SRBC | 333 | 99.7% | 31.5% | 32.1% | 34.8% | 1.5% |

![Figure 4. Share of entries rated good for each primer pair, by group (top), and the overall split of verdicts (bottom).](figures/fig4_primer_verdicts.png)

*Figure 4. Share of entries rated good for each primer pair, by group (top), and the overall split of verdicts (bottom).*

Across all scored sequences (Table 4, Figure 5), the primer with the most 3'-end mismatches is **mlCOIintF** (19.4% of sequences). BR2, LCO1490, fwhF1, jgHCO2198 sit at the ends of the 658-bp barcode region, which most barcode sequences omit because the Folmer primers are trimmed off; they could only be scored on longer sequences, mainly whole mitochondrial genomes, so their results rest on far fewer sequences and pair verdicts involving them mostly reflect the other primer.

Table 4. Mismatches per primer over all scored sequences (de-duplicated across databases).

| Primer | Direction | Sequences scored | 0 mismatches | <= 2 | > 4 | 3' mismatch |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| B | F | 447,997 | 97.0% | 100.0% | 0.0% | 0.1% |
| BF1 | F | 455,792 | 66.2% | 99.2% | 0.0% | 0.0% |
| BF2 | F | 447,922 | 86.8% | 98.9% | 0.0% | 0.1% |
| fwhF1 | F | 8,767 | 69.8% | 98.0% | 0.6% | 0.2% |
| fwhF2 | F | 455,727 | 52.2% | 94.8% | 0.3% | 4.2% |
| mlCOIintF | F | 455,727 | 37.9% | 90.4% | 0.8% | 19.4% |
| LCO1490 | F | 8,657 | 12.0% | 18.9% | 41.4% | 5.4% |
| fwhR1 | R | 441,577 | 74.9% | 99.3% | 0.0% | 2.0% |
| ArR5 | R | 428,460 | 97.0% | 99.3% | 0.0% | 0.0% |
| BR2 | R | 25,122 | 93.8% | 98.9% | 0.3% | 0.3% |
| jgHCO2198 | R | 23,818 | 96.9% | 98.0% | 0.6% | 0.3% |
| fwhR2n | R | 428,460 | 53.5% | 96.4% | 0.2% | 12.0% |
| 230_R | R | 448,703 | 75.5% | 96.2% | 0.3% | 2.5% |
| EPTDr2n | R | 456,418 | 19.2% | 72.4% | 6.4% | 3.8% |

![Figure 5. Mismatch profile of each primer, with the share of sequences with a mismatch in the 3' end.](figures/fig5_primer_mismatch_profiles.png)

*Figure 5. Mismatch profile of each primer, with the share of sequences with a mismatch in the 3' end.*

### By group

Table 5. Coverage and percentage of entries rated good per primer pair, by list and group (strict search names).

| List | Group | Entries | Records (strict) % | Records (broad) % | North American (strict) % | 100+ records % | Good: B/ArR5 | Good: BF1/BR2 | Good: BF2/BR2 | Good: LCO1490/230_R | Good: fwhF1/fwhR1 | Good: fwhF2/EPTDr2n | Good: fwhF2/fwhR2n | Good: mlCOIintF/jgHCO2198 (Leray) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| MBSS | Chironomidae | 143 | 93 | 97.9 | 85.3 | 67.1 | 87.4 | 81.1 | 81.1 | 54.5 | 84.6 | 72.7 | 54.5 | 51.7 |
| MBSS | Other Diptera | 113 | 98.2 | 99.1 | 92 | 75.2 | 96.4 | 93.8 | 95.5 | 65.2 | 95.5 | 67 | 57.1 | 43.8 |
| MBSS | Ephemeroptera | 67 | 100 | 100 | 100 | 73.1 | 98.5 | 93.9 | 97 | 68.2 | 90.9 | 7.6 | 12.1 | 6.1 |
| MBSS | Plecoptera | 51 | 100 | 100 | 100 | 60.8 | 100 | 98 | 100 | 62 | 100 | 38 | 42 | 32 |
| MBSS | Trichoptera | 82 | 97.6 | 98.8 | 96.3 | 81.7 | 96.3 | 91.4 | 91.4 | 45.7 | 92.6 | 16 | 48.1 | 39.5 |
| MBSS | Coleoptera | 77 | 100 | 100 | 94.8 | 71.4 | 94.7 | 89.5 | 89.5 | 65.8 | 88.2 | 63.2 | 53.9 | 31.6 |
| MBSS | Odonata | 51 | 96.1 | 98 | 96.1 | 62.7 | 94 | 88 | 94 | 42 | 96 | 28 | 44 | 54 |
| MBSS | Hemiptera | 27 | 100 | 100 | 100 | 77.8 | 96.3 | 88.9 | 88.9 | 22.2 | 92.6 | 18.5 | 29.6 | 0 |
| MBSS | Megaloptera | 8 | 100 | 100 | 100 | 75 | 100 | 100 | 100 | 28.6 | 100 | 100 | 71.4 | 28.6 |
| MBSS | Lepidoptera | 5 | 100 | 100 | 100 | 100 | 100 | 75 | 75 | 25 | 75 | 25 | 100 | 75 |
| MBSS | Other insects | 10 | 100 | 100 | 100 | 90 | 100 | 100 | 100 | 37.5 | 87.5 | 12.5 | 62.5 | 37.5 |
| MBSS | Amphipoda | 9 | 100 | 100 | 100 | 88.9 | 100 | 100 | 0 | 25 | 75 | 0 | 0 | 0 |
| MBSS | Isopoda | 4 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 0 | 33.3 | 0 | 0 | 0 |
| MBSS | Decapoda | 8 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 0 | 87.5 | 12.5 | 12.5 | 12.5 |
| MBSS | Other crustaceans | 5 | 100 | 100 | 80 | 100 | 100 | 100 | 100 | 0 | 100 | 0 | 0 | 0 |
| MBSS | Gastropoda | 39 | 97.4 | 97.4 | 92.3 | 79.5 | 97.2 | 83.3 | 69.4 | 27.8 | 61.1 | 2.8 | 55.6 | 33.3 |
| MBSS | Bivalvia | 11 | 100 | 100 | 100 | 90.9 | 33.3 | 55.6 | 55.6 | 0 | 33.3 | 0 | 0 | 0 |
| MBSS | Hirudinea | 12 | 100 | 100 | 83.3 | 75 | 100 | 100 | 100 | 0 | 80 | 10 | 50 | 0 |
| MBSS | Oligochaeta | 14 | 100 | 100 | 85.7 | 85.7 | 100 | 75 | 75 | 16.7 | 50 | 8.3 | 25 | 0 |
| MBSS | Other invertebrates | 14 | 92.9 | 92.9 | 85.7 | 71.4 | 37.5 | 37.5 | 37.5 | 25 | 50 | 0 | 12.5 | 12.5 |
| SRBC | Chironomidae | 1 | 100 | 100 | 100 | 100 | 100 | 0 | 0 | 0 | 0 | 100 | 0 | 100 |
| SRBC | Other Diptera | 54 | 100 | 100 | 96.3 | 77.8 | 98.1 | 96.2 | 98.1 | 71.7 | 96.2 | 69.8 | 62.3 | 45.3 |
| SRBC | Ephemeroptera | 53 | 100 | 100 | 100 | 75.5 | 98.1 | 88.7 | 94.3 | 69.8 | 90.6 | 5.7 | 7.5 | 5.7 |
| SRBC | Plecoptera | 51 | 100 | 100 | 100 | 56.9 | 100 | 98 | 100 | 66 | 100 | 38 | 44 | 26 |
| SRBC | Trichoptera | 65 | 98.5 | 98.5 | 98.5 | 84.6 | 98.4 | 92.2 | 92.2 | 48.4 | 93.8 | 10.9 | 50 | 35.9 |
| SRBC | Coleoptera | 37 | 100 | 100 | 94.6 | 75.7 | 97.2 | 94.4 | 94.4 | 66.7 | 86.1 | 63.9 | 61.1 | 30.6 |
| SRBC | Odonata | 25 | 100 | 100 | 100 | 68 | 100 | 92 | 100 | 44 | 100 | 32 | 40 | 52 |
| SRBC | Hemiptera | 7 | 100 | 100 | 100 | 100 | 100 | 85.7 | 85.7 | 14.3 | 85.7 | 0 | 14.3 | 0 |
| SRBC | Megaloptera | 4 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 25 | 100 | 100 | 75 | 25 |
| SRBC | Lepidoptera | 3 | 100 | 100 | 100 | 100 | 100 | 50 | 50 | 50 | 100 | 50 | 100 | 50 |
| SRBC | Other insects | 2 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 100 |
| SRBC | Amphipoda | 7 | 85.7 | 100 | 85.7 | 85.7 | 100 | 100 | 0 | 20 | 60 | 0 | 0 | 0 |
| SRBC | Isopoda | 4 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 0 | 33.3 | 0 | 0 | 0 |
| SRBC | Decapoda | 4 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 0 | 75 | 0 | 0 | 25 |
| SRBC | Other crustaceans | 1 | 100 | 100 | 100 | 100 |  |  |  |  |  |  |  |  |
| SRBC | Gastropoda | 13 | 100 | 100 | 100 | 100 | 100 | 81.8 | 63.6 | 18.2 | 54.5 | 9.1 | 45.5 | 36.4 |
| SRBC | Bivalvia | 7 | 100 | 100 | 100 | 100 | 42.9 | 57.1 | 57.1 | 0 | 14.3 | 0 | 0 | 0 |
| SRBC | Hirudinea | 4 | 100 | 100 | 100 | 75 | 100 | 100 | 100 | 0 | 50 | 0 | 100 | 0 |
| SRBC | Oligochaeta | 2 | 100 | 100 | 50 | 100 | 100 | 100 | 100 | 0 | 100 | 0 | 0 | 0 |
| SRBC | Acari | 1 | 100 | 100 | 0 | 100 |  |  |  |  |  |  |  |  |
| SRBC | Other invertebrates | 7 | 100 | 100 | 85.7 | 85.7 | 50 | 50 | 50 | 25 | 50 | 0 | 25 | 25 |

## Caveats

- Coverage means at least one reference sequence; it does not guarantee that a read would be assigned to the right taxon, which also depends on how distinct the taxon's sequences are from its relatives and on the classifier.
- Amplicon coverage and primer verdicts come from samples of up to 1,000 sequences per search name and database, so a missing amplicon for a large name is a sample result, not proof of absence.
- GenBank records were downloaded in full only up to 5,000 per name; pooled counts that include a larger name are lower bounds. Entries above family level have query counts only.
- In silico mismatches are a guide to amplification, not a substitute for testing: PCR tolerance depends on annealing conditions, mismatch position and type, and primer degeneracy.
- MIDORI2 has no locality, so North American coverage rests on GenBank and BOLD.

## Data sources

- GenBank (NCBI Nucleotide), queried with E-utilities via rentrez.
- BOLD public data package, snapshot 2026-10-02. Ratnasingham S et al. (2024). BOLD v4: A Centralized Bioinformatics Platform for DNA-Based Biodiversity Data. In DNA Barcoding: Methods and Protocols, pp. 403–441. New York, NY: Springer US.
- MIDORI2 GB274 (https://doi.org/10.5281/zenodo.24122066). Leray M, Knowlton N, Machida RJ (2022). Environmental DNA 4:894–907. https://doi.org/10.1002/edn3.303
- NCBI Taxonomy (via taxizedb) and the GBIF Backbone Taxonomy for name resolution; US Census and USGS Watershed Boundary Dataset for the map.
- Primers: Hajibabaei M et al. 2012. BMC Ecology 12:28 (https://doi.org/10.1186/1472-6785-12-28); Gibson J et al. 2014. PNAS 111:8007-8012 (https://doi.org/10.1073/pnas.1406468111); Folmer O et al. 1994. Mol Mar Biol Biotechnol 3:294-299; Gibson J et al. 2015. PLOS ONE 10:e0138432 (https://doi.org/10.1371/journal.pone.0138432); Leray M et al. 2013. Frontiers in Zoology 10:34 (https://doi.org/10.1186/1742-9994-10-34); Geller J et al. 2013. Mol Ecol Resour 13:851-861 (https://doi.org/10.1111/1755-0998.12138); Elbrecht V & Leese F 2017. Front Environ Sci 5:11 (https://doi.org/10.3389/fenvs.2017.00011); Vamos E et al. 2017. Metabarcoding and Metagenomics 1:e14625 (https://doi.org/10.3897/mbmg.1.14625); Leese F et al. 2021. Environmental DNA 3:261-276 (https://doi.org/10.1002/edn3.177).

Full methods, settings and code: see `README.md` and `config.yml` in this repository.
