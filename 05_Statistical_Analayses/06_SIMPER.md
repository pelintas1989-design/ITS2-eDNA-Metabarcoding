06. Similarity Percentage Analysis (SIMPER)

**Script:** 06_SIMPER.R

**Data preparation:**

- Merged reads only.
- Biological sample types: Air, Pollen and Honey.
- Separate analyses for ENA, ITS2 and Sanger reference databases.
- Separate analyses at genus and species levels.
- Retention of finite, positive abundance values.
- Exclusion of missing and unresolved taxonomic labels.
- Species-level analysis restricted to species-resolved assignments.
- Genus-level analysis based on genus- and species-resolved assignments aggregated at genus level.
- Aggregation of taxon abundances within biological samples.
- Zero filling for undetected taxa.
- Normalisation to sample-level relative abundances.
- Exclusion of samples without valid assignments at the corresponding taxonomic level.
- Exclusion of taxa absent from both groups in each pairwise comparison.

**SIMPER analysis:**

- Bray–Curtis dissimilarity decomposition using vegan::simper.
- Pairwise comparisons: Air vs Pollen, Air vs Honey and Pollen vs Honey.
- Minimum of two biological samples per group.
- Number of permutations: 9,999.
- Unrestricted permutations.
- Calculation of average taxon contributions to between-group Bray–Curtis dissimilarity.
- Calculation of percentage and cumulative percentage contributions.
- Ranking of taxa according to their average dissimilarity contributions.
- Calculation of mean relative abundance within each compared sample type.
- Identification of the sample type with higher mean relative abundance for each taxon.

**Multiple testing correction:**

- Benjamini–Hochberg adjustment of taxon-level permutation p-values.
- Adjustment performed separately within each taxonomic level, reference database and pairwise comparison.
- Multiple testing correction applied to all tested taxa before contributor selection.

**Contributor selection:**

- Taxa cumulatively contributing at least 70% of total average dissimilarity.
- Inclusion of the first taxon reaching or exceeding the 70% threshold.
- Selection of the 10 highest-contributing taxa for each comparison.

**Visualisation:**

Faceted bar plots of the top 10 SIMPER contributors.
Colour coding according to the sample type with higher mean relative abundance.
Cumulative contribution curves with a 70% reference threshold.
Database-specific heatmaps generated separately at genus and species levels.
Heatmap taxon selection based on the union of the top 10 contributors across the three pairwise comparisons within each reference database.
Retrieval of percentage contributions from the full SIMPER results for all available pairwise comparisons.
Taxon ordering based on the sum of percentage contributions across comparisons.
Independent colour scales for each database-specific heatmap.
Colourblind-friendly heatmap palette.
Italicised taxonomic labels.

Export of heatmap contribution values as CSV files.

**Quality control:**

- Verification of sample-type consistency and sample coverage.
- Verification that sample-level relative abundances sum to 1.
- Numerical tolerance for normalisation checks: 1 × 10⁻⁸.
- Reporting of total percentage contributions, cumulative contributions and threshold-crossing ranks.

No additional minimum abundance or prevalence threshold was applied.

**Random seed:** 123

**R packages:** dplyr, tidyr, readr, vegan, ggplot2.

Results were exported as CSV tables and vector PDF figures.