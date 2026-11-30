## 13. Comparison of Read Processing Strategies

**Script:** 13_PROCESSING_COMPARISON.R

### 13.1. Data preparation

- Reference databases: ENA, ITS2 and Sanger.
- Biological sample types: Air, Pollen and Honey.
- Species-level analysis restricted to species-level assignments.
- Genus-level analysis based on species- and genus-level assignments aggregated by genus.
- Non-missing, non-empty taxon names and positive abundances retained.

Three processing strategies were analysed independently:

- Merged reads (merged/merged).
- Forward reads (demux/R1).
- Reverse reads (demux/R2).

Abundances were never pooled across processing strategies.

### 13.2. Taxonomic recovery

- Number of unique taxa detected per biological sample and processing strategy.
- Total assigned abundance per sample and processing strategy.
- Descriptive statistics of taxonomic recovery.
- Total number of unique taxa recovered across all biological samples.

### 13.3. Taxonomic concordance

Presence/absence-based Jaccard similarity was calculated for three pairwise comparisons:

- Merged vs R1
- Merged vs R2
- R1 vs R2

Comparisons were performed separately for each reference database and taxonomic level.

Global Jaccard similarities were calculated using pooled taxon lists across biological samples.

Per-sample comparisons were restricted to biological samples with valid taxonomic detections in both processing strategies being compared.

Jaccard similarity was calculated as the number of shared taxa divided by the total number of unique taxa in the two sets.

Per-sample similarities were summarised by database, processing comparison and sample type.

### 13.4. Statistical comparisons

Differences in taxonomic recovery were evaluated using paired Wilcoxon signed-rank tests.

- Pairing based on biological sample identifiers.
- Complete sample pairs only.
- Minimum of two paired observations.
- Asymptotic p-values (exact = FALSE).
- Benjamini–Hochberg correction across the three processing comparisons within each database and taxonomic level.

### 13.5. Visualisation

- Boxplots of per-sample taxonomic recovery.
- Violin plots with boxplots and individual sample points showing Jaccard similarities.
- Bar plots of global unique taxon counts.

All figures were exported in PDF format.

### 13.6. Quality control

- Sample coverage by database and processing strategy.
- Number of taxonomic assignment records.
- Number of comparable biological samples.
- Verification of Jaccard values and intersection-to-union ratios.
- R session information.

**R packages:** dplyr, tidyr, ggplot2.


Separate SPECIES and GENUS subdirectories contain the CSV tables, PDF figures and RUN_INFO.txt files.