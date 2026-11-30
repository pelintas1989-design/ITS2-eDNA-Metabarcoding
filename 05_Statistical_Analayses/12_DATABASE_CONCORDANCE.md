## 12. Taxonomic Concordance Among Reference Databases

**Scripts:**12_DATABASE_CONCORDANCE.R


### Data preparation

- Merged reads only.
- Biological sample types: Air, Pollen and Honey.
- Reference databases: ENA, ITS2 and Sanger.
- Species-level analysis restricted to species-resolved assignments.
- Genus-level analysis based on species- and genus-resolved assignments aggregated at genus level.
- Family-level analysis based on available family annotations.
- Presence/absence-based comparisons.

### Database concordance

Pairwise comparisons:

- ENA vs ITS2
- ENA vs Sanger
- ITS2 vs Sanger

Jaccard similarity was calculated as the number of shared taxa divided by the total number of unique taxa in the two databases.

- Global comparisons using pooled taxon lists.
- Per-sample comparisons using individual biological samples.
- Jaccard similarity recorded as NA when both taxon sets were empty.
- Jaccard similarity equal to zero when only one taxon set was empty.
- Mean and median per-sample Jaccard similarities summarised by sample type.

### Comparison across taxonomic levels

- Number of unique species, genera and families recovered by each database.
- Paired genus-minus-species Jaccard differences for individual biological samples.
- Mean paired differences by database pair and sample type.
- Comparison of global Jaccard similarities across species, genus and family levels.
- Genus-minus-species, family-minus-genus and family-minus-species differences.
- Family-to-species Jaccard similarity ratio.

### Family-level concordance

- Global and per-sample family-level Jaccard similarities.
- Shared and database-specific families.
- Kruskal–Wallis tests comparing family-level Jaccard similarities among sample types.
- Pairwise Wilcoxon tests with Benjamini–Hochberg correction.

### Visualisation

- Jaccard similarity boxplots by sample type and database pair.
- Species-versus-genus violin plots with boxplots and individual sample points.
- Global family-level Jaccard bar plots.
- Family-level Jaccard boxplots by sample type.


**R packages:** dplyr, tidyr, ggplot2.
