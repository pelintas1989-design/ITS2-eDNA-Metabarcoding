03. Taxon Overlap Analysis

**Script:** 03_TAXON_OVERLAP.R

**Data preparation:**

- Merged reads only.
- Biological sample types: Air, Pollen and Honey.
- Separate analyses for ENA, ITS2 and Sanger reference databases.
- Separate analyses at genus and species levels.
- Retention of finite, positive abundance values.
- Exclusion of missing and unresolved taxonomic labels.
- Species-level analysis restricted to species-resolved assignments.
- Genus-level analysis based on genus- and species-resolved assignments aggregated at genus level.

**Analytical procedures:**

- Conversion of taxon abundance data to presence/absence records.
- Pooled taxon presence within each sample type, defined by detection in at least one biological sample.
- Classification of taxa into seven mutually exclusive overlap regions:
  - Air only.
  - Pollen only.
  - Honey only.
  - Air + Pollen only.
  - Air + Honey only.
  - Pollen + Honey only.
  - Air + Pollen + Honey.
- Calculation of unique taxon counts within each overlap region.
- Calculation of the percentage contribution of each overlap region to the total union of taxa within each reference database.
- Calculation of taxon prevalence as the number of biological samples in which a taxon was detected divided by the total number of biological samples within the corresponding sample type and reference database.
- Verification of agreement between the sum of the seven overlap regions and the total union of taxa.
- Visualisation using individual and combined Venn diagrams.

No additional minimum abundance or prevalence threshold was applied.

**Random seed:** 123

**R packages:** dplyr, tidyr, readr, ggplot2, ggVennDiagram, patchwork.

Results were exported as CSV tables and vector PDF figures.
