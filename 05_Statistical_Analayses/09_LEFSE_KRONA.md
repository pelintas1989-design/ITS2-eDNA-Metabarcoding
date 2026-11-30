## 09. LEfSe-inspired Differential Abundance Analysis

**Scripts:**

- 09_LEFSE_LIKE.R
- 09_KRONA_LIKE_HTML.R

### 09.1. Data preparation

- Merged processing only.
- Biological sample types: Air, Pollen and Honey.
- Reference databases: ENA, ITS2 and Sanger.
- Species- and genus-level analyses performed separately.
- Taxonomic assignments classified as ACCEPTED_AUTOMATIC or ACCEPTED_MANUAL_QC retained.
- Assignments labelled "below 97%; manual check" excluded.
- Positive and finite abundance values retained.
- No additional mandatory 98% sequence identity threshold applied.
- Sequence identity and assignment quality documented in QC tables.

### 09.2. Relative abundance and feature filtering

Repeated taxonomic assignments were aggregated within each biological sample.

Species-level relative abundances were calculated using species-assigned reads, whereas genus-level relative abundances were calculated using species- and genus-assigned reads aggregated at genus level.

Absent taxa were assigned zero relative abundance. Samples without valid assignments at the corresponding taxonomic level were excluded.

Only taxa detected in at least three biological samples were included in statistical testing.

### 09.3. Kruskal–Wallis tests

Differences in relative abundance among Air, Pollen and Honey samples were evaluated using Kruskal–Wallis tests.

- Benjamini–Hochberg FDR correction applied separately within each database and taxonomic level.
- Adjusted q < 0.05 considered statistically significant.
- Effect sizes calculated as epsilon squared: (H − k + 1)/(n − k), bounded between 0 and 1.
- Constant-abundance features assigned H = 0, p = 1 and epsilon squared = 0.

### 09.4. Pairwise Wilcoxon tests

Two-sided Wilcoxon rank-sum tests were performed for all prevalence-filtered taxa:

- Air vs Pollen
- Air vs Honey
- Pollen vs Honey

Asymptotic p-values were calculated using exact = FALSE.

Benjamini–Hochberg correction was applied jointly across all tested taxa and three pairwise comparisons within each database and taxonomic level.

### 09.5. Conservative group marker identification

A taxon was classified as a conservative group marker when all three criteria were satisfied:

- Kruskal–Wallis FDR-adjusted q < 0.05.
- Highest mean relative abundance in the associated sample type.
- FDR-adjusted q < 0.05 in both pairwise comparisons involving that sample type.

Group-specific mean relative abundances and prevalence values were reported.

### 09.6. Visualisation

Up to 30 conservative markers per database and taxonomic level were selected according to decreasing epsilon-squared effect size.

- Mean relative abundance heatmaps.
- Epsilon-squared effect size bar plots.
- Italicised taxonomic labels.
- PDF figure outputs.

### 09.7. Interactive taxonomic composition

A separate Krona-like visualisation script generated nine interactive, self-contained HTML sunburst charts representing three reference databases and three sample types.

Taxonomic hierarchies extended from kingdom to species. Unresolved taxonomic levels were represented by explicitly labelled unclassified nodes.

Group-level composition was calculated from mean sample-level relative abundances.

These visualisations represent taxonomic composition rather than differential abundance significance.

### 09.8. Quality control and methodological considerations

- Taxonomic assignment and sequence identity QC.
- Sample coverage and excluded samples.
- Feature prevalence filtering.
- Assigned read depth.
- Summary of tested taxa, significant taxa and conservative markers.

This exploratory approach was inspired by LEfSe but did not implement classical LEfSe, linear discriminant analysis or LEfSe-specific subclass tests.

Epsilon-squared effect sizes must not be interpreted as LDA scores.

Repeated sampling by hive and date may violate the independence assumptions of the statistical tests; results should therefore be interpreted as exploratory.

**R packages:**

- Statistical analysis: readr, readxl, dplyr, tidyr, ggplot2, stringr.
- Interactive visualisation: readr, readxl, dplyr, tidyr, plotly, htmlwidgets.
