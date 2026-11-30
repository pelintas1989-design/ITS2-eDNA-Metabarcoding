## 11. Hive-Level Diversity and Community Composition Analysis

**Script:** 11_HIVE_ANALYSIS.R

### Data preparation

- Merged reads only.
- Inclusion of pollen and honey samples from HIVE-01, HIVE-02 and HIVE-03.
- Exclusion of airborne eDNA samples.
- Separate analyses for ENA, ITS2 and Sanger reference databases.
- Separate analyses at species and genus levels.
- Retention of finite, positive abundance values and valid taxonomic labels.
- Species-level analysis restricted to species-resolved assignments.
- Genus-level analysis based on genus- and species-resolved assignments aggregated at genus level.
- Matching of biological samples with hive identifiers and sampling dates.
- Exclusion of samples without valid assignments at the corresponding taxonomic level.

### Alpha diversity analysis

Shannon diversity was calculated for each biological sample using vegan::diversity.

Hive effects were evaluated separately for each reference database, sample type and taxonomic level using linear mixed-effects models.

**Full model:** Shannon ~ hive + (1 | date)

**Reduced model:** Shannon ~ 1 + (1 | date)

- Hive identity as a fixed effect.
- Sampling date as a random intercept.
- Maximum likelihood estimation (REML = FALSE).
- Likelihood-ratio tests comparing full and reduced models.
- Estimated marginal means calculated using emmeans.
- Pairwise hive comparisons with Tukey adjustment.
- Benjamini–Hochberg correction of global hive-effect p-values across database and sample-type combinations within each taxonomic level.

### Beta diversity and NMDS

- Construction of sample-by-taxon abundance matrices.
- Zero filling for undetected taxa.
- Removal of empty matrix rows and columns.
- Normalisation to sample-level relative abundances.
- Bray–Curtis dissimilarity calculated using vegan::vegdist.
- Non-metric multidimensional scaling using vegan::metaMDS.
- Number of dimensions: 2.
- Maximum number of attempts: 200.
- Automatic transformation disabled.
- Extraction of NMDS coordinates and stress values.

### Global and pairwise PERMANOVA

Hive-associated differences in community composition were evaluated using vegan::adonis2.

- Global PERMANOVA across hives.
- Pairwise PERMANOVA between hive combinations.
- Explicit permutation matrices restricted within sampling dates.
- Number of requested permutations: 9,999.
- Verification that permutations preserve sampling-date blocks.
- Assessment of hive-label exchangeability within sampling dates.
- Extraction of pseudo-F statistics, R² and permutation-based p-values.

When hive labels could not be exchanged within sampling dates, pseudo-F and R² values were retained for descriptive purposes, while permutation-based p-values were recorded as NA.

Multiple-testing correction:

- Global PERMANOVA: Benjamini–Hochberg correction across database and sample-type combinations within each taxonomic level.
- Pairwise PERMANOVA: Benjamini–Hochberg correction within each database, sample type and taxonomic level.

### Multivariate dispersion analysis

- Assessment of differences in multivariate dispersion using vegan::betadisper.
- Permutation-based significance testing using vegan::permutest.
- Number of unrestricted permutations: 9,999.
- Pairwise dispersion comparisons using TukeyHSD.

### Visualisation

- Shannon diversity boxplots with individual biological sample values.
- Bray–Curtis NMDS ordination plots.
- 95% t-distribution ellipses for hive groups.
- Separate panels for reference databases and sample types.
- Consistent hive-specific colours.
- Separate PDF figures for species and genus levels.

### Quality control

- Verification of sample identifiers and metadata consistency.
- Verification of sampling dates and hive assignments.
- Reporting of NMDS stress values.
- Assessment of within-date permutation feasibility.
- Reporting of requested and unique generated permutations.

**Random seed:** 123

**R packages:** dplyr, tidyr, readr, readxl, ggplot2, vegan, lme4, emmeans, permute.

Results were exported as CSV tables and PDF figures.