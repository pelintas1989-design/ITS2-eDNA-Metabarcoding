05. Beta Diversity Analysis

**Script:** 05_BETA_DIVERSITY.R

**Data preparation:**

- Merged reads only.
- Biological sample types: Air, Pollen and Honey.
- Separate analyses for ENA, ITS2 and Sanger reference databases.
- Separate analyses at genus and species levels.
- Retention of finite, positive abundance values and valid taxonomic labels.
- Species-level analysis restricted to species-resolved assignments.
- Genus-level analysis based on genus- and species-resolved assignments aggregated at genus level.
- Exclusion of samples without valid assignments at the corresponding taxonomic level.
- Verification of sample identifiers, sample types and sampling dates against metadata.

**Dissimilarity measures:**

- Bray–Curtis dissimilarity calculated from sample-level relative abundance matrices.
- Binary Jaccard dissimilarity calculated from presence/absence matrices.

### 05.1. Ordination analyses

**Non-metric multidimensional scaling (NMDS):**

- Two-dimensional ordination using vegan::metaMDS.
- Maximum number of random-start attempts: 200.
- Automatic transformation disabled.
- Assessment of ordination stress and convergence.
- Stress values ≥ 0.20 flagged for cautious interpretation.

**Principal coordinates analysis (PCoA):**

- Bray–Curtis PCoA using stats::cmdscale with Cailliez correction.
- Jaccard PCoA using ape::pcoa with Lingoes correction.
- Corrected coordinates and corrected relative eigenvalues used when Lingoes correction is applied.
- Calculation of the percentage of variation represented by individual axes.

### 05.2. Permutational multivariate analysis of variance (PERMANOVA)

- Global and pairwise comparisons using vegan::adonis2.
- Sample type as the explanatory variable.
- Target number of permutations: 9,999.
- Permutations restricted within sampling-date blocks as the primary analysis.
- Unrestricted permutations as a sensitivity analysis.
- Assessment of permutation feasibility based on the presence of multiple sample types within sampling dates.
- Reporting of pseudo-F statistics, R² and permutation-based p-values.
- Benjamini–Hochberg adjustment of pairwise p-values separately within each taxonomic level, reference database, dissimilarity measure and permutation scheme.

### 05.3. Multivariate dispersion analysis (PERMDISP)

- Assessment of multivariate dispersion using vegan::betadisper.
- Distances to group spatial medians.
- Small-sample bias adjustment enabled.
- Permutation-based tests using vegan::permutest.
- Sampling-date-restricted permutations as the primary design.
- Unrestricted permutations as a sensitivity analysis.
- Approximate parametric Tukey pairwise comparisons reported separately.

### 05.4. Visualisation

- NMDS plots with 95% t-distribution-based ellipses.
- PCoA plots with descriptive convex hull polygons.
- Separate and combined ordination plots for reference databases, taxonomic levels and dissimilarity measures.
- Consistent sample-type colours across all figures.

Convex hulls represent descriptive group boundaries rather than confidence intervals.

**Random seed:** 123

**R packages:** dplyr, tidyr, readr, readxl, ggplot2, vegan, permute, ape, patchwork.

Results were exported as CSV tables and PDF figures. 