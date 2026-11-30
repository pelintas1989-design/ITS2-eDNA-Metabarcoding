02. Alpha Diversity Analysis

Script: 02_ALPHA_DIVERSITY.R

Data preparation:
- Merged reads only.
- Biological sample types: Air, Pollen and Honey.
- Separate analyses for ENA, ITS2 and Sanger reference databases.
- Separate analyses at genus and species levels.
- Retention of positive-abundance Plantae assignments with valid taxonomic names.
- Aggregation of taxon abundances within biological samples.
- Reporting of repeated sequence identifiers and duplicate records without automatic removal.

02.1. Alpha diversity and primary statistical analysis
Alpha diversity metrics:
- Observed taxon richness.
- Shannon diversity index.
- Simpson diversity index (1-D).
Statistical procedures:
- Poisson and negative binomial regression for observed richness.
- Negative binomial regression when Pearson dispersion exceeds 1.5.
- Gaussian linear models for Shannon diversity.
- Beta regression for Simpson diversity, with fractional quasibinomial models as an alternative for boundary values.
- Omnibus tests for sample-type effects.
- Holm-adjusted pairwise comparisons.
- DHARMa residual diagnostics with 500 simulations.
- Gaussian residual diagnostics using Q-Q plots and Shapiro-Wilk tests.
- Kruskal-Wallis and Holm-adjusted pairwise Wilcoxon tests as nonparametric sensitivity analyses.

02.2. Model validation

**Sanger-specific model validation:**

- Comparison of Poisson and Conway-Maxwell-Poisson models for observed taxon richness due to underdispersion in the initial Poisson models.
- Model comparison based on AIC values and DHARMa residual diagnostics with 1,000 simulations.
- Gaussian models with HC3 heteroskedasticity-consistent covariance estimates as a robustness assessment for Shannon diversity.
- Holm-adjusted pairwise comparisons.

**Read-depth sensitivity assessment across all reference databases (ENA, ITS2 and Sanger):**

- Spearman correlations between retained assigned read counts and alpha diversity.
- Read-depth-adjusted regression models using log-transformed retained assigned read counts as a covariate.

All analyses were conducted separately at genus and species levels.

02.3. Read-depth sensitivity analysis
- Overall and within-sample-type Spearman correlations.
- Benjamini-Hochberg adjustment within each database, taxonomic level and sample group.
- Assessment of dominant taxon relative abundance.
- Descriptive singleton and doubleton counts, approximate Good's coverage and effective Shannon diversity.
- Repeated rarefaction without replacement.
- Rarefaction depth: minimum retained assigned read count within each database and taxonomic level.
- Number of rarefaction replicates: 200.
- Comparison of original and mean rarefied alpha diversity values.
- Kruskal-Wallis and Holm-adjusted pairwise Wilcoxon tests using per-sample rarefaction means.
Rarefaction was performed as a sensitivity analysis and was not used to replace the original alpha diversity estimates.

Random seed: 20261026

R packages: dplyr, tidyr, readr, readxl, ggplot2, vegan, MASS, DHARMa, emmeans, glmmTMB, car, patchwork, sandwich, lmtest.

Results were exported as CSV tables and PDF figures.



