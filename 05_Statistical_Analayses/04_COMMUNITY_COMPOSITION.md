04. Community Composition Analysis

**Script:** 04_COMMUNITY_COMPOSITION.R

**Data preparation:**

- Merged reads only.
- Biological sample types: Air, Pollen and Honey.
- Separate analyses for ENA, ITS2 and Sanger reference databases.
- Separate analyses at genus and species levels.
- Retention of finite, positive abundance values.
- Exclusion of missing and unresolved taxonomic labels.
- Species-level analysis restricted to species-resolved assignments.
- Genus-level analysis based on genus- and species-resolved assignments aggregated at genus level.

**Relative abundance calculation:**

- Aggregation of taxon abundances within each biological sample and reference database.
- Normalisation using the total abundance of valid taxonomic assignments at the corresponding taxonomic level.
- Exclusion of samples without valid assignments at the corresponding taxonomic level.
- Recording of sample eligibility and assignment coverage in quality control tables.
- Explicit zero filling for undetected taxa within eligible biological samples.

**Community composition summaries:**

- Calculation of arithmetic mean relative abundance, median relative abundance and prevalence for each sample type.
- Selection of the 10 most abundant taxa independently for each reference database and taxonomic level, based on mean relative abundance across all eligible biological samples.
- Aggregation of non-top-10 taxa into the Other category at the sample level before calculating sample-type means.
- Visualisation of mean relative abundance using stacked bar plots.
- Generation of individual database-specific and combined faceted plots.

**Quality control:**

- Verification of sample-type consistency.
- Assessment of sample eligibility and taxonomic assignment coverage.
- Verification that sample-level relative abundances sum to 1.
- Verification that mean relative abundances in stacked bars sum to 1.
- Numerical tolerance for normalisation checks: 1 × 10⁻⁸.

No additional minimum abundance or prevalence threshold was applied.

Relative abundances were calculated using valid assigned reads rather than total raw sequencing reads.


**Random seed:** 123

**R packages:** dplyr, tidyr, readr, ggplot2, scales.

Results were exported as CSV tables and vector PDF figures.