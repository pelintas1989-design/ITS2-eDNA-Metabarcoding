## 08. Core Taxon Analysis

**Script:** 08_CORE_TAXA.R

### 08.1. Data preparation

- Merged reads only.
- Biological sample types: Air, Pollen and Honey.
- Separate analyses for ENA, ITS2 and Sanger reference databases.
- Separate analyses at genus and species levels.
- Retention of finite, positive abundance values and valid taxonomic labels.
- Species-level analysis restricted to species-resolved assignments.
- Genus-level analysis based on genus- and species-resolved assignments aggregated at genus level.
- Aggregation of taxon abundances within biological samples.
- Normalisation to sample-level relative abundances within each taxonomic level.
- Construction of a database-specific sample manifest before taxonomic rank filtering.
- Zero filling for undetected taxa and samples without valid rank-resolved assignments.

No additional minimum abundance or prevalence filter was applied before prevalence calculation.

### 08.2. Prevalence and abundance calculations

Prevalence was calculated as the number of biological samples in which a taxon was detected divided by the total number of biological samples represented in the corresponding reference database and sample type.

Samples without valid assignments at the corresponding taxonomic level were retained in the prevalence denominator and represented by zero abundance values.

The following descriptive statistics were calculated for each taxon, reference database and sample type:

- Total number of biological samples.
- Number of samples in which the taxon was detected.
- Prevalence.
- Mean relative abundance, including zero values.
- Median relative abundance, including zero values.
- Mean relative abundance conditional on taxon detection.

Conditional mean relative abundance was recorded as zero when a taxon was not detected in any sample of the corresponding sample type.

### 08.3. Core taxon identification

- Core taxon definition: prevalence ≥ 80% within a sample type.
- Identification of core taxa separately for each reference database, sample type and taxonomic level.
- Calculation of core taxon counts.
- Sensitivity analysis using prevalence thresholds of 50%, 70%, 80% and 90%.
- Comparison of core taxon counts across prevalence thresholds.

### 08.4. Core taxon membership across sample types

Core membership was evaluated using the 80% prevalence threshold.

Taxa were classified into the following mutually exclusive core membership categories:

- Air only.
- Pollen only.
- Honey only.
- Air + Pollen.
- Air + Honey.
- Pollen + Honey.
- Air + Pollen + Honey.
- Not core.

Core membership indicates whether a taxon meets the prevalence threshold within a sample type rather than whether it is exclusively detected in that sample type.

Taxa meeting the core criterion in all three sample types were additionally reported.

### 08.5. Core–IndVal overlap

- Comparison of core taxa with BH-significant single-group indicators obtained from 07_INDVAL.R.
- Matching based on reference database and taxon identity.
- Assessment of agreement between core sample type and IndVal-associated sample type.
- Retention of overlapping taxa regardless of agreement status.
- Recording of agreement in the core_indicator_agreement column.
- No recalculation of indicator values or permutation-based significance tests.

This cross-analysis output is optional. If the required IndVal results are unavailable, an empty overlap table is exported and a warning is issued.

### 08.6. Visualisation

**Core taxon prevalence heatmaps:**

- Selection of taxa meeting the 80% prevalence threshold in at least one sample type.
- Ranking by maximum prevalence, followed by maximum mean relative abundance.
- Selection of up to 20 taxa per reference database.
- Display of prevalence across all three sample types.
- Ordering of displayed taxa according to mean prevalence across sample types.
- Common prevalence colour scale ranging from 0 to 100%.
- Percentage labels within heatmap cells.
- Italicised taxonomic labels.

**Core taxon count plots:**

- Bar plots of core taxon counts by sample type and reference database.
- Consistent sample-type colours.
- Numerical labels indicating core taxon counts.

### 08.7. Quality control

- Verification of sample-type consistency.
- Sample coverage at each taxonomic level.
- Number of biological samples per reference database and sample type.
- Number of evaluated taxa.
- Minimum and maximum prevalence values.
- Number of taxa meeting the 80% prevalence threshold.

**R packages:** dplyr, tidyr, ggplot2, readr, scales.

Results were exported as CSV tables and PDF figures.