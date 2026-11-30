## 10. Temporal Beta Diversity Analysis

**Script:** 10_TEMPORAL_BETA.R

### Data preparation

- Merged reads only.
- Biological sample types: Air, Pollen and Honey.
- Separate analyses for ENA, ITS2 and Sanger reference databases.
- Separate analyses at species and genus levels.
- Retention of finite, positive abundance values and valid taxonomic labels.
- Species-level analysis restricted to species-resolved assignments.
- Genus-level analysis based on genus- and species-resolved assignments aggregated at genus level.
- Matching of biological samples with sampling dates using metadata.
- Aggregation of taxon detections across biological samples collected on the same date within each sample type.
- Construction of date-level presence/absence matrices.
- Taxon presence defined as detection in at least one biological sample on the corresponding date.
- Retention of sampling dates without valid rank-level assignments as zero-filled rows.
- Minimum requirement of two sampling dates and one detected taxon.

### Temporal beta diversity decomposition

Temporal beta diversity was calculated using betapart::beta.pair with the Sørensen index family.

Total Sørensen dissimilarity was partitioned into:

- Total beta diversity (βSOR).
- Turnover component (βSIM).
- Nestedness-resultant dissimilarity component (βSNE).

All unique sampling-date pairs were evaluated separately for each reference database, sample type and taxonomic level.

Chronologically consecutive sampling-date pairs were additionally extracted.

### Consecutive sampling-date analysis

- Mean total Sørensen dissimilarity.
- Mean turnover component.
- Mean nestedness component.
- Turnover fraction: βSIM / βSOR.
- Nestedness fraction: βSNE / βSOR.
- Calculation of component fractions only for date pairs with positive total dissimilarity.
- Calculation of mean component fractions across consecutive date pairs with defined fractions.
- Exclusion of missing values from mean calculations.

### Exploratory temporal distance-decay analysis

- Calculation of time intervals in days between all unique sampling-date pairs.
- Simple linear regression of Sørensen dissimilarity against temporal distance.
- Separate regression models for each reference database, sample type and taxonomic level.
- Extraction of slope, intercept, R² and p-value.
- Minimum requirement of three date pairs and two distinct temporal distances.
- Models not fitted when required values are missing.

Because pairwise dissimilarities are not statistically independent, regression results were interpreted as exploratory rather than confirmatory statistical evidence.

### Visualisation

- Total Sørensen dissimilarity between consecutive sampling dates.
- Temporal turnover and nestedness components.
- Mean proportional contributions of turnover and nestedness.
- Temporal distance-decay scatter plots with fitted linear regression lines and confidence bands.
- Consistent sample-type colours.
- Separate PDF figures for species and genus levels.

### Quality control

- Verification of sample identifiers, sample types and sampling dates.
- Reporting of biological sample numbers and sampling-date coverage.
- Identification of empty date-level community profiles.
- Verification of chronological date-pair orientation.
- Verification of beta diversity decomposition (βSOR = βSIM + βSNE).
- Numerical tolerance for decomposition checks: 1 × 10⁻⁸.


**R packages:** dplyr, tidyr, ggplot2, readr, readxl, betapart, scales.

Results were exported as CSV tables and PDF figures. 