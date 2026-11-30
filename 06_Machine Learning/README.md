06_Machine Learning-Based Classification of Sample Types

## Overview

This analysis evaluates the ability of plant taxonomic profiles obtained through ITS2 DNA metabarcoding to discriminate among air, pollen, and honey samples using Random Forest classification.

Species- and genus-level analyses are conducted independently for three reference databases: ENA, ITS2, and Sanger.

## Scripts

| Script | Description |
|---|---|
| `FINAL_AI_GENUS_PIPELINE.R` | Genus-level Random Forest classification |
| `FINAL_AI_SPECIES_PIPELINE.R` | Species-level Random Forest classification |

Species-level analyses include records assigned at the species rank. Genus-level analyses aggregate both species- and genus-rank assignments using their existing genus labels, without additional taxonomic reassignment.

Sample-by-taxon abundance matrices are constructed independently for each reference database and taxonomic level. Missing taxon observations are represented by zeros.

## Software Requirements

Required R packages:

```r
install.packages(c("ranger", "ggplot2"))
```

## Data Representation

Two data representations are evaluated:

- **Hellinger:** Square-root transformation of sample-wise relative abundances.
- **Presence/Absence (PA):** Binary representation of taxon occurrence.

Six classification scenarios are evaluated at each taxonomic level, resulting in 12 scenarios across the two independent pipelines.

## Feature Selection

Feature selection is performed exclusively within the training partition of each cross-validation fold to prevent data leakage.

Taxa are retained if they satisfy at least one of the following criteria:

- Occurrence in at least five training samples.
- Prevalence of at least 20% within any sample-type class in the training partition.

Hellinger transformation for model training and testing is performed after fold-specific feature selection.

## Random Forest Configuration

| Parameter | Setting |
|---|---|
| R package | ranger |
| Random seed | 123 |
| Cross-validation | Stratified 5-fold |
| Number of repeats | 10 |
| Number of trees | 1000 |
| Minimum node size | 1 |
| mtry | Floor of the square root of retained features, minimum 1 |
| Class weighting | Inverse class frequency |
| Probability estimation | Enabled |
| Number of threads | 1 |
| Label permutations | 200 |
| Feature importance permutations | 20 |

## Model Performance

Classification performance is evaluated using out-of-fold predictions across 50 training-test partitions per scenario.

Performance metrics include:

- Accuracy
- Balanced accuracy
- Macro-F1
- Class-specific sensitivity

Accuracy, balanced accuracy, and Macro-F1 are summarized as means and standard deviations across the ten cross-validation repeats.

Balanced accuracy is used as the primary performance metric to account for differences in sample-type class sizes.

## Permutation-Based Validation

A total of 200 label permutations are performed for each classification scenario.

For each permutation, sample-type labels are randomly shuffled, new stratified cross-validation partitions are generated, and the complete feature-selection and model-fitting procedure is repeated.

Empirical p-values are calculated for balanced accuracy and Macro-F1 as:

`p = (1 + number of null scores >= observed score) / (1 + number of permutations)`

Intermediate permutation results are saved incrementally to allow interrupted analyses to resume.

## Feature Importance and Stability

Permutation-based feature importance is evaluated for Hellinger-based models using held-out test samples.

Each selected feature is independently permuted 20 times, and its predictive importance is quantified
