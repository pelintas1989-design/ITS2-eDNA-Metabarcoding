## 14. Overall Global Taxonomic Assessment

**Script:** 14_OVERALL_GLOBAL_ASSESSMENT.R

### 14.1. Data preparation

- Merged/merged reads only.
- Biological samples: Air, Pollen and Honey.
- Reference databases: ENA, ITS2 and Sanger.
- Positive abundance records retained.
- Species-level analysis restricted to species-resolved assignments with non-missing and non-empty species names.
- Genus-level analysis based on records with non-missing and non-empty genus names.
- All biological sample types evaluated together.

### 14.2. Overall composition and prevalence

Repeated taxonomic assignments were aggregated within each biological sample and reference database.

Relative abundances were calculated independently for each sample using the total assigned abundance at the corresponding taxonomic level.

Absent taxa were assigned zero abundance and zero relative abundance.

Each biological sample received equal weight in the overall assessment.

The following metrics were calculated for each taxon:

- Number of biological samples.
- Number of samples with taxon detection.
- Prevalence and prevalence percentage.
- Mean relative abundance.
- Median relative abundance.
- Mean relative abundance percentage.

The top 20 and top 10 taxa were identified separately according to mean relative abundance and prevalence.

Prevalence-based rankings used mean relative abundance as a secondary sorting criterion.

### 14.3. Abundance–prevalence visualisation

The 15 taxa with the highest mean relative abundance were selected for each reference database and taxonomic level.

Scatter plots displayed:

- X-axis: prevalence across biological samples (%).
- Y-axis: mean relative abundance (%).
- Separate panels for ENA, ITS2 and Sanger.
- Independent Y-axis scales.
- Italicised taxonomic labels.

Species- and genus-level figures were exported separately in PDF format.

### 14.4. Cross-database taxonomic overlap

Presence/absence-based overlap was evaluated using all detected taxa rather than only the highest-ranked taxa.

Seven mutually exclusive database membership categories were defined:

- ENA only
- ITS2 only
- Sanger only
- ENA and ITS2 only
- ENA and Sanger only
- ITS2 and Sanger only
- ENA, ITS2 and Sanger

Shared and database-specific taxa were identified separately at species and genus levels.

### 14.5. Assessment of shared taxa

For taxa detected in all three reference databases, database-specific prevalence and mean relative abundance percentages were compared.

The following cross-database summary metrics were calculated:

- Mean prevalence.
- Minimum prevalence.
- Mean relative abundance.

Shared taxa were ranked by decreasing minimum prevalence, followed by decreasing mean relative abundance.

### 14.6. Quality control

- Biological sample counts by reference database and sample type.
- Number of detected taxa at each taxonomic level.
- Sum of mean relative abundances within each reference database.

**R packages:** dplyr (≥1.1), tidyr, ggplot2, ggrepel.

**Output directory:**

All original calculations, CSV outputs and PDF figures were retained.