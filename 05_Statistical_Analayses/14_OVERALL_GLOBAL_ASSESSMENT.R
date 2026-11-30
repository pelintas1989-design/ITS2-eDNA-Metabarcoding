# 14_OVERALL_GLOBAL_ASSESSMENT

# ============================================================
# 0. WORKING DIRECTORY
# ============================================================

# Set PHD_PROJECT_DIR to override the default project location.
local_dir <- file.path(Sys.getenv("USERPROFILE"), "OneDrive", "Belgeler", "PhD")
project_dir <- Sys.getenv("PHD_PROJECT_DIR", unset = "")
if (!nzchar(project_dir)) {
  project_dir <- if (nzchar(Sys.getenv("USERPROFILE")) && dir.exists(local_dir)) local_dir else getwd()
}
setwd(project_dir)


# ============================================================
# 1. PACKAGES
# ============================================================

packages <- c(
  "dplyr",
  "tidyr"
)

for (pkg in packages) {
  
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  
}

library(dplyr)
library(tidyr)


# ============================================================
# 2. INPUT / OUTPUT
# ============================================================

input_file <- file.path(project_dir, "ALL_SAMPLES.tsv")
if (!file.exists(input_file)) input_file <- file.path(project_dir, "ALL_SAMPLES.csv")
if (!file.exists(input_file)) stop("V4 input file not found: ", input_file)

outdir <- file.path(
  "R_ANALYSIS",
  "14_OVERALL_GLOBAL_ASSESSMENT"
)

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 3. LOAD V4
# ============================================================

dat <- read.delim(
  input_file,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)


# ============================================================
# 4. PRIMARY BIOLOGICAL DATA
#
# 87 biological samples:
# Air + Pollen + Honey
#
# merged only
# ============================================================

bio <- dat %>%
  dplyr::filter(
    processing == "merged",
    read == "merged",
    sample_type %in% c(
      "Air",
      "Pollen",
      "Honey"
    ),
    database %in% c(
      "ENA",
      "ITS2",
      "Sanger"
    ),
    abundance > 0
  )


# ============================================================
# 5. SAMPLE FRAME
#
# Expected:
# 87 samples × 3 databases = 261 combinations
# ============================================================

sample_frame <- bio %>%
  dplyr::distinct(
    sample,
    sample_type,
    database
  )


sample_qc <- sample_frame %>%
  dplyr::count(
    database,
    sample_type,
    name = "n_samples"
  )


write.table(
  sample_qc,
  file.path(
    outdir,
    "01_sample_number_QC.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


# ============================================================
# FUNCTION:
# OVERALL COMPOSITION + PREVALENCE
# ============================================================

calculate_overall <- function(
    taxon_data,
    rank_name
) {
  
  # ----------------------------------------------------------
  # A. Aggregate repeated assignments within sample
  # ----------------------------------------------------------
  
  sample_taxon <- taxon_data %>%
    dplyr::group_by(
      sample,
      sample_type,
      database,
      taxon
    ) %>%
    dplyr::summarise(
      abundance = sum(
        abundance,
        na.rm = TRUE
      ),
      .groups = "drop"
    )
  
  
  # ----------------------------------------------------------
  # B. Total assigned abundance within each sample
  #
  # IMPORTANT:
  # Species is normalized against species-resolved abundance.
  # Genus is normalized against genus-resolved abundance.
  # ----------------------------------------------------------
  
  sample_totals <- sample_taxon %>%
    dplyr::group_by(
      sample,
      sample_type,
      database
    ) %>%
    dplyr::summarise(
      total_abundance = sum(
        abundance,
        na.rm = TRUE
      ),
      .groups = "drop"
    )
  
  
  # ----------------------------------------------------------
  # C. Relative abundance within each sample
  # ----------------------------------------------------------
  
  sample_taxon_rel <- sample_taxon %>%
    dplyr::left_join(
      sample_totals,
      by = c(
        "sample",
        "sample_type",
        "database"
      )
    ) %>%
    dplyr::mutate(
      relative_abundance =
        abundance / total_abundance
    )
  
  
  # ----------------------------------------------------------
  # D. Taxon pool per database
  # ----------------------------------------------------------
  
  taxon_pool <- sample_taxon_rel %>%
    dplyr::distinct(
      database,
      taxon
    )
  
  
  # ----------------------------------------------------------
  # E. Create every sample × taxon combination
  #
  # Taxa absent from a sample must contribute zero.
  # ----------------------------------------------------------
  
  complete_data <- sample_frame %>%
    dplyr::inner_join(
      taxon_pool,
      by = "database",
      relationship = "many-to-many"
    ) %>%
    dplyr::left_join(
      
      sample_taxon_rel %>%
        dplyr::select(
          sample,
          sample_type,
          database,
          taxon,
          abundance,
          relative_abundance
        ),
      
      by = c(
        "sample",
        "sample_type",
        "database",
        "taxon"
      )
    ) %>%
    dplyr::mutate(
      
      abundance = tidyr::replace_na(
        abundance,
        0
      ),
      
      relative_abundance = tidyr::replace_na(
        relative_abundance,
        0
      )
    )
  
  
  # ----------------------------------------------------------
  # F. Overall summary across ALL biological samples
  # ----------------------------------------------------------
  
  overall <- complete_data %>%
    dplyr::group_by(
      database,
      taxon
    ) %>%
    dplyr::summarise(
      
      n_samples =
        dplyr::n_distinct(sample),
      
      n_detected =
        sum(abundance > 0),
      
      prevalence =
        mean(abundance > 0),
      
      mean_relative_abundance =
        mean(relative_abundance),
      
      median_relative_abundance =
        median(relative_abundance),
      
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      prevalence_percent =
        prevalence * 100,
      
      mean_relative_abundance_percent =
        mean_relative_abundance * 100,
      
      rank = rank_name
    ) %>%
    dplyr::arrange(
      database,
      dplyr::desc(
        mean_relative_abundance
      )
    )
  
  
  # ----------------------------------------------------------
  # G. QC
  # ----------------------------------------------------------
  
  qc <- overall %>%
    dplyr::group_by(
      database
    ) %>%
    dplyr::summarise(
      
      n_taxa =
        dplyr::n_distinct(taxon),
      
      n_samples =
        max(n_samples),
      
      sum_mean_relative_abundance =
        sum(mean_relative_abundance),
      
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      rank = rank_name
    )
  
  
  return(
    list(
      overall = overall,
      qc = qc
    )
  )
}


# ============================================================
# 6. SPECIES DATA
# ============================================================

species_dat <- bio %>%
  dplyr::filter(
    taxonomic_rank == "species",
    !is.na(species),
    trimws(species) != ""
  ) %>%
  dplyr::transmute(
    sample,
    sample_type,
    database,
    taxon = species,
    abundance
  )


# ============================================================
# 7. RUN SPECIES OVERALL ANALYSIS
# ============================================================

species_result <- calculate_overall(
  taxon_data = species_dat,
  rank_name = "Species"
)


species_overall <- species_result$overall
species_qc <- species_result$qc


write.table(
  species_overall,
  file.path(
    outdir,
    "02_OVERALL_species_composition_prevalence.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


# ============================================================
# 8. GENUS DATA
# ============================================================

genus_dat <- bio %>%
  dplyr::filter(
    !is.na(genus),
    trimws(genus) != ""
  ) %>%
  dplyr::transmute(
    sample,
    sample_type,
    database,
    taxon = genus,
    abundance
  )


# ============================================================
# 9. RUN GENUS OVERALL ANALYSIS
# ============================================================

genus_result <- calculate_overall(
  taxon_data = genus_dat,
  rank_name = "Genus"
)


genus_overall <- genus_result$overall
genus_qc <- genus_result$qc


write.table(
  genus_overall,
  file.path(
    outdir,
    "03_OVERALL_genus_composition_prevalence.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


# ============================================================
# 10. COMBINED QC
# ============================================================

overall_qc <- dplyr::bind_rows(
  species_qc,
  genus_qc
) %>%
  dplyr::select(
    rank,
    database,
    n_samples,
    n_taxa,
    sum_mean_relative_abundance
  )


write.table(
  overall_qc,
  file.path(
    outdir,
    "04_OVERALL_species_genus_QC.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


# ============================================================
# 11. TOP 20 SPECIES
# ============================================================

top20_species <- species_overall %>%
  dplyr::group_by(
    database
  ) %>%
  dplyr::slice_max(
    order_by = mean_relative_abundance,
    n = 20,
    with_ties = FALSE
  ) %>%
  dplyr::ungroup()


write.table(
  top20_species,
  file.path(
    outdir,
    "05_TOP20_species_overall.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


# ============================================================
# 12. TOP 20 GENERA
# ============================================================

top20_genus <- genus_overall %>%
  dplyr::group_by(
    database
  ) %>%
  dplyr::slice_max(
    order_by = mean_relative_abundance,
    n = 20,
    with_ties = FALSE
  ) %>%
  dplyr::ungroup()


write.table(
  top20_genus,
  file.path(
    outdir,
    "06_TOP20_genera_overall.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


# ============================================================
# 13. TOP 20 BY PREVALENCE — SPECIES
# ============================================================

top20_species_prev <- species_overall %>%
  dplyr::group_by(
    database
  ) %>%
  dplyr::arrange(
    dplyr::desc(prevalence),
    dplyr::desc(mean_relative_abundance),
    .by_group = TRUE
  ) %>%
  dplyr::slice_head(
    n = 20
  ) %>%
  dplyr::ungroup()


write.table(
  top20_species_prev,
  file.path(
    outdir,
    "07_TOP20_species_by_prevalence.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


# ============================================================
# 14. TOP 20 BY PREVALENCE — GENUS
# ============================================================

top20_genus_prev <- genus_overall %>%
  dplyr::group_by(
    database
  ) %>%
  dplyr::arrange(
    dplyr::desc(prevalence),
    dplyr::desc(mean_relative_abundance),
    .by_group = TRUE
  ) %>%
  dplyr::slice_head(
    n = 20
  ) %>%
  dplyr::ungroup()


write.table(
  top20_genus_prev,
  file.path(
    outdir,
    "08_TOP20_genera_by_prevalence.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


# ============================================================
# 15. FINAL REPORT
# ============================================================

cat(
  "\n=============================================\n",
  "OVERALL SPECIES + GENUS ASSESSMENT COMPLETE\n",
  "=============================================\n\n"
)


cat(
  "SAMPLE NUMBER QC\n"
)

print(
  sample_qc,
  row.names = FALSE
)


cat(
  "\nSPECIES / GENUS QC\n"
)

print(
  overall_qc,
  row.names = FALSE
)


cat(
  "\nTOP 20 SPECIES BY MEAN RELATIVE ABUNDANCE\n"
)

print(
  top20_species %>%
    dplyr::select(
      database,
      taxon,
      prevalence_percent,
      mean_relative_abundance_percent
    ),
  n = 60
)


cat(
  "\nTOP 20 GENERA BY MEAN RELATIVE ABUNDANCE\n"
)

print(
  top20_genus %>%
    dplyr::select(
      database,
      taxon,
      prevalence_percent,
      mean_relative_abundance_percent
    ),
  n = 60
)


cat(
  "\nOutput folder:\n",
  normalizePath(
    outdir,
    winslash = "/"
  ),
  "\n"
)

# ============================================================
# 14. OVERALL / GLOBAL ASSESSMENT
# ============================================================

# ============================================================
# 1. PACKAGES
# ============================================================

packages <- c(
  "dplyr",
  "ggplot2",
  "ggrepel"
)

for (pkg in packages) {
  
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  
}

library(dplyr)
library(ggplot2)
library(ggrepel)


# ============================================================
# 2. INPUT / OUTPUT
# ============================================================

indir <- file.path(
  "R_ANALYSIS",
  "18_OVERALL_GLOBAL_ASSESSMENT",
  "01_COMPOSITION_PREVALENCE"
)

outdir <- file.path(
  "R_ANALYSIS",
  "18_OVERALL_GLOBAL_ASSESSMENT",
  "02_ABUNDANCE_PREVALENCE_FIGURES"
)

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)


species <- species_overall


genus <- genus_overall


# ============================================================
# 3. DATABASE ORDER
# ============================================================

db_levels <- c(
  "ENA",
  "ITS2",
  "Sanger"
)

species$database <- factor(
  species$database,
  levels = db_levels
)

genus$database <- factor(
  genus$database,
  levels = db_levels
)


# ============================================================
# 4. SELECT TOP 15 TAXA PER DATABASE
# ============================================================

top_species <- species %>%
  dplyr::group_by(database) %>%
  dplyr::slice_max(
    order_by = mean_relative_abundance,
    n = 15,
    with_ties = FALSE
  ) %>%
  dplyr::ungroup()


top_genus <- genus %>%
  dplyr::group_by(database) %>%
  dplyr::slice_max(
    order_by = mean_relative_abundance,
    n = 15,
    with_ties = FALSE
  ) %>%
  dplyr::ungroup()


# ============================================================
# 5. SAVE FIGURE DATA
# ============================================================

write.table(
  top_species,
  file.path(
    outdir,
    "01_TOP15_species_abundance_prevalence.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


write.table(
  top_genus,
  file.path(
    outdir,
    "02_TOP15_genera_abundance_prevalence.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


# ============================================================
# 6. SPECIES FIGURE
# ============================================================

p_species <- ggplot(
  top_species,
  aes(
    x = prevalence_percent,
    y = mean_relative_abundance_percent
  )
) +
  
  geom_point(
    size = 3,
    alpha = 0.80
  ) +
  
  ggrepel::geom_text_repel(
    aes(
      label = taxon
    ),
    size = 3.1,
    fontface = "italic",
    max.overlaps = Inf,
    box.padding = 0.35,
    point.padding = 0.25,
    min.segment.length = 0
  ) +
  
  facet_wrap(
    ~ database,
    scales = "free_y",
    nrow = 1
  ) +
  
  labs(
    x = "Prevalence across biological samples (%)",
    y = "Mean relative abundance (%)",
    title = "Overall species composition across Air, Pollen and Honey",
    subtitle = "Top 15 species per reference database by mean relative abundance"
  ) +
  
  theme_bw(
    base_size = 11
  ) +
  
  theme(
    strip.text = element_text(
      face = "bold"
    ),
    
    plot.title = element_text(
      face = "bold"
    ),
    
    panel.grid.minor = element_blank(),
    
    legend.position = "none"
  )


ggsave(
  filename = file.path(
    outdir,
    "03_OVERALL_species_abundance_prevalence.pdf"
  ),
  plot = p_species,
  width = 13,
  height = 6.5,
  units = "in"
)


# ============================================================
# 7. GENUS FIGURE
# ============================================================

p_genus <- ggplot(
  top_genus,
  aes(
    x = prevalence_percent,
    y = mean_relative_abundance_percent
  )
) +
  
  geom_point(
    size = 3,
    alpha = 0.80
  ) +
  
  ggrepel::geom_text_repel(
    aes(
      label = taxon
    ),
    size = 3.1,
    fontface = "italic",
    max.overlaps = Inf,
    box.padding = 0.35,
    point.padding = 0.25,
    min.segment.length = 0
  ) +
  
  facet_wrap(
    ~ database,
    scales = "free_y",
    nrow = 1
  ) +
  
  labs(
    x = "Prevalence across biological samples (%)",
    y = "Mean relative abundance (%)",
    title = "Overall genus composition across Air, Pollen and Honey",
    subtitle = "Top 15 genera per reference database by mean relative abundance"
  ) +
  
  theme_bw(
    base_size = 11
  ) +
  
  theme(
    strip.text = element_text(
      face = "bold"
    ),
    
    plot.title = element_text(
      face = "bold"
    ),
    
    panel.grid.minor = element_blank(),
    
    legend.position = "none"
  )


ggsave(
  filename = file.path(
    outdir,
    "04_OVERALL_genus_abundance_prevalence.pdf"
  ),
  plot = p_genus,
  width = 13,
  height = 6.5,
  units = "in"
)


# ============================================================
# 8. NUMERICAL SUMMARY
# ============================================================

species_top_abundance <- species %>%
  dplyr::group_by(database) %>%
  dplyr::slice_max(
    mean_relative_abundance,
    n = 10,
    with_ties = FALSE
  ) %>%
  dplyr::ungroup()


species_top_prevalence <- species %>%
  dplyr::group_by(database) %>%
  dplyr::arrange(
    dplyr::desc(prevalence),
    dplyr::desc(mean_relative_abundance),
    .by_group = TRUE
  ) %>%
  dplyr::slice_head(n = 10) %>%
  dplyr::ungroup()


genus_top_abundance <- genus %>%
  dplyr::group_by(database) %>%
  dplyr::slice_max(
    mean_relative_abundance,
    n = 10,
    with_ties = FALSE
  ) %>%
  dplyr::ungroup()


genus_top_prevalence <- genus %>%
  dplyr::group_by(database) %>%
  dplyr::arrange(
    dplyr::desc(prevalence),
    dplyr::desc(mean_relative_abundance),
    .by_group = TRUE
  ) %>%
  dplyr::slice_head(n = 10) %>%
  dplyr::ungroup()


write.table(
  species_top_abundance,
  file.path(
    outdir,
    "05_TOP10_species_by_abundance.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


write.table(
  species_top_prevalence,
  file.path(
    outdir,
    "06_TOP10_species_by_prevalence.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


write.table(
  genus_top_abundance,
  file.path(
    outdir,
    "07_TOP10_genera_by_abundance.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


write.table(
  genus_top_prevalence,
  file.path(
    outdir,
    "08_TOP10_genera_by_prevalence.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


# ============================================================
# 9. PRINT KEY RESULTS
# ============================================================

cat(
  "\n========================================\n",
  "OVERALL ABUNDANCE × PREVALENCE COMPLETE\n",
  "========================================\n"
)


cat(
  "\nTOP SPECIES BY ABUNDANCE\n"
)

print(
  species_top_abundance %>%
    dplyr::select(
      database,
      taxon,
      prevalence_percent,
      mean_relative_abundance_percent
    ),
  n = 30
)


cat(
  "\nTOP SPECIES BY PREVALENCE\n"
)

print(
  species_top_prevalence %>%
    dplyr::select(
      database,
      taxon,
      prevalence_percent,
      mean_relative_abundance_percent
    ),
  n = 30
)


cat(
  "\nTOP GENERA BY ABUNDANCE\n"
)

print(
  genus_top_abundance %>%
    dplyr::select(
      database,
      taxon,
      prevalence_percent,
      mean_relative_abundance_percent
    ),
  n = 30
)


cat(
  "\nTOP GENERA BY PREVALENCE\n"
)

print(
  genus_top_prevalence %>%
    dplyr::select(
      database,
      taxon,
      prevalence_percent,
      mean_relative_abundance_percent
    ),
  n = 30
)


cat(
  "\nOutput folder:\n",
  normalizePath(
    outdir,
    winslash = "/"
  ),
  "\n"
)

# ============================================================
# 14. OVERALL / GLOBAL ASSESSMENT
# ============================================================

# ============================================================
# 1. PACKAGES
# ============================================================

packages <- c(
  "dplyr",
  "tidyr"
)

for (pkg in packages) {
  
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  
}

library(dplyr)
library(tidyr)


# ============================================================
# 2. INPUT / OUTPUT
# ============================================================

indir <- file.path(
  "R_ANALYSIS",
  "18_OVERALL_GLOBAL_ASSESSMENT",
  "01_COMPOSITION_PREVALENCE"
)

outdir <- file.path(
  "R_ANALYSIS",
  "18_OVERALL_GLOBAL_ASSESSMENT",
  "03_CROSS_DATABASE_OVERLAP"
)

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)


species <- species_overall


genus <- genus_overall


# ============================================================
# 3. FUNCTION — DATABASE MEMBERSHIP
# ============================================================

make_membership <- function(dat, rank_name) {
  
  membership <- dat %>%
    dplyr::distinct(
      database,
      taxon
    ) %>%
    dplyr::mutate(
      present = TRUE
    ) %>%
    tidyr::pivot_wider(
      names_from = database,
      values_from = present,
      values_fill = FALSE
    )
  
  
  # Ensure all expected database columns exist
  
  for (db in c("ENA", "ITS2", "Sanger")) {
    
    if (!db %in% names(membership)) {
      membership[[db]] <- FALSE
    }
    
  }
  
  
  membership <- membership %>%
    dplyr::mutate(
      
      n_databases =
        as.integer(ENA) +
        as.integer(ITS2) +
        as.integer(Sanger),
      
      overlap_category =
        dplyr::case_when(
          
          ENA & ITS2 & Sanger ~
            "ENA_ITS2_Sanger",
          
          ENA & ITS2 & !Sanger ~
            "ENA_ITS2",
          
          ENA & !ITS2 & Sanger ~
            "ENA_Sanger",
          
          !ENA & ITS2 & Sanger ~
            "ITS2_Sanger",
          
          ENA & !ITS2 & !Sanger ~
            "ENA_only",
          
          !ENA & ITS2 & !Sanger ~
            "ITS2_only",
          
          !ENA & !ITS2 & Sanger ~
            "Sanger_only",
          
          TRUE ~
            "Other"
        ),
      
      rank = rank_name
    ) %>%
    dplyr::arrange(
      dplyr::desc(n_databases),
      taxon
    )
  
  
  return(membership)
}


# ============================================================
# 4. SPECIES MEMBERSHIP
# ============================================================

species_membership <- make_membership(
  species,
  "Species"
)


write.table(
  species_membership,
  file.path(
    outdir,
    "01_species_database_membership.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


# ============================================================
# 5. GENUS MEMBERSHIP
# ============================================================

genus_membership <- make_membership(
  genus,
  "Genus"
)


write.table(
  genus_membership,
  file.path(
    outdir,
    "02_genus_database_membership.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


# ============================================================
# 6. OVERLAP COUNTS
# ============================================================

species_counts <- species_membership %>%
  dplyr::count(
    overlap_category,
    name = "n_taxa"
  ) %>%
  dplyr::mutate(
    rank = "Species"
  )


genus_counts <- genus_membership %>%
  dplyr::count(
    overlap_category,
    name = "n_taxa"
  ) %>%
  dplyr::mutate(
    rank = "Genus"
  )


overlap_counts <- dplyr::bind_rows(
  species_counts,
  genus_counts
) %>%
  dplyr::select(
    rank,
    overlap_category,
    n_taxa
  )


write.table(
  overlap_counts,
  file.path(
    outdir,
    "03_species_genus_overlap_counts.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


# ============================================================
# 7. TAXA SHARED BY ALL THREE DATABASES
# ============================================================

shared_species <- species_membership %>%
  dplyr::filter(
    ENA,
    ITS2,
    Sanger
  )


shared_genera <- genus_membership %>%
  dplyr::filter(
    ENA,
    ITS2,
    Sanger
  )


write.table(
  shared_species,
  file.path(
    outdir,
    "04_species_shared_all_three_databases.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


write.table(
  shared_genera,
  file.path(
    outdir,
    "05_genera_shared_all_three_databases.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


# ============================================================
# 8. DATABASE-SPECIFIC TAXA
# ============================================================

species_specific <- species_membership %>%
  dplyr::filter(
    n_databases == 1
  )


genus_specific <- genus_membership %>%
  dplyr::filter(
    n_databases == 1
  )


write.table(
  species_specific,
  file.path(
    outdir,
    "06_database_specific_species.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


write.table(
  genus_specific,
  file.path(
    outdir,
    "07_database_specific_genera.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


# ============================================================
# 9. SHARED TAXA — ABUNDANCE + PREVALENCE
# ============================================================

species_shared_metrics <- species %>%
  dplyr::filter(
    taxon %in% shared_species$taxon
  ) %>%
  dplyr::select(
    taxon,
    database,
    prevalence_percent,
    mean_relative_abundance_percent
  ) %>%
  tidyr::pivot_wider(
    names_from = database,
    values_from = c(
      prevalence_percent,
      mean_relative_abundance_percent
    )
  )


genus_shared_metrics <- genus %>%
  dplyr::filter(
    taxon %in% shared_genera$taxon
  ) %>%
  dplyr::select(
    taxon,
    database,
    prevalence_percent,
    mean_relative_abundance_percent
  ) %>%
  tidyr::pivot_wider(
    names_from = database,
    values_from = c(
      prevalence_percent,
      mean_relative_abundance_percent
    )
  )


# ============================================================
# 10. ROBUSTNESS SUMMARY
# ============================================================

species_shared_metrics <- species_shared_metrics %>%
  dplyr::mutate(
    
    mean_prevalence =
      rowMeans(
        dplyr::select(
          .,
          dplyr::starts_with(
            "prevalence_percent_"
          )
        ),
        na.rm = TRUE
      ),
    
    min_prevalence =
      apply(
        dplyr::select(
          .,
          dplyr::starts_with(
            "prevalence_percent_"
          )
        ),
        1,
        min,
        na.rm = TRUE
      ),
    
    mean_abundance =
      rowMeans(
        dplyr::select(
          .,
          dplyr::starts_with(
            "mean_relative_abundance_percent_"
          )
        ),
        na.rm = TRUE
      )
  ) %>%
  dplyr::arrange(
    dplyr::desc(min_prevalence),
    dplyr::desc(mean_abundance)
  )


genus_shared_metrics <- genus_shared_metrics %>%
  dplyr::mutate(
    
    mean_prevalence =
      rowMeans(
        dplyr::select(
          .,
          dplyr::starts_with(
            "prevalence_percent_"
          )
        ),
        na.rm = TRUE
      ),
    
    min_prevalence =
      apply(
        dplyr::select(
          .,
          dplyr::starts_with(
            "prevalence_percent_"
          )
        ),
        1,
        min,
        na.rm = TRUE
      ),
    
    mean_abundance =
      rowMeans(
        dplyr::select(
          .,
          dplyr::starts_with(
            "mean_relative_abundance_percent_"
          )
        ),
        na.rm = TRUE
      )
  ) %>%
  dplyr::arrange(
    dplyr::desc(min_prevalence),
    dplyr::desc(mean_abundance)
  )


write.table(
  species_shared_metrics,
  file.path(
    outdir,
    "08_shared_species_abundance_prevalence.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


write.table(
  genus_shared_metrics,
  file.path(
    outdir,
    "09_shared_genera_abundance_prevalence.csv"
  ),
  sep = ",",
  quote = TRUE,
  row.names = FALSE
)


# ============================================================
# 11. FINAL REPORT
# ============================================================

cat(
  "\n============================================\n",
  "CROSS-DATABASE OVERLAP COMPLETE\n",
  "============================================\n"
)


cat(
  "\nOVERLAP COUNTS\n"
)

print(
  overlap_counts,
  row.names = FALSE
)


cat(
  "\nSPECIES SHARED BY ALL THREE DATABASES:\n",
  nrow(shared_species),
  "\n"
)

print(
  shared_species$taxon
)


cat(
  "\nGENERA SHARED BY ALL THREE DATABASES:\n",
  nrow(shared_genera),
  "\n"
)

print(
  shared_genera$taxon
)


cat(
  "\nMOST ROBUST SHARED GENERA\n"
)

print(
  genus_shared_metrics %>%
    dplyr::select(
      taxon,
      min_prevalence,
      mean_prevalence,
      mean_abundance
    ) %>%
    dplyr::slice_head(
      n = 20
    ),
  n = 20
)


cat(
  "\nOutput folder:\n",
  normalizePath(
    outdir,
    winslash = "/"
  ),
  "\n"
)
