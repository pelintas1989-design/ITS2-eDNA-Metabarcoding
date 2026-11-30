# Reproduction of original 15_FAMILY_ANALYSIS (two analyses)
# Only input: ALL_DATABASES_HARMONIZED_LONG_V4.tsv
# Output: CSV tables and PDF figures in original subfolders
# No legacy result files are read. No FINAL_V4 folder.

# ============================================================
# FAMILY-LEVEL DATABASE CONCORDANCE — V4
#
# Analysis:
#   1. Family recovery by database
#   2. Global pairwise overlap / Jaccard
#   3. Per-sample pairwise Jaccard
#   4. Jaccard by sample type
#   5. Kruskal-Wallis + pairwise Wilcoxon (BH)
#   6. PDF figures
#
# DATA:
#   merged only
#   Air / Pollen / Honey only
#
# IMPORTANT:
#   Presence/absence family concordance.
#   Abundances are NOT combined across processing strategies.
# ============================================================


# ============================================================
# 0. WORKING DIRECTORY
# ============================================================

project_dir <- Sys.getenv('PHD_PROJECT_DIR', unset=file.path(Sys.getenv('USERPROFILE'),'OneDrive','Belgeler','PhD'))
if (!dir.exists(project_dir)) project_dir <- getwd()
setwd(project_dir)


# ============================================================
# 1. PACKAGES
# ============================================================

packages <- c(
  "dplyr",
  "tidyr",
  "ggplot2"
)

for (pkg in packages) {
  
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  
}

library(dplyr)
library(tidyr)
library(ggplot2)


# ============================================================
# 2. INPUT / OUTPUT
# ============================================================

input_file <- "ALL_DATABASES_HARMONIZED_LONG_V4.tsv"
if (!file.exists(input_file)) stop("V4 input not found: ", normalizePath(input_file, mustWork=FALSE))

outdir <- file.path(
  "R_ANALYSIS",
  "15_FAMILY_ANALYSIS",
  "01_DATABASE_CONCORDANCE"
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
# 4. FILTER ANALYSIS DATA
# ============================================================

fam <- dat %>%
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
    !is.na(family),
    trimws(family) != ""
  ) %>%
  dplyr::select(
    sample,
    sample_type,
    database,
    family,
    abundance
  )


# ============================================================
# 5. AGGREGATE FAMILY ABUNDANCE WITHIN SAMPLE
# ============================================================

fam_sample <- fam %>%
  dplyr::group_by(
    sample,
    sample_type,
    database,
    family
  ) %>%
  dplyr::summarise(
    abundance = sum(
      abundance,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  dplyr::filter(
    abundance > 0
  )


# ============================================================
# 6. BASIC QC
# ============================================================

qc_database <- fam_sample %>%
  dplyr::group_by(
    database
  ) %>%
  dplyr::summarise(
    n_samples = dplyr::n_distinct(sample),
    n_families = dplyr::n_distinct(family),
    .groups = "drop"
  )


write.table(
  qc_database,
  file.path(
    outdir,
    "01_family_recovery_by_database.csv"
  ),
  sep = ",",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 7. GLOBAL FAMILY SETS
# ============================================================

families_ENA <- sort(
  unique(
    fam_sample$family[
      fam_sample$database == "ENA"
    ]
  )
)

families_ITS2 <- sort(
  unique(
    fam_sample$family[
      fam_sample$database == "ITS2"
    ]
  )
)

families_Sanger <- sort(
  unique(
    fam_sample$family[
      fam_sample$database == "Sanger"
    ]
  )
)


# ============================================================
# 8. GLOBAL PAIRWISE JACCARD FUNCTION
# ============================================================

global_jaccard <- function(set1, set2, db1, db2) {
  
  shared <- intersect(
    set1,
    set2
  )
  
  union_set <- union(
    set1,
    set2
  )
  
  data.frame(
    database_1 = db1,
    database_2 = db2,
    n_database_1 = length(set1),
    n_database_2 = length(set2),
    n_shared = length(shared),
    n_union = length(union_set),
    jaccard = ifelse(
      length(union_set) > 0,
      length(shared) / length(union_set),
      NA_real_
    ),
    stringsAsFactors = FALSE
  )
}


global_overlap <- dplyr::bind_rows(
  
  global_jaccard(
    families_ENA,
    families_ITS2,
    "ENA",
    "ITS2"
  ),
  
  global_jaccard(
    families_ENA,
    families_Sanger,
    "ENA",
    "Sanger"
  ),
  
  global_jaccard(
    families_ITS2,
    families_Sanger,
    "ITS2",
    "Sanger"
  )
)


write.table(
  global_overlap,
  file.path(
    outdir,
    "02_GLOBAL_family_pairwise_Jaccard.csv"
  ),
  sep = ",",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 9. GLOBAL THREE-WAY OVERLAP
# ============================================================

shared_all_three <- Reduce(
  intersect,
  list(
    families_ENA,
    families_ITS2,
    families_Sanger
  )
)


unique_ENA <- setdiff(
  families_ENA,
  union(
    families_ITS2,
    families_Sanger
  )
)

unique_ITS2 <- setdiff(
  families_ITS2,
  union(
    families_ENA,
    families_Sanger
  )
)

unique_Sanger <- setdiff(
  families_Sanger,
  union(
    families_ENA,
    families_ITS2
  )
)


global_summary <- data.frame(
  
  metric = c(
    "ENA_total_families",
    "ITS2_total_families",
    "Sanger_total_families",
    "shared_all_three",
    "ENA_unique",
    "ITS2_unique",
    "Sanger_unique"
  ),
  
  value = c(
    length(families_ENA),
    length(families_ITS2),
    length(families_Sanger),
    length(shared_all_three),
    length(unique_ENA),
    length(unique_ITS2),
    length(unique_Sanger)
  )
)


write.table(
  global_summary,
  file.path(
    outdir,
    "03_GLOBAL_family_overlap_summary.csv"
  ),
  sep = ",",
  quote = FALSE,
  row.names = FALSE
)


write.table(
  data.frame(
    family = shared_all_three
  ),
  file.path(
    outdir,
    "04_families_shared_all_three_databases.csv"
  ),
  sep = ",",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 10. PER-SAMPLE FAMILY JACCARD
# ============================================================

sample_info <- fam_sample %>%
  dplyr::distinct(
    sample,
    sample_type
  ) %>%
  dplyr::arrange(
    sample
  )


comparison_list <- list(
  c("ENA", "ITS2"),
  c("ENA", "Sanger"),
  c("ITS2", "Sanger")
)


per_sample_results <- list()

result_index <- 1


for (i in seq_len(nrow(sample_info))) {
  
  current_sample <- sample_info$sample[i]
  
  current_type <- sample_info$sample_type[i]
  
  
  sample_dat <- fam_sample %>%
    dplyr::filter(
      sample == current_sample
    )
  
  
  for (comparison in comparison_list) {
    
    db1 <- comparison[1]
    db2 <- comparison[2]
    
    
    set1 <- unique(
      sample_dat$family[
        sample_dat$database == db1
      ]
    )
    
    set2 <- unique(
      sample_dat$family[
        sample_dat$database == db2
      ]
    )
    
    
    shared <- intersect(
      set1,
      set2
    )
    
    union_set <- union(
      set1,
      set2
    )
    
    
    per_sample_results[[result_index]] <- data.frame(
      
      sample = current_sample,
      sample_type = current_type,
      
      database_1 = db1,
      database_2 = db2,
      
      comparison = paste0(
        db1,
        "_vs_",
        db2
      ),
      
      n_database_1 = length(set1),
      n_database_2 = length(set2),
      
      n_shared = length(shared),
      n_union = length(union_set),
      
      Jaccard = ifelse(
        length(union_set) > 0,
        length(shared) / length(union_set),
        NA_real_
      ),
      
      stringsAsFactors = FALSE
    )
    
    
    result_index <- result_index + 1
  }
}


per_sample_jaccard <- dplyr::bind_rows(
  per_sample_results
)


# ============================================================
# 11. JACCARD QC
# ============================================================

if (
  any(
    per_sample_jaccard$Jaccard < 0 |
    per_sample_jaccard$Jaccard > 1,
    na.rm = TRUE
  )
) {
  
  stop(
    "STOP: Jaccard values outside 0–1 detected."
  )
}


jaccard_recalculated <- with(
  per_sample_jaccard,
  ifelse(
    n_union > 0,
    n_shared / n_union,
    NA_real_
  )
)


if (
  !isTRUE(
    all.equal(
      per_sample_jaccard$Jaccard,
      jaccard_recalculated
    )
  )
) {
  
  stop(
    "STOP: Jaccard calculation QC failed."
  )
}


write.table(
  per_sample_jaccard,
  file.path(
    outdir,
    "05_PER_SAMPLE_family_Jaccard.csv"
  ),
  sep = ",",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 12. PER-SAMPLE JACCARD SUMMARY
# ============================================================

per_sample_summary <- per_sample_jaccard %>%
  dplyr::group_by(
    comparison
  ) %>%
  dplyr::summarise(
    
    n_samples = sum(
      !is.na(Jaccard)
    ),
    
    mean_Jaccard = mean(
      Jaccard,
      na.rm = TRUE
    ),
    
    median_Jaccard = median(
      Jaccard,
      na.rm = TRUE
    ),
    
    sd_Jaccard = sd(
      Jaccard,
      na.rm = TRUE
    ),
    
    min_Jaccard = min(
      Jaccard,
      na.rm = TRUE
    ),
    
    max_Jaccard = max(
      Jaccard,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )


write.table(
  per_sample_summary,
  file.path(
    outdir,
    "06_PER_SAMPLE_family_Jaccard_summary.csv"
  ),
  sep = ",",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 13. JACCARD BY SAMPLE TYPE
# ============================================================

sample_type_summary <- per_sample_jaccard %>%
  dplyr::group_by(
    comparison,
    sample_type
  ) %>%
  dplyr::summarise(
    
    n = sum(
      !is.na(Jaccard)
    ),
    
    mean_Jaccard = mean(
      Jaccard,
      na.rm = TRUE
    ),
    
    median_Jaccard = median(
      Jaccard,
      na.rm = TRUE
    ),
    
    sd_Jaccard = sd(
      Jaccard,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )


write.table(
  sample_type_summary,
  file.path(
    outdir,
    "07_family_Jaccard_by_sample_type.csv"
  ),
  sep = ",",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 14. KRUSKAL-WALLIS BY DATABASE PAIR
# ============================================================

kw_results <- list()

kw_index <- 1


for (comp in unique(
  per_sample_jaccard$comparison
)) {
  
  temp <- per_sample_jaccard %>%
    dplyr::filter(
      comparison == comp,
      !is.na(Jaccard)
    )
  
  
  kw <- kruskal.test(
    Jaccard ~ sample_type,
    data = temp
  )
  
  
  kw_results[[kw_index]] <- data.frame(
    
    comparison = comp,
    statistic = unname(
      kw$statistic
    ),
    df = unname(
      kw$parameter
    ),
    p_value = kw$p.value,
    
    stringsAsFactors = FALSE
  )
  
  
  kw_index <- kw_index + 1
}


kw_table <- dplyr::bind_rows(
  kw_results
) %>%
  dplyr::mutate(
    p_BH = p.adjust(
      p_value,
      method = "BH"
    )
  )


write.table(
  kw_table,
  file.path(
    outdir,
    "08_KruskalWallis_family_Jaccard_sample_type.csv"
  ),
  sep = ",",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 15. PAIRWISE WILCOXON WITHIN EACH DATABASE PAIR
# ============================================================

wilcox_results <- list()

wilcox_index <- 1


sample_type_pairs <- list(
  c("Air", "Pollen"),
  c("Air", "Honey"),
  c("Pollen", "Honey")
)


for (comp in unique(
  per_sample_jaccard$comparison
)) {
  
  temp <- per_sample_jaccard %>%
    dplyr::filter(
      comparison == comp,
      !is.na(Jaccard)
    )
  
  
  for (pair in sample_type_pairs) {
    
    group1 <- pair[1]
    group2 <- pair[2]
    
    
    x <- temp$Jaccard[
      temp$sample_type == group1
    ]
    
    y <- temp$Jaccard[
      temp$sample_type == group2
    ]
    
    
    test <- wilcox.test(
      x,
      y,
      exact = FALSE
    )
    
    
    wilcox_results[[wilcox_index]] <- data.frame(
      
      comparison = comp,
      
      sample_type_1 = group1,
      sample_type_2 = group2,
      
      n_1 = length(x),
      n_2 = length(y),
      
      median_1 = median(
        x,
        na.rm = TRUE
      ),
      
      median_2 = median(
        y,
        na.rm = TRUE
      ),
      
      W = unname(
        test$statistic
      ),
      
      p_value = test$p.value,
      
      stringsAsFactors = FALSE
    )
    
    
    wilcox_index <- wilcox_index + 1
  }
}


wilcox_table <- dplyr::bind_rows(
  wilcox_results
) %>%
  dplyr::group_by(
    comparison
  ) %>%
  dplyr::mutate(
    p_BH = p.adjust(
      p_value,
      method = "BH"
    )
  ) %>%
  dplyr::ungroup()


write.table(
  wilcox_table,
  file.path(
    outdir,
    "09_pairwise_Wilcoxon_family_Jaccard_BH.csv"
  ),
  sep = ",",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 16. FIGURE LABELS / COLORS
# ============================================================

sample_colors <- c(
  "Air" = "#4C9BE8",
  "Pollen" = "#E78AC3",
  "Honey" = "#F2A93B"
)


per_sample_jaccard <- per_sample_jaccard %>%
  dplyr::mutate(
    
    comparison_label = dplyr::recode(
      comparison,
      "ENA_vs_ITS2" = "ENA vs ITS2",
      "ENA_vs_Sanger" = "ENA vs Sanger",
      "ITS2_vs_Sanger" = "ITS2 vs Sanger"
    ),
    
    comparison_label = factor(
      comparison_label,
      levels = c(
        "ENA vs ITS2",
        "ENA vs Sanger",
        "ITS2 vs Sanger"
      )
    ),
    
    sample_type = factor(
      sample_type,
      levels = c(
        "Air",
        "Pollen",
        "Honey"
      )
    )
  )


# ============================================================
# 17. PDF 1 — GLOBAL FAMILY JACCARD
# ============================================================

global_plot_dat <- global_overlap %>%
  dplyr::mutate(
    
    comparison = paste(
      database_1,
      "vs",
      database_2
    ),
    
    comparison = factor(
      comparison,
      levels = c(
        "ENA vs ITS2",
        "ENA vs Sanger",
        "ITS2 vs Sanger"
      )
    )
  )


p_global <- ggplot(
  global_plot_dat,
  aes(
    x = comparison,
    y = jaccard
  )
) +
  
  geom_col(
    width = 0.65
  ) +
  
  geom_text(
    aes(
      label = sprintf(
        "%.3f",
        jaccard
      )
    ),
    vjust = -0.4,
    size = 4
  ) +
  
  coord_cartesian(
    ylim = c(
      0,
      min(
        1,
        max(
          global_plot_dat$jaccard
        ) + 0.10
      )
    )
  ) +
  
  labs(
    x = NULL,
    y = "Jaccard similarity",
    title = "Global family-level database concordance",
    subtitle = "Merged Air, Pollen and Honey samples"
  ) +
  
  theme_classic(
    base_size = 12
  ) +
  
  theme(
    axis.text.x = element_text(
      angle = 20,
      hjust = 1
    )
  )


ggsave(
  filename = file.path(
    outdir,
    "10_GLOBAL_family_database_Jaccard.pdf"
  ),
  plot = p_global,
  width = 7,
  height = 5
)


# ============================================================
# 18. PDF 2 — PER-SAMPLE FAMILY JACCARD
# ============================================================

p_sample <- ggplot(
  per_sample_jaccard,
  aes(
    x = sample_type,
    y = Jaccard,
    fill = sample_type
  )
) +
  
  geom_boxplot(
    width = 0.62,
    outlier.shape = NA,
    alpha = 0.75
  ) +
  
  geom_jitter(
    width = 0.12,
    size = 1.5,
    alpha = 0.65
  ) +
  
  facet_wrap(
    ~ comparison_label,
    nrow = 1
  ) +
  
  scale_fill_manual(
    values = sample_colors
  ) +
  
  scale_y_continuous(
    limits = c(
      0,
      1
    )
  ) +
  
  labs(
    x = NULL,
    y = "Family-level Jaccard similarity",
    title = "Per-sample family-level database concordance",
    subtitle = "Merged reads only"
  ) +
  
  theme_classic(
    base_size = 12
  ) +
  
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold"
    )
  )


ggsave(
  filename = file.path(
    outdir,
    "11_PER_SAMPLE_family_Jaccard_by_sample_type.pdf"
  ),
  plot = p_sample,
  width = 10,
  height = 5
)


# ============================================================
# 19. FINAL CONSOLE REPORT
# ============================================================

cat(
  "\n============================================\n",
  "FAMILY DATABASE CONCORDANCE COMPLETE\n",
  "============================================\n"
)


cat(
  "\nFAMILY RECOVERY BY DATABASE\n"
)

print(
  qc_database,
  row.names = FALSE
)


cat(
  "\nGLOBAL FAMILY JACCARD\n"
)

print(
  global_overlap,
  row.names = FALSE
)


cat(
  "\nGLOBAL OVERLAP SUMMARY\n"
)

print(
  global_summary,
  row.names = FALSE
)


cat(
  "\nPER-SAMPLE JACCARD SUMMARY\n"
)

print(
  per_sample_summary,
  row.names = FALSE
)


cat(
  "\nJACCARD BY SAMPLE TYPE\n"
)

print(
  sample_type_summary,
  row.names = FALSE
)


cat(
  "\nKRUSKAL-WALLIS\n"
)

print(
  kw_table,
  row.names = FALSE
)


cat(
  "\nPAIRWISE WILCOXON + BH\n"
)

print(
  wilcox_table,
  row.names = FALSE
)


cat(
  "\nShared by all three databases:",
  length(shared_all_three),
  "families\n"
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
# CORE FAMILY ANALYSIS — V4
#
# Definition:
# Core family = detected in >=80% of samples
# within each Database × Sample Type combination
#
# DATA:
# merged only
# Air / Pollen / Honey only
#
# Outputs:
# 1. Family prevalence table
# 2. Core family list
# 3. Core family counts
# 4. Universal core families within each database
# 5. Cross-database universal core families
# 6. Prevalence heatmap PDF
# ============================================================


# ============================================================
# 0. WORKING DIRECTORY
# ============================================================

project_dir <- Sys.getenv('PHD_PROJECT_DIR', unset=file.path(Sys.getenv('USERPROFILE'),'OneDrive','Belgeler','PhD'))
if (!dir.exists(project_dir)) project_dir <- getwd()
setwd(project_dir)


# ============================================================
# 1. PACKAGES
# ============================================================

packages <- c(
  "dplyr",
  "tidyr",
  "ggplot2"
)

for (pkg in packages) {
  
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  
}

library(dplyr)
library(tidyr)
library(ggplot2)


# ============================================================
# 2. INPUT / OUTPUT
# ============================================================

input_file <- "ALL_DATABASES_HARMONIZED_LONG_V4.tsv"
if (!file.exists(input_file)) stop("V4 input not found: ", normalizePath(input_file, mustWork=FALSE))

outdir <- file.path(
  "R_ANALYSIS",
  "15_FAMILY_ANALYSIS",
  "02_CORE_FAMILIES"
)

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 3. LOAD DATA
# ============================================================

dat <- read.delim(
  input_file,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)


# ============================================================
# 4. FILTER MERGED BIOLOGICAL SAMPLES
# ============================================================

fam <- dat %>%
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
    !is.na(family),
    trimws(family) != ""
  ) %>%
  dplyr::select(
    sample,
    sample_type,
    database,
    family,
    abundance
  )


# ============================================================
# 5. AGGREGATE FAMILY ABUNDANCE PER SAMPLE
# ============================================================

fam_sample <- fam %>%
  dplyr::group_by(
    sample,
    sample_type,
    database,
    family
  ) %>%
  dplyr::summarise(
    abundance = sum(
      abundance,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  dplyr::filter(
    abundance > 0
  )


# ============================================================
# 6. NUMBER OF SAMPLES PER DATABASE × SAMPLE TYPE
# ============================================================

sample_counts <- fam_sample %>%
  dplyr::distinct(
    sample,
    sample_type,
    database
  ) %>%
  dplyr::count(
    database,
    sample_type,
    name = "n_samples"
  )


write.table(
  sample_counts,
  file.path(
    outdir,
    "01_sample_counts_by_database_sample_type.csv"
  ),
  sep = ",",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 7. FAMILY PREVALENCE
# ============================================================

family_prevalence <- fam_sample %>%
  dplyr::distinct(
    sample,
    sample_type,
    database,
    family
  ) %>%
  dplyr::count(
    database,
    sample_type,
    family,
    name = "n_positive_samples"
  ) %>%
  dplyr::left_join(
    sample_counts,
    by = c(
      "database",
      "sample_type"
    )
  ) %>%
  dplyr::mutate(
    prevalence = n_positive_samples / n_samples,
    core_80 = prevalence >= 0.80
  ) %>%
  dplyr::arrange(
    database,
    sample_type,
    dplyr::desc(prevalence),
    family
  )


write.table(
  family_prevalence,
  file.path(
    outdir,
    "02_family_prevalence_all.csv"
  ),
  sep = ",",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 8. CORE FAMILY LIST
# ============================================================

core_families <- family_prevalence %>%
  dplyr::filter(
    core_80
  )


write.table(
  core_families,
  file.path(
    outdir,
    "03_core_families_prevalence80.csv"
  ),
  sep = ",",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 9. CORE FAMILY COUNTS
# ============================================================

core_counts <- core_families %>%
  dplyr::count(
    database,
    sample_type,
    name = "n_core_families"
  ) %>%
  tidyr::complete(
    database = c(
      "ENA",
      "ITS2",
      "Sanger"
    ),
    sample_type = c(
      "Air",
      "Pollen",
      "Honey"
    ),
    fill = list(
      n_core_families = 0
    )
  ) %>%
  dplyr::arrange(
    database,
    sample_type
  )


write.table(
  core_counts,
  file.path(
    outdir,
    "04_core_family_counts.csv"
  ),
  sep = ",",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 10. UNIVERSAL CORE FAMILY WITHIN EACH DATABASE
#
# Core in Air AND Pollen AND Honey
# ============================================================

universal_within_db <- core_families %>%
  dplyr::distinct(
    database,
    sample_type,
    family
  ) %>%
  dplyr::count(
    database,
    family,
    name = "n_sample_types"
  ) %>%
  dplyr::filter(
    n_sample_types == 3
  ) %>%
  dplyr::arrange(
    database,
    family
  )


write.table(
  universal_within_db,
  file.path(
    outdir,
    "05_universal_core_families_within_database.csv"
  ),
  sep = ",",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 11. COUNT UNIVERSAL CORE FAMILIES PER DATABASE
# ============================================================

universal_counts <- universal_within_db %>%
  dplyr::count(
    database,
    name = "n_universal_core_families"
  ) %>%
  tidyr::complete(
    database = c(
      "ENA",
      "ITS2",
      "Sanger"
    ),
    fill = list(
      n_universal_core_families = 0
    )
  )


write.table(
  universal_counts,
  file.path(
    outdir,
    "06_universal_core_family_counts.csv"
  ),
  sep = ",",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 12. CROSS-DATABASE UNIVERSAL CORE FAMILIES
#
# Family must be universal core in ENA, ITS2 and Sanger
# ============================================================

cross_database_core <- universal_within_db %>%
  dplyr::count(
    family,
    name = "n_databases"
  ) %>%
  dplyr::filter(
    n_databases == 3
  ) %>%
  dplyr::arrange(
    family
  )


write.table(
  cross_database_core,
  file.path(
    outdir,
    "07_cross_database_universal_core_families.csv"
  ),
  sep = ",",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 13. UNIVERSAL CORE MATRIX
# ============================================================

universal_matrix <- universal_within_db %>%
  dplyr::mutate(
    present = 1
  ) %>%
  dplyr::select(
    family,
    database,
    present
  ) %>%
  tidyr::pivot_wider(
    names_from = database,
    values_from = present,
    values_fill = 0
  ) %>%
  dplyr::arrange(
    family
  )


write.table(
  universal_matrix,
  file.path(
    outdir,
    "08_universal_core_family_database_matrix.csv"
  ),
  sep = ",",
  quote = FALSE,
  row.names = FALSE
)


# ============================================================
# 14. HEATMAP DATA
#
# Only families that are core in at least one
# Database × Sample Type combination
# ============================================================

heatmap_families <- sort(
  unique(
    core_families$family
  )
)


heatmap_dat <- family_prevalence %>%
  dplyr::filter(
    family %in% heatmap_families
  ) %>%
  tidyr::complete(
    database = c(
      "ENA",
      "ITS2",
      "Sanger"
    ),
    sample_type = c(
      "Air",
      "Pollen",
      "Honey"
    ),
    family = heatmap_families,
    fill = list(
      n_positive_samples = 0,
      prevalence = 0,
      core_80 = FALSE
    )
  )


# ============================================================
# 15. ORDER FAMILIES BY MEAN PREVALENCE
# ============================================================

family_order <- heatmap_dat %>%
  dplyr::group_by(
    family
  ) %>%
  dplyr::summarise(
    mean_prevalence = mean(
      prevalence,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  dplyr::arrange(
    mean_prevalence
  ) %>%
  dplyr::pull(
    family
  )


heatmap_dat <- heatmap_dat %>%
  dplyr::mutate(
    family = factor(
      family,
      levels = family_order
    ),
    sample_type = factor(
      sample_type,
      levels = c(
        "Air",
        "Pollen",
        "Honey"
      )
    ),
    database = factor(
      database,
      levels = c(
        "ENA",
        "ITS2",
        "Sanger"
      )
    )
  )


# ============================================================
# 16. CORE FAMILY PREVALENCE HEATMAP
# ============================================================

p_heat <- ggplot(
  heatmap_dat,
  aes(
    x = sample_type,
    y = family,
    fill = prevalence
  )
) +
  
  geom_tile() +
  
  geom_point(
    data = heatmap_dat %>%
      dplyr::filter(
        core_80
      ),
    shape = 21,
    size = 2,
    fill = NA,
    stroke = 0.7
  ) +
  
  facet_wrap(
    ~ database,
    nrow = 1
  ) +
  
  scale_fill_gradient(
    low = "white",
    high = "black",
    limits = c(
      0,
      1
    )
  ) +
  
  labs(
    x = NULL,
    y = "Family",
    fill = "Prevalence",
    title = "Family prevalence across sample types",
    subtitle = "Open circles indicate core families (prevalence ≥80%)"
  ) +
  
  theme_classic(
    base_size = 11
  ) +
  
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold"
    ),
    axis.text.y = element_text(
      size = 7
    )
  )


ggsave(
  filename = file.path(
    outdir,
    "09_core_family_prevalence_heatmap.pdf"
  ),
  plot = p_heat,
  width = 11,
  height = max(
    6,
    length(heatmap_families) * 0.20
  ),
  limitsize = FALSE
)


# ============================================================
# 17. FINAL REPORT
# ============================================================

cat(
  "\n============================================\n",
  "CORE FAMILY ANALYSIS COMPLETE\n",
  "============================================\n"
)


cat(
  "\nSAMPLE COUNTS\n"
)

print(
  sample_counts,
  row.names = FALSE
)


cat(
  "\nCORE FAMILY COUNTS (>=80% prevalence)\n"
)

print(
  core_counts,
  row.names = FALSE
)


cat(
  "\nUNIVERSAL CORE FAMILY COUNTS\n",
  "(core in Air + Pollen + Honey within each database)\n"
)

print(
  universal_counts,
  row.names = FALSE
)


cat(
  "\nCROSS-DATABASE UNIVERSAL CORE FAMILIES\n"
)

if (nrow(cross_database_core) == 0) {
  
  cat(
    "None\n"
  )
  
} else {
  
  print(
    cross_database_core,
    row.names = FALSE
  )
  
}


cat(
  "\nOutput folder:\n",
  normalizePath(
    outdir,
    winslash = "/"
  ),
  "\n"
)

# ============================================================
