# 01 DATA QC


# 0. PROJECT ROOT
# Set the R working directory to the project folder before running this script.
project_dir <- getwd()

# 1. PACKAGES
cran_packages <- c("dplyr", "tidyr", "ggplot2", "readxl")
for (pkg in cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(readxl)
})

# 2. PATHS
master_path <- "ALL_SAMPLES.tsv"
metadata_path <- "metadata.xlsx"
# Select the original input files if their names or locations differ.
if (!file.exists(master_path)) master_path <- file.choose()
if (!file.exists(metadata_path)) metadata_path <- file.choose()
out_dir <- file.path("R_ANALYSIS", "01_DATA_QC")
csv_dir <- file.path(out_dir, "CSV")
fig_dir <- file.path(out_dir, "FIGURES_PDF")
dir.create(csv_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(master_path), file.exists(metadata_path))

save_csv <- function(x, filename) {
  utils::write.csv(x, file.path(csv_dir, filename), row.names = FALSE, na = "")
}

# 3. LOAD WITHOUT MODIFYING ORIGINALS
master <- read.delim(master_path, sep = "\t", stringsAsFactors = FALSE,
                     check.names = FALSE, quote = "", comment.char = "")
meta_raw <- readxl::read_excel(metadata_path)
required_master <- c("sample", "sample_type", "database", "processing", "read",
                     "taxonomic_rank", "genus", "species", "abundance")
required_meta <- c("Sample Type", "Sample", "HiveID", "Date", "Temprature", "Month")
stopifnot(all(required_master %in% names(master)))
stopifnot(all(required_meta %in% names(meta_raw)))

meta <- meta_raw %>% transmute(
  sample = trimws(as.character(.data[["Sample"]])),
  metadata_sample_type = trimws(as.character(.data[["Sample Type"]])),
  hive_id = as.character(.data[["HiveID"]]),
  date = as.Date(.data[["Date"]]),
  temperature = suppressWarnings(as.numeric(.data[["Temprature"]])),
  month = as.character(.data[["Month"]])
)

# 4. CORE INTEGRITY
master <- master %>% mutate(
  sample = trimws(as.character(sample)),
  sample_type = trimws(as.character(sample_type)),
  database = trimws(as.character(database)),
  processing = trimws(as.character(processing)),
  read = trimws(as.character(read))
)
master$abundance <- suppressWarnings(as.numeric(master$abundance))
if (any(is.na(master$abundance) | !is.finite(master$abundance) | master$abundance < 0)) {
  stop("Invalid abundance: missing, nonfinite or negative value detected")
}
if (anyDuplicated(meta$sample)) stop("Duplicate sample identifiers in metadata")

bio_types <- c("Air", "Pollen", "Honey")
db_levels <- c("ENA", "ITS2", "Sanger")
master_samples <- master %>% distinct(sample, sample_type)
if (anyDuplicated(master_samples$sample)) stop("A sample has multiple sample_type values")
biological_samples <- master_samples %>% filter(sample_type %in% bio_types)

# 5. QC TABLES
qc_overview <- data.frame(
  metric = c("master_rows", "master_columns", "master_unique_samples",
             "biological_unique_samples", "metadata_rows", "metadata_unique_samples",
             "total_abundance_all_processing_and_databases"),
  value = c(nrow(master), ncol(master), n_distinct(master$sample),
            nrow(biological_samples), nrow(meta), n_distinct(meta$sample),
            sum(master$abundance))
)
save_csv(qc_overview, "01_dataset_overview.csv")

sample_counts <- master_samples %>% count(sample_type, name = "n_samples")
save_csv(sample_counts, "02_sample_type_counts.csv")

layer_qc <- master %>%
  group_by(database, processing, read, sample_type) %>%
  summarise(n_rows = n(), n_samples = n_distinct(sample),
            total_abundance = sum(abundance), .groups = "drop") %>%
  arrange(database, processing, read, sample_type)
save_csv(layer_qc, "03_database_processing_read_QC.csv")

metadata_match <- full_join(
  biological_samples %>% rename(master_sample_type = sample_type),
  meta, by = "sample") %>%
  mutate(match_status = case_when(
    is.na(master_sample_type) ~ "metadata_only",
    is.na(metadata_sample_type) ~ "master_only",
    master_sample_type != metadata_sample_type ~ "sample_type_mismatch",
    TRUE ~ "matched")) %>% arrange(sample)
save_csv(metadata_match, "04_metadata_matching.csv")
save_csv(metadata_match %>% count(match_status, name = "n_samples"),
         "05_metadata_matching_summary.csv")

missing_qc <- data.frame(
  column = names(master),
  n_missing = vapply(master, function(x) sum(is.na(x) | (is.character(x) & trimws(x) == "")), numeric(1)),
  n_unique_nonmissing = vapply(master, function(x) length(unique(x[!is.na(x) & !(is.character(x) & trimws(x) == "")])), integer(1))
)
save_csv(missing_qc, "06_missing_values_by_column.csv")

rank_qc <- master %>% filter(sample_type %in% bio_types,
                             processing == "merged", read == "merged") %>%
  count(database, sample_type, taxonomic_rank, name = "n_rows")
save_csv(rank_qc, "07_taxonomic_rank_merged_QC.csv")

if ("taxonomy_qc_status" %in% names(master)) {
  taxonomy_qc <- master %>% count(database, taxonomy_qc_status, name = "n_rows")
  save_csv(taxonomy_qc, "08_taxonomy_QC_status.csv")
}

# 6. FIGURE: biological sample counts
sample_colors <- c(Air = "#4C9BE8", Pollen = "#E78AC3", Honey = "#F2A93B")
plot_data <- biological_samples %>% count(sample_type, name = "n_samples") %>%
  mutate(sample_type = factor(sample_type, levels = bio_types))
p <- ggplot(plot_data, aes(x = sample_type, y = n_samples, fill = sample_type)) +
  geom_col(width = 0.65, color = "grey25", linewidth = 0.25) +
  geom_text(aes(label = n_samples), vjust = -0.5, size = 4) +
  scale_fill_manual(values = sample_colors, drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.13))) +
  labs(title = "Biological sample distribution", x = NULL, y = "Number of samples") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))
ggsave(file.path(fig_dir, "01_biological_sample_distribution.pdf"),
       plot = p, width = 7, height = 5, device = grDevices::cairo_pdf)

# 7. REPORT & STRICT CHECKS
cat("\n=== DATA QC COMPLETE ===\n")
print(qc_overview, row.names = FALSE)
print(sample_counts)
print(metadata_match %>% count(match_status))
cat("CSV output:", normalizePath(csv_dir, winslash = "/"), "\n")
cat("PDF output:", normalizePath(fig_dir, winslash = "/"), "\n")
if (any(metadata_match$match_status != "matched")) {
  warning("Metadata mismatch found: inspect 04_metadata_matching.csv")
}
if (nrow(biological_samples) != 87) warning("Biological sample count differs from expected 87")
