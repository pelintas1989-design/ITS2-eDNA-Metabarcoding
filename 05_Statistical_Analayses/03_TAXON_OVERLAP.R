# 03_TAXON_OVERLAP

local_dir <- "C:/Users/PhD"
if (!nzchar(Sys.getenv("PHD_PROJECT_DIR")) && dir.exists(local_dir)) project_dir <- local_dir
input_file <- file.path(project_dir, "ALL_SAMPLES.tsv")
out_dir <- file.path(project_dir, "R_ANALYSIS", "03_TAXON_OVERLAP")

required <- c("dplyr", "tidyr", "readr", "ggplot2", "ggVennDiagram", "patchwork")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install missing packages: install.packages(c(", paste(sprintf('"%s"', missing), collapse = ", "), "))")
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2)})

if (!file.exists(input_file)) input_file <- file.choose()
for (folder in c("CSV", "FIGURES_PDF")) dir.create(file.path(out_dir, folder), recursive = TRUE, showWarnings = FALSE)
csv_dir <- file.path(out_dir, "CSV")
fig_dir <- file.path(out_dir, "FIGURES_PDF")
write_csv <- function(x, filename) readr::write_csv(x, file.path(csv_dir, filename), na = "")

dbs <- c("ENA", "ITS2", "Sanger")
types <- c("Air", "Pollen", "Honey")
regions <- c("Air only", "Pollen only", "Honey only", "Air + Pollen", "Air + Honey", "Pollen + Honey", "Air + Pollen + Honey")
set.seed(123)

raw <- readr::read_tsv(input_file, show_col_types = FALSE, progress = FALSE)
needed <- c("sample", "sample_type", "database", "processing", "read", "taxonomic_rank", "species", "genus", "abundance")
if (length(setdiff(needed, names(raw)))) stop("Missing columns: ", paste(setdiff(needed, names(raw)), collapse = ", "))
raw <- raw %>% mutate(across(all_of(c("sample", "sample_type", "database", "processing", "read", "taxonomic_rank", "species", "genus")), as.character), abundance = suppressWarnings(as.numeric(abundance)))
raw <- raw %>% filter(processing == "merged", read == "merged", sample_type %in% types, database %in% dbs, !is.na(sample), trimws(sample) != "", is.finite(abundance), abundance > 0)

# Prevent double-counting individual biological samples in QC.
manifest <- raw %>% distinct(sample, sample_type, database)
if (manifest %>% count(sample, database) %>% filter(n > 1) %>% nrow() > 0) stop("A sample/database has conflicting sample_type labels")

# In V4, species field can be populated even when the actual assignment is genus-level.
# Species analyses therefore MUST require taxonomic_rank == 'species'.
make_level <- function(level) {
  x <- if (level == "Species") {
    raw %>% filter(taxonomic_rank == "species") %>% mutate(taxon = trimws(species))
  } else {
    raw %>% filter(taxonomic_rank %in% c("species", "genus")) %>% mutate(taxon = trimws(genus))
  }
  x %>% filter(!is.na(taxon), nzchar(taxon), !tolower(taxon) %in% c("na", "unassigned", "unknown", "unclassified")) %>%
    group_by(database, sample_type, sample, taxon) %>% summarise(abundance = sum(abundance), .groups = "drop")
}

make_plot <- function(presence, db, level) {
  x <- presence %>% filter(database == db)
  sets <- lapply(types, function(t) x$taxon[x[[t]] == 1L]); names(sets) <- types
  ggVennDiagram::ggVennDiagram(sets, label_alpha = 0, label = "both", category.names = types) +
    scale_fill_gradient(low = "white", high = "grey70") +
    labs(title = db) + theme_void(base_size = 11) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 14), legend.position = "none")
}

for (level in c("Species", "Genus")) {
  tag <- tolower(level)
  dat <- make_level(level)
  if (nrow(dat) == 0) stop("No positive-abundance ", level, " assignments after filtering")
  sample_presence <- dat %>% distinct(database, sample_type, sample, taxon)
  qc <- tidyr::expand_grid(database = dbs, sample_type = types) %>%
    left_join(manifest %>% count(database, sample_type, name = "n_samples_total"), by = c("database", "sample_type")) %>%
    left_join(sample_presence %>% group_by(database, sample_type) %>% summarise(n_samples_with_taxa = n_distinct(sample), n_taxa = n_distinct(taxon), .groups = "drop"), by = c("database", "sample_type")) %>%
    mutate(across(starts_with("n_"), ~replace_na(.x, 0L)))
  write_csv(qc, paste0("01_", tag, "_overlap_QC.csv"))

  presence <- sample_presence %>% distinct(database, sample_type, taxon) %>%
    mutate(present = 1L) %>% pivot_wider(names_from = sample_type, values_from = present, values_fill = 0L)
  for (t in types) if (!t %in% names(presence)) presence[[t]] <- 0L
  presence <- presence %>% select(database, taxon, all_of(types)) %>% arrange(database, taxon)
  write_csv(presence, paste0("02_", tag, "_presence_by_sample_type.csv"))

  reg <- presence %>% mutate(overlap_region = case_when(
    Air == 1 & Pollen == 0 & Honey == 0 ~ "Air only",
    Air == 0 & Pollen == 1 & Honey == 0 ~ "Pollen only",
    Air == 0 & Pollen == 0 & Honey == 1 ~ "Honey only",
    Air == 1 & Pollen == 1 & Honey == 0 ~ "Air + Pollen",
    Air == 1 & Pollen == 0 & Honey == 1 ~ "Air + Honey",
    Air == 0 & Pollen == 1 & Honey == 1 ~ "Pollen + Honey",
    Air == 1 & Pollen == 1 & Honey == 1 ~ "Air + Pollen + Honey",
    TRUE ~ "INVALID"))
  if (any(reg$overlap_region == "INVALID")) stop("Unexpected Venn region")
  write_csv(reg, paste0("03_", tag, "_overlap_regions.csv"))

  counts <- tidyr::expand_grid(database = dbs, overlap_region = regions) %>%
    left_join(reg %>% count(database, overlap_region, name = "n_taxa"), by = c("database", "overlap_region")) %>%
    mutate(n_taxa = replace_na(n_taxa, 0L)) %>% group_by(database) %>%
    mutate(total_union = sum(n_taxa), percent_union = if_else(total_union > 0, round(100 * n_taxa / total_union, 2), 0)) %>% ungroup()
  write_csv(counts, paste0("04_", tag, "_overlap_region_counts.csv"))

  summary <- presence %>% group_by(database) %>% summarise(
    Air_taxa = sum(Air), Pollen_taxa = sum(Pollen), Honey_taxa = sum(Honey),
    Total_union_taxa = n(), Shared_all_three = sum(Air == 1 & Pollen == 1 & Honey == 1), .groups = "drop")
  write_csv(summary, paste0("05_", tag, "_overlap_summary.csv"))
  write_csv(reg %>% arrange(database, match(overlap_region, regions), taxon), paste0("06_", tag, "_taxon_lists_by_overlap_region.csv"))

  # Biological sample prevalence, not simply the pooled set membership.
  prevalence <- sample_presence %>% count(database, sample_type, taxon, name = "n_samples_detected") %>%
    left_join(qc %>% select(database, sample_type, n_samples_total), by = c("database", "sample_type")) %>%
    mutate(prevalence = if_else(n_samples_total > 0, n_samples_detected / n_samples_total, NA_real_)) %>%
    arrange(database, taxon, sample_type)
  write_csv(prevalence, paste0("07_", tag, "_sample_prevalence.csv"))

  # One table to verify pooled richness and all seven disjoint regions agree.
  checks <- summary %>% left_join(counts %>% group_by(database) %>% summarise(region_sum = sum(n_taxa), .groups = "drop"), by = "database") %>%
    mutate(regions_match_union = region_sum == Total_union_taxa, all_three_not_exceed_union = Shared_all_three <= Total_union_taxa)
  write_csv(checks, paste0("08_", tag, "_integrity_checks.csv"))
  if (!all(checks$regions_match_union & checks$all_three_not_exceed_union)) stop("Overlap QC failed for ", level)

  plots <- lapply(dbs, function(db) make_plot(presence, db, level))
  combined <- patchwork::wrap_plots(plots, nrow = 1) + patchwork::plot_annotation(
    title = paste(level, "overlap among Air, Pollen and Honey"),
    subtitle = "Merged ITS2 metabarcoding assignments across reference databases")
  ggsave(file.path(fig_dir, paste0("01_", tag, "_overlap_combined.pdf")), combined, width = 14, height = 5.3, device = grDevices::cairo_pdf)
  for (i in seq_along(dbs)) ggsave(file.path(fig_dir, paste0("02_", tag, "_", dbs[i], "_venn.pdf")), plots[[i]], width = 6, height = 5.5, device = grDevices::cairo_pdf)
  message(level, " overlap complete: ", nrow(presence), " database-specific taxon records")
}

capture.output(sessionInfo(), file = file.path(out_dir, "RUN_INFO.txt"))
message("Done. CSV: ", csv_dir, " | PDF: ", fig_dir)
