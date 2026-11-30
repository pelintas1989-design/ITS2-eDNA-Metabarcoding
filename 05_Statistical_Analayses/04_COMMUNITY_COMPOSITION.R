# 04_COMMUNITY_COMPOSITION.

# ---- 0. USER SETTINGS ------------------------------------------------------
# Use the local PhD directory when available; otherwise use the working directory.
local_dir <- file.path(Sys.getenv("USERPROFILE"), "OneDrive", "Belgeler", "PhD")
project_dir <- if (nzchar(Sys.getenv("USERPROFILE")) && dir.exists(local_dir)) local_dir else getwd()
input_file <- file.path(project_dir, "ALL_SAMPLES.tsv")
if (!file.exists(input_file) && interactive()) input_file <- file.choose()
out_dir <- file.path(project_dir, "R_ANALYSIS", "04_COMMUNITY_COMPOSITION")
top_n <- 10L
# The relative-abundance denominator is the total abundance of valid taxa
# at the respective rank, NOT all raw reads (see README below).

required <- c("dplyr", "tidyr", "readr", "ggplot2", "scales")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: install.packages(c(", paste(shQuote(missing), collapse=", "), "))")
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2)})
if (!file.exists(input_file)) stop("Input not found: ", input_file)
csv_dir <- file.path(out_dir, "CSV")
fig_dir <- file.path(out_dir, "FIGURES_PDF")
dir.create(csv_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
save_csv <- function(x, name) readr::write_csv(x, file.path(csv_dir, name), na = "")

dbs <- c("ENA", "ITS2", "Sanger")
types <- c("Air", "Pollen", "Honey")
# Distinct colors for taxa (Air/Pollen/Honey colors are reserved for sample-type plots).
# Fixed and reproducible colors, shared within each rank; Other is gray.
set.seed(123)

# ---- 1. READ AND VALIDATE --------------------------------------------------
raw <- readr::read_tsv(input_file, show_col_types = FALSE, progress = FALSE)
needed <- c("sample", "sample_type", "database", "processing", "read",
            "taxonomic_rank", "species", "genus", "abundance")
if (length(setdiff(needed, names(raw)))) stop("Missing columns: ", paste(setdiff(needed, names(raw)), collapse = ", "))
raw <- raw %>%
  mutate(across(all_of(setdiff(needed, "abundance")), as.character),
         abundance = suppressWarnings(as.numeric(abundance))) %>%
  filter(processing == "merged", read == "merged", sample_type %in% types,
         database %in% dbs, !is.na(sample), nzchar(trimws(sample)),
         is.finite(abundance), abundance > 0)
if (nrow(raw) == 0) stop("No positive-abundance merged records")
manifest <- raw %>% distinct(sample, sample_type, database)
if (manifest %>% count(sample, database) %>% filter(n > 1) %>% nrow() > 0)
  stop("Conflicting sample-type labels within sample/database")
# Ensure each sample has one sample_type even across databases.
if (manifest %>% count(sample) %>% left_join(manifest %>% distinct(sample, sample_type) %>% count(sample, name="n_types"), by="sample") %>% filter(n_types > 1) %>% nrow() > 0)
  stop("A sample has inconsistent sample_type across databases")

# ---- 2. COMMON FUNCTIONS --------------------------------------------------
valid_taxon <- function(x) {
  !is.na(x) & nzchar(trimws(x)) &
    !tolower(trimws(x)) %in% c("na", "unknown", "unassigned", "unclassified", "unidentified", "none", "null")
}
prepare_rank <- function(level) {
  x <- if (level == "Species") {
    raw %>% filter(taxonomic_rank == "species") %>% mutate(taxon = trimws(species))
  } else {
    raw %>% filter(taxonomic_rank %in% c("species", "genus")) %>% mutate(taxon = trimws(genus))
  }
  x %>% filter(valid_taxon(taxon)) %>%
    group_by(database, sample, sample_type, taxon) %>%
    summarise(abundance = sum(abundance), .groups = "drop")
}

# ---- 3. RUN BOTH RANKS -----------------------------------------------------
for (level in c("Species", "Genus")) {
  tag <- tolower(level)
  cat("\n========== ", toupper(level), " COMMUNITY COMPOSITION ==========\n", sep = "")
  abundance <- prepare_rank(level)
  if (!nrow(abundance)) stop("No valid ", level, " taxa")
  save_csv(abundance, paste0("01_", tag, "_abundance_by_sample.csv"))

  # Manifest includes samples with no valid assignment at this rank.
  # These samples cannot be normalized to 1 and must not be silently counted as zeros.
  totals <- abundance %>% group_by(database, sample, sample_type) %>%
    summarise(assigned_total = sum(abundance), n_detected_taxa = n(), .groups = "drop")
  sample_qc <- manifest %>% left_join(totals, by = c("database", "sample", "sample_type")) %>%
    mutate(has_rank_assignment = !is.na(assigned_total) & assigned_total > 0,
           assigned_total = replace(assigned_total, is.na(assigned_total), 0),
           n_detected_taxa = replace(n_detected_taxa, is.na(n_detected_taxa), 0L)) %>%
    arrange(database, sample_type, sample)
  save_csv(sample_qc, paste0("02_", tag, "_sample_coverage_QC.csv"))
  valid_samples <- sample_qc %>% filter(has_rank_assignment) %>%
    select(database, sample, sample_type, assigned_total)

  relative <- abundance %>% inner_join(valid_samples, by = c("database", "sample", "sample_type")) %>%
    mutate(relative_abundance = abundance / assigned_total)
  save_csv(relative, paste0("03_", tag, "_relative_abundance_by_sample.csv"))
  sum_qc <- relative %>% group_by(database, sample, sample_type) %>%
    summarise(relative_sum = sum(relative_abundance), .groups = "drop") %>%
    mutate(pass = abs(relative_sum - 1) < 1e-8)
  if (any(!sum_qc$pass)) stop(level, ": relative-abundance normalization failed")
  save_csv(sum_qc, paste0("04_", tag, "_relative_abundance_QC.csv"))

  # Explicit zeros for taxa not observed in a particular sample, per database.
  taxa <- relative %>% distinct(database, taxon)
  complete <- valid_samples %>% select(database, sample, sample_type) %>%
    inner_join(taxa, by = "database") %>%
    left_join(relative %>% select(database, sample, sample_type, taxon, relative_abundance),
              by = c("database", "sample", "sample_type", "taxon")) %>%
    mutate(relative_abundance = tidyr::replace_na(relative_abundance, 0))

  group_mean <- complete %>% group_by(database, sample_type, taxon) %>%
    summarise(mean_relative_abundance = mean(relative_abundance),
              median_relative_abundance = median(relative_abundance),
              prevalence = mean(relative_abundance > 0),
              n_samples = n(), .groups = "drop")
  save_csv(group_mean, paste0("05_", tag, "_mean_relative_abundance_by_sampletype.csv"))

  # Rank top taxa across ALL eligible biological samples in each database.
  top_taxa <- complete %>% group_by(database, taxon) %>%
    summarise(overall_mean_relative_abundance = mean(relative_abundance),
              overall_prevalence = mean(relative_abundance > 0), .groups = "drop") %>%
    group_by(database) %>% arrange(desc(overall_mean_relative_abundance), taxon, .by_group = TRUE) %>%
    slice_head(n = top_n) %>% ungroup()
  save_csv(top_taxa, paste0("06_", tag, "_top", top_n, "_taxa_by_database.csv"))

  # Aggregate at the sample level BEFORE group averaging. This guarantees that
  # 'Other' includes all non-top taxa and that stacked bars sum to 100%.
  plot_sample <- relative %>%
    left_join(top_taxa %>% transmute(database, taxon, is_top = TRUE),
              by = c("database", "taxon")) %>%
    mutate(display_taxon = if_else(!is.na(is_top), taxon, "Other")) %>%
    group_by(database, sample, sample_type, display_taxon) %>%
    summarise(relative_abundance = sum(relative_abundance), .groups = "drop")
  # Include zero-valued top taxa in every sample. The Other category is also
  # explicitly included even when no non-top taxa exist in a database.
  display_taxa <- top_taxa %>% transmute(database, display_taxon = taxon) %>%
    bind_rows(tibble(database = dbs, display_taxon = "Other")) %>% distinct()
  plot_complete <- valid_samples %>% select(database, sample, sample_type) %>%
    inner_join(display_taxa, by = "database") %>%
    left_join(plot_sample, by = c("database", "sample", "sample_type", "display_taxon")) %>%
    mutate(relative_abundance = tidyr::replace_na(relative_abundance, 0))
  plot_group <- plot_complete %>% group_by(database, sample_type, display_taxon) %>%
    summarise(mean_relative_abundance = mean(relative_abundance),
              n_samples = n(), .groups = "drop")
  save_csv(plot_group, paste0("07_", tag, "_top", top_n, "_stacked_bar_data.csv"))
  plot_qc <- plot_group %>% group_by(database, sample_type) %>%
    summarise(stacked_sum = sum(mean_relative_abundance), .groups = "drop") %>%
    mutate(pass = abs(stacked_sum - 1) < 1e-8)
  save_csv(plot_qc, paste0("08_", tag, "_stacked_bar_QC.csv"))
  if (any(!plot_qc$pass)) stop(level, ": stacked bars do not sum to 1")

  # A per-database plot avoids mixing different taxon palettes and crowded legends.
  # Each database's top taxa have a fixed alphabetical legend order.
  db_plots <- list()
  all_taxa <- sort(setdiff(unique(plot_group$display_taxon), "Other"))
  all_colors <- c(setNames(scales::hue_pal()(length(all_taxa)), all_taxa), Other = "#B9B9B9")
  for (db in dbs) {
    pd <- plot_group %>% filter(database == db) %>%
      mutate(sample_type = factor(sample_type, levels = types))
    if (!nrow(pd)) next
    ordered_taxa <- sort(setdiff(unique(pd$display_taxon), "Other"))
    pd$display_taxon <- factor(pd$display_taxon, levels = c(ordered_taxa, "Other"))
    # Use a stable palette (hue palette), reserving gray for Other.
    taxon_colors <- all_colors[c(ordered_taxa, "Other")]
    p <- ggplot(pd, aes(x = sample_type, y = mean_relative_abundance, fill = display_taxon)) +
      geom_col(width = 0.72, color = "white", linewidth = 0.12) +
      scale_fill_manual(values = taxon_colors, breaks = c(ordered_taxa, "Other"), drop = FALSE) +
      scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                         limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
      labs(x = NULL, y = "Mean relative abundance (%)", fill = paste("Plant", tag),
           title = paste(db, "—", level, "community composition"),
           subtitle = paste("Top", top_n, "taxa by database-wide mean; remainder = Other")) +
      theme_classic(base_size = 12) +
      theme(axis.text.x = element_text(face = "bold"),
            legend.text = element_text(face = "italic", size = 9),
            legend.title = element_text(face = "bold"),
            plot.title = element_text(face = "bold"),
            legend.key.height = grid::unit(0.5, "cm")) +
      guides(fill = guide_legend(ncol = 1))
    db_plots[[db]] <- p
    ggsave(file.path(fig_dir, paste0("02_", tag, "_", db, "_top", top_n, "_composition.pdf")),
           p, width = 9.5, height = 6.3, device = grDevices::cairo_pdf)
  }
  # Faceted summary: per-database top taxa remain distinct. Legends necessarily
  # list the union of taxa across databases; use the individual PDFs for print.
  combined <- plot_group %>%
    mutate(sample_type = factor(sample_type, levels = types),
           database = factor(database, levels = dbs),
           display_taxon = factor(display_taxon, levels = c(all_taxa, "Other"))) %>%
    ggplot(aes(sample_type, mean_relative_abundance, fill = display_taxon)) +
    geom_col(width = 0.72, color = "white", linewidth = 0.08) +
    facet_wrap(~ database, nrow = 1) +
    scale_fill_manual(values = all_colors, drop = TRUE) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                       limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "Mean relative abundance (%)", fill = paste("Plant", tag),
         title = paste(level, "composition across Air, Pollen and Honey"),
         subtitle = paste("Top", top_n, "taxa selected independently for each reference database")) +
    theme_classic(base_size = 11) +
    theme(strip.text = element_text(face = "bold", size = 12),
          axis.text.x = element_text(face = "bold"),
          legend.text = element_text(face = "italic", size = 8),
          plot.title = element_text(face = "bold")) +
    guides(fill = guide_legend(ncol = 2))
  ggsave(file.path(fig_dir, paste0("01_", tag, "_combined_top", top_n, "_composition.pdf")),
         combined, width = 15, height = 8.5, device = grDevices::cairo_pdf)

  cat("Eligible sample-database combinations: ", nrow(valid_samples), "\n", sep = "")
  cat("Excluded due to no valid rank assignment: ", sum(!sample_qc$has_rank_assignment), "\n", sep = "")
  print(plot_qc)
}

# ---- 4. AUDIT TRAIL --------------------------------------------------------
writeLines(c(
  "04_COMMUNITY_COMPOSITION — reproducibility record",
  paste("Input:", normalizePath(input_file)),
  "Filtering: processing=merged; read=merged; positive finite abundance; Air/Pollen/Honey; ENA/ITS2/Sanger",
  "Species: taxonomic_rank=species and valid species label",
  "Genus: taxonomic_rank in {species, genus} and valid genus label",
  "Denominator: total reads assigned to valid taxa at that rank within sample/database",
  "Samples with zero valid assignments at a rank are excluded from that rank's group means (recorded in coverage QC)",
  "Top taxa: highest mean sample-level relative abundance over all eligible samples within database",
  "Group means: arithmetic means of sample-level relative abundances including explicit zeros",
  "CAUTION: compositional summaries are descriptive; unequal sample sizes and amplification/reference biases affect interpretation",
  paste("R:", R.version.string),
  paste("Run time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  "Package versions:",
  paste(vapply(required, function(p) paste(p, as.character(utils::packageVersion(p)), sep = "="), character(1)), collapse = "; "),
  "Session info:", capture.output(sessionInfo())
), file.path(out_dir, "RUN_INFO.txt"))
cat("\nDONE: CSV tables in ", csv_dir, "; PDFs in ", fig_dir, "\n", sep = "")
