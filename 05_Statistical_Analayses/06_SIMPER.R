# 06_SIMPER

# --- USER SETTINGS ---------------------------------------------------------
# Use the local PhD directory when available; otherwise use the working directory.
local_dir <- file.path(Sys.getenv("USERPROFILE"), "OneDrive", "Belgeler", "PhD")
project_dir <- if (nzchar(Sys.getenv("USERPROFILE")) && dir.exists(local_dir)) local_dir else getwd()
input_file <- file.path(project_dir, "ALL_SAMPLES.tsv")
out_dir <- file.path(project_dir, "R_ANALYSIS", "06_SIMPER")
seed <- 123L
n_permutations <- 9999L
threshold_pct <- 70
n_top <- 10L

packages <- c("dplyr", "tidyr", "readr", "vegan", "ggplot2")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install packages: ", paste(missing_packages, collapse = ", "))
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2)
})
if (!file.exists(input_file) && interactive()) input_file <- file.choose()
if (!file.exists(input_file)) stop("Input file not found: ", input_file)

sample_colors <- c(Air = "#4C9BE8", Pollen = "#E78AC3", Honey = "#F2A93B")
databases <- c("ENA", "ITS2", "Sanger")
sample_types <- c("Air", "Pollen", "Honey")
comparisons <- list(c("Air", "Pollen"), c("Air", "Honey"), c("Pollen", "Honey"))
comparison_levels <- c("Air vs Pollen", "Air vs Honey", "Pollen vs Honey")
valid_taxon <- function(x) {
  !is.na(x) & nzchar(trimws(x)) &
    !tolower(trimws(x)) %in% c("na", "unknown", "unassigned", "unclassified", "unidentified", "none", "null")
}
save_csv <- function(x, path) readr::write_csv(x, path, na = "")

# --- READ AND VALIDATE -----------------------------------------------------
raw <- readr::read_tsv(input_file, show_col_types = FALSE, progress = FALSE)
required <- c("sample", "sample_type", "database", "processing", "read",
              "taxonomic_rank", "species", "genus", "abundance")
if (length(setdiff(required, names(raw))))
  stop("Missing V4 columns: ", paste(setdiff(required, names(raw)), collapse = ", "))
raw <- raw %>%
  mutate(across(all_of(setdiff(required, "abundance")), as.character),
         abundance = suppressWarnings(as.numeric(abundance))) %>%
  filter(processing == "merged", read == "merged", database %in% databases,
         sample_type %in% sample_types, !is.na(sample), nzchar(trimws(sample)),
         is.finite(abundance), abundance > 0)
if (!nrow(raw)) stop("No merged/merged records with positive abundance")
manifest <- raw %>% distinct(database, sample, sample_type)
if (manifest %>% count(database, sample) %>% filter(n > 1) %>% nrow() > 0)
  stop("Conflicting sample types for the same database/sample")

prepare_rank <- function(level) {
  x <- if (level == "Species") {
    raw %>% filter(taxonomic_rank == "species") %>% mutate(taxon = trimws(species))
  } else {
    raw %>% filter(taxonomic_rank %in% c("species", "genus")) %>%
      mutate(taxon = trimws(genus))
  }
  x %>% filter(valid_taxon(taxon)) %>%
    group_by(database, sample, sample_type, taxon) %>%
    summarise(abundance = sum(abundance), .groups = "drop")
}

# --- SIMPER, SAME CORE PROCEDURE AS ORIGINAL -------------------------------
for (level in c("Species", "Genus")) {
  tag <- tolower(level)
  rank_dir <- file.path(out_dir, toupper(tag))
  csv_dir <- file.path(rank_dir, "CSV")
  pdf_dir <- file.path(rank_dir, "FIGURES_PDF")
  dir.create(csv_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(pdf_dir, recursive = TRUE, showWarnings = FALSE)
  abundance <- prepare_rank(level)
  if (!nrow(abundance)) stop("No valid assignments for ", level)

  full_list <- list(); summary_list <- list(); qc_list <- list(); coverage_list <- list()
  for (db in databases) {
    db_long <- abundance %>% filter(database == db)
    expected <- manifest %>% filter(database == db)
    present <- db_long %>% distinct(sample)
    coverage_list[[db]] <- expected %>%
      mutate(rank = level, has_rank_assignment = sample %in% present$sample) %>%
      select(rank, database, sample, sample_type, has_rank_assignment)
    if (!nrow(db_long)) {
      warning(level, " / ", db, ": no rank-resolved records")
      next
    }
    wide <- db_long %>% select(sample, taxon, abundance) %>%
      pivot_wider(names_from = taxon, values_from = abundance, values_fill = 0) %>%
      arrange(sample)
    samples <- wide$sample
    mat <- as.matrix(wide[, setdiff(names(wide), "sample"), drop = FALSE])
    storage.mode(mat) <- "numeric"
    rownames(mat) <- samples
    if (any(!is.finite(mat)) || any(rowSums(mat) <= 0)) stop("Invalid abundance matrix: ", db)
    relative_mat <- sweep(mat, 1, rowSums(mat), "/")
    stopifnot(all(abs(rowSums(relative_mat) - 1) < 1e-8))
    meta_db <- expected[match(samples, expected$sample), , drop = FALSE]
    if (anyNA(meta_db$sample) || !identical(samples, meta_db$sample))
      stop("Sample metadata mismatch: ", db)

    for (pair in comparisons) {
      g1 <- pair[1]; g2 <- pair[2]
      comparison <- paste(g1, "vs", g2)
      keep <- meta_db$sample_type %in% c(g1, g2)
      group_pair <- factor(meta_db$sample_type[keep], levels = c(g1, g2))
      mat_pair <- relative_mat[keep, , drop = FALSE]
      if (any(table(group_pair) < 2L)) {
        warning("SIMPER skipped: ", level, " / ", db, " / ", comparison,
                " (fewer than 2 samples in a group)")
        next
      }
      mat_pair <- mat_pair[, colSums(mat_pair) > 0, drop = FALSE]
      if (!ncol(mat_pair)) next
      set.seed(seed)
      sim <- vegan::simper(mat_pair, group_pair,
                           permutations = n_permutations, trace = FALSE)
      if (!length(sim)) stop("SIMPER returned no comparison: ", db, " / ", comparison)
      sim_df <- as.data.frame(sim[[1]])
      sim_df$taxon <- rownames(sim_df)
      rownames(sim_df) <- NULL
      if (!"average" %in% names(sim_df)) stop("SIMPER result missing average column")
      mean_g1 <- colMeans(mat_pair[group_pair == g1, , drop = FALSE])
      mean_g2 <- colMeans(mat_pair[group_pair == g2, , drop = FALSE])
      means <- tibble(taxon = colnames(mat_pair),
                      mean_group1 = as.numeric(mean_g1),
                      mean_group2 = as.numeric(mean_g2))
      sim_df <- as_tibble(sim_df) %>%
        left_join(means, by = "taxon") %>%
        arrange(desc(average), taxon) %>%
        mutate(rank = row_number(),
               database = db, comparison = comparison,
               group1 = g1, group2 = g2,
               average_dissimilarity_contribution = average,
               contribution_percent = if (sum(average) > 0) 100 * average / sum(average) else NA_real_,
               cumulative_percent = cumsum(contribution_percent),
               higher_in = case_when(mean_group1 > mean_group2 ~ g1,
                                     mean_group2 > mean_group1 ~ g2,
                                     TRUE ~ "Equal"),
               .before = 1)
      # BH correction within database x comparison, as in original pipeline.
      if ("p" %in% names(sim_df)) sim_df$q_BH <- p.adjust(sim_df$p, method = "BH")
      # Inclusive 70% cutoff: keep first taxon crossing threshold.
      crossing <- which(sim_df$cumulative_percent >= threshold_pct)
      cutoff <- if (length(crossing)) crossing[1] else nrow(sim_df)
      sim_70 <- sim_df[seq_len(cutoff), , drop = FALSE]
      key <- paste(db, g1, g2, sep = "_")
      full_list[[key]] <- sim_df
      summary_list[[key]] <- tibble(
        database = db, comparison = comparison,
        n_group1 = sum(group_pair == g1), n_group2 = sum(group_pair == g2),
        n_taxa_tested = nrow(sim_df), n_taxa_to_70pct = nrow(sim_70),
        top_taxon = sim_df$taxon[1],
        top_taxon_contribution_percent = sim_df$contribution_percent[1],
        average_pairwise_dissimilarity = sum(sim_df$average))
      qc_list[[key]] <- tibble(
        database = db, comparison = comparison, rank = level,
        n_taxa = nrow(sim_df), total_contribution_percent = sum(sim_df$contribution_percent),
        max_cumulative_percent = max(sim_df$cumulative_percent),
        first_crossing_rank = cutoff,
        relative_abundance_min_sum = min(rowSums(mat_pair)),
        relative_abundance_max_sum = max(rowSums(mat_pair)))
    }
  }
  full <- bind_rows(full_list)
  if (!nrow(full)) stop("No estimable SIMPER comparisons for ", level)
  sim70 <- full %>% group_by(database, comparison) %>%
    filter(rank <= {
      hit <- which(cumulative_percent >= threshold_pct)
      if (length(hit)) hit[1] else n()
    }) %>% ungroup()
  top10 <- full %>% group_by(database, comparison) %>%
    slice_head(n = n_top) %>% ungroup()
  summary_tbl <- bind_rows(summary_list)
  qc <- bind_rows(qc_list)
  coverage <- bind_rows(coverage_list)
  save_csv(full, file.path(csv_dir, "01_SIMPER_full_results.csv"))
  save_csv(sim70, file.path(csv_dir, paste0("02_SIMPER_", tag, "_to_70pct.csv")))
  save_csv(top10, file.path(csv_dir, paste0("03_SIMPER_Top10_", tag, ".csv")))
  save_csv(summary_tbl, file.path(csv_dir, "04_SIMPER_summary.csv"))
  save_csv(qc, file.path(csv_dir, "07_SIMPER_QC.csv"))
  save_csv(coverage, file.path(csv_dir, "08_sample_coverage_QC.csv"))

  # --- FIGURE 1: ORIGINAL 3x3 FACET BARPLOT -------------------------------
  # Unique within-panel identifiers retain each panel's own taxon ranking.
  plot_dat <- top10 %>%
    mutate(database = factor(database, levels = databases),
           comparison = factor(comparison, levels = comparison_levels),
           higher_in = factor(higher_in, levels = c(sample_types, "Equal")),
           taxon_plot = paste(taxon, database, comparison, sep = "___"))
  plot_dat$taxon_plot <- reorder(plot_dat$taxon_plot, plot_dat$contribution_percent)
  plot_colors <- c(sample_colors, Equal = "#999999")
  p_top <- ggplot(plot_dat, aes(x = contribution_percent, y = taxon_plot, fill = higher_in)) +
    geom_col(width = 0.72) +
    facet_grid(comparison ~ database, scales = "free_y", space = "free_y") +
    scale_fill_manual(values = plot_colors, drop = FALSE) +
    scale_y_discrete(labels = function(x) sub("___.*$", "", x)) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Contribution to Bray-Curtis dissimilarity (%)", y = NULL,
         fill = "Higher mean\nrelative abundance",
         title = paste(level, "contributing most to community dissimilarity"),
         subtitle = "Top 10 SIMPER contributors for pairwise sample-type comparisons") +
    theme_classic(base_size = 11) +
    theme(strip.text = element_text(face = "bold"),
          axis.text.y = element_text(face = "italic", size = 8),
          plot.title = element_text(face = "bold"), legend.position = "bottom")
  ggsave(file.path(pdf_dir, paste0("05_SIMPER_Top10_", tag, ".pdf")),
         p_top, width = 13, height = 12, device = grDevices::cairo_pdf)

  # --- FIGURE 2: ORIGINAL CUMULATIVE 70% CURVES --------------------------
  curve_dat <- sim70 %>%
    mutate(database = factor(database, levels = databases),
           comparison = factor(comparison, levels = comparison_levels))
  p_cumulative <- ggplot(curve_dat, aes(x = rank, y = cumulative_percent)) +
    geom_hline(yintercept = threshold_pct, linetype = 2, linewidth = 0.5) +
    geom_line(linewidth = 0.7) + geom_point(size = 1.8) +
    facet_grid(comparison ~ database, scales = "free_x") +
    scale_y_continuous(limits = c(0, 100), breaks = c(0, 20, 40, 60, 70, 80, 100)) +
    labs(x = paste(level, "rank"), y = "Cumulative contribution (%)",
         title = "Cumulative SIMPER contribution") +
    theme_classic(base_size = 11) +
    theme(strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold"))
  # Axis extends to 100 so the first contributor crossing 70% is never discarded.
  ggsave(file.path(pdf_dir, "06_SIMPER_cumulative_70pct.pdf"),
         p_cumulative, width = 12, height = 8, device = grDevices::cairo_pdf)
  # --- FIGURE 3: ORIGINAL SIMPER HEATMAPS -----------------------------------
  selected_taxa <- top10 %>%
    distinct(database, taxon)

  heat_data <- full %>%
    semi_join(selected_taxa, by = c("database", "taxon")) %>%
    select(database, comparison, taxon,
           contribution_percent) %>%
    mutate(
      comparison = factor(
        comparison,
        levels = comparison_levels
      )
    )

  # 6. Export heatmap values
  readr::write_csv(
    heat_data,
    file.path(csv_dir, "SIMPER_Heatmap_values.csv")
  )

  # 7. Colorblind-friendly palette
  heat_colors <- c(
    "#FFF7E8",  # Light cream
    "#80CDC1",  # Turquoise
    "#01665E"   # Dark teal
  )

  # 8. Generate heatmaps
  for (db in unique(heat_data$database)) {
    
    df <- heat_data %>%
      filter(database == db)
    
    # Order taxon by total contribution
    taxon_order <- df %>%
      group_by(taxon) %>%
      summarise(
        total = sum(contribution_percent, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      arrange(total) %>%
      pull(taxon)
    
    df <- df %>%
      mutate(
        taxon = factor(taxon, levels = taxon_order)
      )
    
    # Plot
    p <- ggplot(
      df,
      aes(
        x = comparison,
        y = taxon,
        fill = contribution_percent
      )
    ) +
      geom_tile(
        color = "white",
        linewidth = 0.45
      ) +
      scale_fill_gradientn(
        colours = heat_colors,
        limits = c(0, max(df$contribution_percent, na.rm = TRUE)),
        name = "SIMPER\ncontribution (%)"
      ) +
      scale_x_discrete(
        drop = FALSE,
        expand = expansion(add = 0)
      ) +
      scale_y_discrete(
        labels = function(x) {
          parse(text = paste0(
            "italic(",
            encodeString(x, quote = '"'),
            ")"
          ))
        },
        expand = expansion(add = 0)
      ) +
      labs(
        title = paste0("SIMPER — ", db),
        x = NULL,
        y = NULL
      ) +
      coord_fixed(ratio = 0.35) +
      theme_minimal(base_size = 10) +
      theme(
        panel.grid = element_blank(),
        plot.title = element_text(
          face = "bold",
          size = 12,
          hjust = 0.5
        ),
        axis.text.x = element_text(
          size = 9,
          color = "black",
          angle = 30,
          hjust = 1
        ),
        axis.text.y = element_text(
          size = 8,
          color = "black"
        ),
        legend.position = "right",
        legend.title = element_text(size = 9),
        legend.text = element_text(size = 8),
        plot.margin = margin(12, 15, 12, 12)
      )
    
    # Dynamic figure height
    fig_height <- max(5, length(taxon_order) * 0.27 + 1.7)
    
    ggsave(
      filename = file.path(
        pdf_dir,
        paste0("SIMPER_Heatmap_", db, ".pdf")
      ),
      plot = p,
      width = 7.5,
      height = fig_height,
      units = "in",
      device = grDevices::cairo_pdf
    )
  }


  cat("\n", level, " SIMPER completed. ", nrow(summary_tbl), " comparisons.\n", sep = "")
  print(qc)
}

writeLines(c("06_SIMPER standalone run", paste("Run time:", Sys.time()),
             paste("Input:", input_file),
             "Input restriction: processing == merged AND read == merged",
             "Species: taxonomic_rank == species; genus: genus+species assignments collapsed to genus",
             "Bray-Curtis SIMPER on sample-normalized relative abundance",
             paste("Random seed:", seed), paste("Permutations:", n_permutations),
             "BH adjustment within each database and comparison",
             "SIMPER is descriptive; taxon-level p-values should be interpreted cautiously",
             capture.output(sessionInfo())), file.path(out_dir, "RUN_INFO.txt"))
cat("\n06_SIMPER complete: ", out_dir, "\n", sep = "")
