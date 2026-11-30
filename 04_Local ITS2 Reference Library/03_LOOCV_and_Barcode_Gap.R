
# ============================================================
# ITS2 SANGER - TAKSONOMIK COZUNURLUK
# ============================================================

library(dplyr)
library(ggplot2)

workdir <- "C:/Users/Pelin/OneDrive/Belgeler/PhD"
outdir <- file.path(workdir, "HAPLOTYPE_ITS2")

dir.create(outdir, showWarnings = FALSE)

# 1. Dosyalari bul
find_file <- function(folder, pattern) {
  files <- list.files(
    folder,
    pattern = pattern,
    full.names = TRUE
  )
  if (length(files) != 1) {
    stop(
      "Beklenen dosya tek olarak bulunamadi: ",
      pattern,
      "\nBulunanlar: ",
      paste(basename(files), collapse = ", ")
    )
  }
  files
}

meta_file <- find_file(
  workdir,
  "^metadata(\\([0-9]+\\))?\\.tsv$"
)

loocv_file <- find_file(
  workdir,
  "^loocv_predictions(\\([0-9]+\\))?\\.tsv$"
)

meta <- read.delim(
  meta_file,
  stringsAsFactors = FALSE
)

pred <- read.delim(
  loocv_file,
  stringsAsFactors = FALSE
)

stopifnot(
  nrow(meta) == 101,
  nrow(pred) == 101,
  !anyDuplicated(meta$SequenceID),
  setequal(meta$SequenceID, pred$Query)
)

# 2. Taksonomik etiketleri siniflandir
meta <- meta %>%
  mutate(
    Species = trimws(Species),
    Genus = trimws(Genus),
    
    species_epithet = vapply(
      strsplit(Species, "\\s+"),
      function(x) {
        if (length(x) >= 2) x[2] else NA_character_
      },
      character(1)
    ),
    
    valid_species_label =
      !is.na(species_epithet) &
      !is.na(Genus) &
      !is.na(Species) &
      !tolower(species_epithet) %in%
      c("sp.", "sp", "spp.", "spp") &
      tolower(species_epithet) != tolower(Genus) &
      grepl(
        "^[a-z][a-z-]*$",
        species_epithet
      ),
    
    n_species_references = as.integer(
      ave(
        rep(1L, n()),
        Species,
        FUN = length
      )
    ),
    
    n_genus_references = as.integer(
      ave(
        rep(1L, n()),
        Genus,
        FUN = length
      )
    )
  )

# 3. LOOCV sonuclariyla birlestir
dat <- pred %>%
  left_join(
    meta %>%
      select(
        SequenceID,
        valid_species_label,
        n_species_references,
        n_genus_references
      ),
    by = c("Query" = "SequenceID")
  ) %>%
  mutate(
    SpeciesCorrect = as.character(SpeciesCorrect) == "True",
    GenusCorrect = as.character(GenusCorrect) == "True",
    
    reference_category = case_when(
      !valid_species_label ~ "Genus-only / unresolved",
      n_species_references == 1 ~ "Named species - singleton",
      n_species_references >= 2 ~ "Named species - replicated"
    ),
    
    reference_category = factor(
      reference_category,
      levels = c(
        "Named species - singleton",
        "Named species - replicated",
        "Genus-only / unresolved"
      )
    )
  )

# 4. Kategori bazinda dogruluk
summary_table <- dat %>%
  group_by(reference_category) %>%
  summarise(
    n = n(),
    species_correct = sum(SpeciesCorrect),
    genus_correct = sum(GenusCorrect),
    species_accuracy = mean(SpeciesCorrect),
    genus_accuracy = mean(GenusCorrect),
    .groups = "drop"
  )

# 5. Genel ve filtrelenmis ozet
overall <- dat %>%
  summarise(
    group = "All references",
    n = n(),
    species_correct = sum(SpeciesCorrect),
    genus_correct = sum(GenusCorrect),
    species_accuracy = mean(SpeciesCorrect),
    genus_accuracy = mean(GenusCorrect)
  )

replicated <- dat %>%
  filter(
    valid_species_label,
    n_species_references >= 2
  ) %>%
  summarise(
    group = "Replicated named species",
    n = n(),
    species_correct = sum(SpeciesCorrect),
    genus_correct = sum(GenusCorrect),
    species_accuracy = mean(SpeciesCorrect),
    genus_accuracy = mean(GenusCorrect)
  )

overall_summary <- bind_rows(
  overall,
  replicated
)

# 6. Yanlis eslesen ornekler
errors <- dat %>%
  filter(
    valid_species_label,
    n_species_references >= 2,
    !SpeciesCorrect
  ) %>%
  select(
    Query,
    TrueSpecies,
    NearestNeighbor,
    NN_Species,
    p_distance,
    n_species_references
  )

# 7. Sonuclari kaydet
write.csv(
  dat,
  file.path(outdir, "17_LOOCV_reference_categories.csv"),
  row.names = FALSE
)

write.csv(
  summary_table,
  file.path(outdir, "18_LOOCV_category_summary.csv"),
  row.names = FALSE
)

write.csv(
  overall_summary,
  file.path(outdir, "19_LOOCV_overall_vs_replicated.csv"),
  row.names = FALSE
)

write.csv(
  errors,
  file.path(outdir, "20_LOOCV_misclassified_replicated.csv"),
  row.names = FALSE
)

# 8. Grafik
plot_data <- summary_table %>%
  select(
    reference_category,
    species_accuracy,
    genus_accuracy
  ) %>%
  tidyr::pivot_longer(
    cols = c(species_accuracy, genus_accuracy),
    names_to = "Taxonomic_level",
    values_to = "Accuracy"
  ) %>%
  mutate(
    Taxonomic_level = recode(
      Taxonomic_level,
      species_accuracy = "Species",
      genus_accuracy = "Genus"
    )
  )

p <- ggplot(
  plot_data,
  aes(
    x = reference_category,
    y = Accuracy,
    fill = Taxonomic_level
  )
) +
  geom_col(
    position = position_dodge(width = 0.75),
    width = 0.65
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, 1)
  ) +
  scale_fill_manual(
    values = c(
      Species = "#427AA1",
      Genus = "#D89B45"
    )
  ) +
  labs(
    x = "Reference representation",
    y = "LOOCV nearest-neighbor agreement",
    fill = "Taxonomic level"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(
      angle = 20,
      hjust = 1
    ),
    legend.position = "top"
  )

ggsave(
  file.path(outdir, "21_LOOCV_reference_coverage.pdf"),
  p,
  width = 9,
  height = 5.5
)

print(summary_table)
print(overall_summary)
print(errors)
print(p)



# =====================================================
# ITS2 SANGER - BARCODE GAP ANALIZI
# MEVCUT HIZALAMA VE METAVERILERLE
# =====================================================

library(Biostrings)
library(dplyr)

# Dosyalari bilgisayarindan sec
cat("MAFFT hizalanmis FASTA dosyasini sec:\n")
alignment_file <- file.choose()

cat("metadata.tsv dosyasini sec:\n")
metadata_file <- file.choose()

# Dosyalari oku
dna <- readDNAStringSet(alignment_file)

meta <- read.delim(
  metadata_file,
  stringsAsFactors = FALSE
)

# Ornek kimliklerini eslestir
meta <- meta[
  match(names(dna), meta$SequenceID),
]

if (anyNA(meta$SequenceID)) {
  stop("FASTA ve metadata ornek kimlikleri eslesmiyor.")
}

# Kontrol
cat("Dizi sayisi:", length(dna), "\n")
cat("Metadata kaydi:", nrow(meta), "\n")

# Tur duzeyinde tanimlanmis kayitlari belirle
is_named_species <- function(x) {
  if (is.na(x)) return(FALSE)
  
  parts <- strsplit(trimws(x), "\\s+")[[1]]
  
  length(parts) == 2 &&
    grepl("^[A-Z][a-z-]+$", parts[1]) &&
    grepl("^[a-z][a-z-]+$", parts[2]) &&
    tolower(parts[1]) != tolower(parts[2])
}

meta$named_species <- vapply(
  meta$Species,
  is_named_species,
  logical(1)
)

# Hizalamayi matrise donustur
mat <- toupper(as.matrix(dna))
valid <- c("A", "C", "G", "T")

# Ayni cins icindeki tum ikili karsilastirmalar
pairs <- combn(seq_len(nrow(mat)), 2)

result <- lapply(seq_len(ncol(pairs)), function(k) {
  
  i <- pairs[1, k]
  j <- pairs[2, k]
  
  if (!meta$named_species[i] ||
      !meta$named_species[j]) return(NULL)
  
  if (meta$Genus[i] != meta$Genus[j]) return(NULL)
  
  usable <- mat[i, ] %in% valid &
    mat[j, ] %in% valid
  
  overlap <- sum(usable)
  
  if (overlap == 0) return(NULL)
  
  differences <- sum(
    mat[i, usable] != mat[j, usable]
  )
  
  data.frame(
    genus = meta$Genus[i],
    sample_1 = meta$SequenceID[i],
    sample_2 = meta$SequenceID[j],
    species_1 = meta$Species[i],
    species_2 = meta$Species[j],
    comparison = ifelse(
      meta$Species[i] == meta$Species[j],
      "within_species",
      "between_species"
    ),
    overlap_bp = overlap,
    differences = differences,
    p_distance = differences / overlap
  )
})

pair_table <- bind_rows(result)

# Tur ici maksimum uzaklik
within <- pair_table %>%
  filter(comparison == "within_species") %>%
  group_by(genus, species = species_1) %>%
  summarise(
    max_within = max(p_distance),
    .groups = "drop"
  )

# Turler arasi minimum uzaklik
between <- bind_rows(
  pair_table %>%
    filter(comparison == "between_species") %>%
    transmute(genus, species = species_1, p_distance),
  pair_table %>%
    filter(comparison == "between_species") %>%
    transmute(genus, species = species_2, p_distance)
) %>%
  group_by(genus, species) %>%
  summarise(
    min_between = min(p_distance),
    .groups = "drop"
  )

# Barcode gap
barcode_gap <- full_join(
  within,
  between,
  by = c("genus", "species")
) %>%
  mutate(
    gap = min_between - max_within,
    status = case_when(
      is.na(max_within) ~ "Insufficient replication",
      is.na(min_between) ~ "No congeneric comparison",
      gap > 0 ~ "Positive barcode gap",
      TRUE ~ "No positive barcode gap"
    )
  )

# Sonuclari kaydet
output_dir <- dirname(alignment_file)

write.csv(
  pair_table,
  file.path(output_dir, "22_barcode_gap_pairwise.csv"),
  row.names = FALSE
)

write.csv(
  barcode_gap,
  file.path(output_dir, "23_barcode_gap_by_species.csv"),
  row.names = FALSE
)

cat("\nBARCODE GAP SONUCLARI\n")
print(barcode_gap)
