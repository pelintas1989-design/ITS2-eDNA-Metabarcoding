
# ============================================================
# ITS2 SANGER REFERANS KUTUPHANESI
# ============================================================

# 1. Paketler
packages <- c("ape", "Biostrings", "ggplot2", "ggtree",
              "dplyr", "tibble", "RColorBrewer")

# ggtree Bioconductor paketidir
for (p in packages) {
  if (!requireNamespace(p, quietly = TRUE)) {
    if (p %in% c("ggtree", "Biostrings")) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) {
        install.packages("BiocManager")
      }
      BiocManager::install(p, ask = FALSE, update = FALSE)
    } else {
      install.packages(p)
    }
  }
}

library(ape)
library(Biostrings)
library(ggplot2)
library(ggtree)
library(dplyr)
library(tibble)

# 2. Dosyalari sec
cat("Hizalanmis ITS2 FASTA dosyasini sec:\n")
fasta_file <- file.choose()

cat("Metadata TSV dosyasini sec:\n")
metadata_file <- file.choose()

outdir <- dirname(fasta_file)

# 3. Verileri oku
dna <- readDNAStringSet(fasta_file)

meta <- read.delim(
  metadata_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

stopifnot(
  all(c("SequenceID", "Genus", "Species") %in% names(meta))
)

# 4. FASTA ile metadata eslestir
meta <- meta[match(names(dna), meta$SequenceID), ]

if (anyNA(meta$SequenceID)) {
  stop("FASTA ve metadata kimlikleri eslesmedi.")
}

# 5. Hizalamayi kontrol et
if (length(unique(width(dna))) != 1) {
  stop("FASTA dosyasi hizalanmis degil.")
}

# 6. Pairwise p-distance
# Bosluklar ve N karakterleri karsilastirmaya alinmaz

mat <- toupper(as.matrix(dna))
valid <- c("A", "C", "G", "T")

n <- nrow(mat)

dist_mat <- matrix(
  0, nrow = n, ncol = n,
  dimnames = list(names(dna), names(dna))
)

overlap_mat <- matrix(
  0, nrow = n, ncol = n,
  dimnames = list(names(dna), names(dna))
)

for (i in seq_len(n - 1)) {
  for (j in (i + 1):n) {
    
    keep <- mat[i, ] %in% valid &
      mat[j, ] %in% valid
    
    overlap <- sum(keep)
    
    if (overlap == 0) {
      stop(paste("Ortak ACGT pozisyonu yok:",
                 names(dna)[i], names(dna)[j]))
    }
    
    d <- mean(mat[i, keep] != mat[j, keep])
    
    dist_mat[i, j] <- d
    dist_mat[j, i] <- d
    
    overlap_mat[i, j] <- overlap
    overlap_mat[j, i] <- overlap
  }
}

# 7. Neighbor-Joining agaci
tree <- ape::nj(as.dist(dist_mat))

# Negatif dal uzunluklarini sifira sabitle
# (NJ'nin bazen uretebildigi sayisal sorunlar)
tree$edge.length <- pmax(tree$edge.length, 0)

# 8. Agac uc etiketleri
meta <- meta %>%
  mutate(
    Genus = ifelse(is.na(Genus), "Unassigned", Genus),
    Species = ifelse(is.na(Species), "Unassigned", Species),
    label = paste0(SequenceID, " | ", Species)
  )

tip_meta <- meta %>%
  select(SequenceID, Genus, Species, label)

# 9. Cinslere gore renk paleti
genera <- sort(unique(tip_meta$Genus))

colors <- setNames(
  grDevices::hcl.colors(
    length(genera),
    palette = "Dynamic"
  ),
  genera
)

# 10. Dairesel agac
p <- ggtree(
  tree,
  layout = "circular",
  size = 0.25
) %<+% tip_meta +
  geom_tippoint(
    aes(color = Genus),
    size = 1.8
  ) +
  geom_tiplab(
    aes(label = label, color = Genus),
    size = 2,
    offset = 0.008,
    align = FALSE
  ) +
  scale_color_manual(values = colors) +
  theme(
    legend.position = "right",
    plot.margin = margin(15, 40, 15, 15)
  ) +
  labs(
    title = "ITS2 Sanger Reference Library",
    subtitle = "Neighbor-Joining | Pairwise p-distance",
    color = "Genus"
  )

print(p)
class(p)
class(tree)

# Grafiği yeniden oluştur
tree_plot <- ggtree::ggtree(
  tree,
  layout = "circular",
  linewidth = 0.25
) %<+% tip_meta +
  ggtree::geom_tippoint(
    aes(color = Genus),
    size = 1.8
  ) +
  ggtree::geom_tiplab(
    aes(label = label, color = Genus),
    size = 2,
    offset = 0.008
  ) +
  ggplot2::scale_color_manual(values = colors) +
  ggplot2::theme(
    legend.position = "right",
    plot.margin = ggplot2::margin(15, 40, 15, 15)
  ) +
  ggplot2::labs(
    title = "ITS2 Sanger Reference Library",
    subtitle = "Neighbor-Joining | Pairwise p-distance",
    color = "Genus"
  )

# Grafiği görüntüle
print(tree_plot)

# PDF olarak kaydet
ggplot2::ggsave(
  filename = file.path(outdir, "24_ITS2_NJ_Circular_Tree.pdf"),
  plot = tree_plot,
  width = 18,
  height = 16,
  units = "in",
  limitsize = FALSE
)

# PNG olarak kaydet
ggplot2::ggsave(
  filename = file.path(outdir, "24_ITS2_NJ_Circular_Tree.png"),
  plot = tree_plot,
  width = 18,
  height = 16,
  units = "in",
  dpi = 300,
  limitsize = FALSE
)


library(ape)
library(ggtree)
library(ggplot2)
library(dplyr)

# 1. Mevcut agaci kontrol et
stopifnot(inherits(tree, "phylo"))

# 2. Metadata'yi yeniden hazirla
# ggtree'nin kendi 'label' sutunuyla cakismamasi icin
# yeni etiket sutununa 'display_name' diyoruz.

tip_meta_fixed <- tip_meta %>%
  as.data.frame() %>%
  select(SequenceID, Genus, Species) %>%
  mutate(
    Genus = ifelse(is.na(Genus), "Unassigned", Genus),
    Species = ifelse(is.na(Species), "Unassigned", Species),
    display_name = paste0(SequenceID, " | ", Species)
  )

# 3. ggtree icin eslestirme anahtari
# Agacin uc isimleriyle ayni olmasi gerekiyor.
tip_meta_fixed$label <- tip_meta_fixed$SequenceID

# 4. Agac verisini olustur
# Metadata'yi ggtree'nin kendi label sutununu
# bozmadan birlestiriyoruz.

tree_plot <- ggtree(
  tree,
  layout = "circular",
  size = 0.25
)

tree_plot$data <- tree_plot$data %>%
  left_join(
    tip_meta_fixed %>%
      select(label, Genus, display_name),
    by = "label"
  )

# 5. Grafikleri ekle
tree_plot <- tree_plot +
  geom_tippoint(
    aes(color = Genus),
    size = 1.8
  ) +
  geom_tiplab(
    aes(label = display_name, color = Genus),
    size = 2,
    offset = 0.008
  ) +
  scale_color_manual(
    values = colors,
    na.value = "grey50"
  ) +
  theme(
    legend.position = "right",
    plot.margin = margin(15, 40, 15, 15)
  ) +
  labs(
    title = "ITS2 Sanger Reference Library",
    subtitle = "Neighbor-Joining | Pairwise p-distance",
    color = "Genus"
  )

# 6. Grafigi goruntule
print(tree_plot)

# 7. PDF kaydet
ggsave(
  file.path(outdir, "24_ITS2_NJ_Circular_Tree.pdf"),
  plot = tree_plot,
  width = 18,
  height = 16,
  units = "in",
  limitsize = FALSE
)

# 8. PNG kaydet
ggsave(
  file.path(outdir, "24_ITS2_NJ_Circular_Tree.png"),
  plot = tree_plot,
  width = 18,
  height = 16,
  units = "in",
  dpi = 300,
  limitsize = FALSE
)

cat("Agac basariyla kaydedildi.\n")

