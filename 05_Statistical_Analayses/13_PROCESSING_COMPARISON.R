# 13_PROCESSING_COMPARISON_V4.R
local_dir <- file.path(Sys.getenv("USERPROFILE"), "OneDrive", "Belgeler", "PhD")
project_dir <- Sys.getenv("PHD_PROJECT_DIR", unset = "")
if (!nzchar(project_dir)) {
  project_dir <- if (nzchar(Sys.getenv("USERPROFILE")) && dir.exists(local_dir)) local_dir else getwd()
}
setwd(project_dir)
input_file <- "ALL_SAMPLES.tsv"
out_root <- file.path("R_ANALYSIS", "13_PROCESSING_COMPARISON")
for (pkg in c("dplyr", "tidyr", "ggplot2")) {
  if (!requireNamespace(pkg, quietly=TRUE)) stop("Please install package: ", pkg)
}
library(dplyr); library(tidyr); library(ggplot2)
if (!file.exists(input_file)) stop("Input not found: ", input_file)
raw <- read.delim(input_file, sep="\t", stringsAsFactors=FALSE, check.names=FALSE)
needed <- c("sample", "sample_type", "database", "processing", "read", "taxonomic_rank", "species", "genus", "abundance")
if (!all(needed %in% names(raw))) stop("Missing columns: ", paste(setdiff(needed, names(raw)), collapse=", "))
dbs <- c("ENA", "ITS2", "Sanger")
sample_types <- c("Air", "Pollen", "Honey")
processing_levels <- c("Merged", "R1", "R2")
comparisons <- list(Merged_vs_R1=c("Merged","R1"), Merged_vs_R2=c("Merged","R2"), R1_vs_R2=c("R1","R2"))
processing_colors <- c(Merged="#D64545", R1="#1F3A5F", R2="#4C9BE8")
comparison_colors <- c("Merged vs R1"="#D64545", "Merged vs R2"="#1F3A5F", "R1 vs R2"="#4C9BE8")
raw <- raw %>% filter(sample_type %in% sample_types, database %in% dbs) %>%
  mutate(processing_layer=case_when(processing=="merged" & read=="merged" ~ "Merged",
                                    processing=="demux" & read=="R1" ~ "R1",
                                    processing=="demux" & read=="R2" ~ "R2",
                                    TRUE ~ NA_character_)) %>%
  filter(!is.na(processing_layer))
raw$database <- factor(raw$database, levels=dbs)
raw$sample_type <- factor(raw$sample_type, levels=sample_types)
raw$processing_layer <- factor(raw$processing_layer, levels=processing_levels)
raw$abundance <- suppressWarnings(as.numeric(raw$abundance))
if (anyNA(raw$abundance) || any(raw$abundance < 0)) stop("Invalid abundance in input")
if (!nrow(raw)) stop("No biological records for processing comparison")

write_csv <- function(x, outdir, name) write.csv(as.data.frame(x), file.path(outdir,name), row.names=FALSE, na="")
stat_summary <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(c(n=0,mean=NA,median=NA,sd=NA,min=NA,max=NA))
  c(n=length(x),mean=mean(x),median=median(x),sd=if(length(x)>1)sd(x) else NA_real_,min=min(x),max=max(x))
}
jaccard_sets <- function(x,y) {
  x <- unique(x); y <- unique(y)
  n <- length(union(x,y))
  if (!n) return(NA_real_)
  length(intersect(x,y))/n
}

run_level <- function(level) {
  outdir <- file.path(out_root, toupper(level))
  dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
  taxcol <- if(level=="species") "species" else "genus"
  if(level=="species") {
    dat <- raw %>% filter(tolower(taxonomic_rank)=="species")
  } else {
    dat <- raw %>% filter(tolower(taxonomic_rank) %in% c("species","genus"))
  }
  dat <- dat %>% mutate(taxon=trimws(as.character(.data[[taxcol]]))) %>%
    filter(!is.na(taxon),nzchar(taxon),abundance>0)
  if (!nrow(dat)) stop("No accepted ",level," records")
  # QC records match V3 definitions: only layers with detected taxon records.
  qc_samples <- dat %>% distinct(database,processing_layer,sample,sample_type) %>%
    count(database,processing_layer,name="n_samples")
  qc_rows <- dat %>% count(database,processing_layer,name="n_assignment_rows")
  write_csv(qc_samples,outdir,"01_PROCESSING_sample_QC.csv")
  write_csv(qc_rows,outdir,"02_PROCESSING_row_QC.csv")
  taxa <- dat %>% group_by(database,sample,sample_type,processing_layer,taxon) %>%
    summarise(abundance=sum(abundance),.groups="drop")
  recovery <- taxa %>% group_by(database,sample,sample_type,processing_layer) %>%
    summarise(n_taxa=n_distinct(taxon),total_abundance=sum(abundance),.groups="drop")
  names(recovery)[names(recovery)=="n_taxa"] <- paste0("n_",if(level=="species") "species" else "genera")
  metric <- paste0("n_",if(level=="species") "species" else "genera")
  write_csv(recovery,outdir,"03_recovery_per_sample.csv")
  recovery_summary <- recovery %>% group_by(database,processing_layer) %>%
    summarise(n_samples=n(),mean_taxa=mean(.data[[metric]]),median_taxa=median(.data[[metric]]),
              sd_taxa=sd(.data[[metric]]),min_taxa=min(.data[[metric]]),max_taxa=max(.data[[metric]]),.groups="drop")
  write_csv(recovery_summary,outdir,"04_recovery_summary.csv")
  global_counts <- taxa %>% group_by(database,processing_layer) %>%
    summarise(n_unique_taxa=n_distinct(taxon),.groups="drop")
  write_csv(global_counts,outdir,"05_GLOBAL_unique_taxa_counts.csv")
  global_list <- list(); sample_list <- list()
  for(db in dbs) {
    db_taxa <- taxa %>% filter(database==db)
    for(comp in names(comparisons)) {
      p <- comparisons[[comp]]
      a <- unique(db_taxa$taxon[db_taxa$processing_layer==p[1]])
      b <- unique(db_taxa$taxon[db_taxa$processing_layer==p[2]])
      global_list[[length(global_list)+1L]] <- data.frame(database=db,comparison=comp,
        processing_1=p[1],processing_2=p[2],n_processing_1=length(a),n_processing_2=length(b),
        n_shared=length(intersect(a,b)),n_union=length(union(a,b)),Jaccard=jaccard_sets(a,b))
    }
    db_samples <- db_taxa %>% distinct(sample,sample_type)
    for(i in seq_len(nrow(db_samples))) {
      ss <- db_samples$sample[i]; st <- as.character(db_samples$sample_type[i])
      tmp <- db_taxa %>% filter(sample==ss)
      layers <- as.character(unique(tmp$processing_layer))
      for(comp in names(comparisons)) {
        p <- comparisons[[comp]]
        if (!all(p %in% layers)) next
        a <- unique(tmp$taxon[tmp$processing_layer==p[1]])
        b <- unique(tmp$taxon[tmp$processing_layer==p[2]])
        sample_list[[length(sample_list)+1L]] <- data.frame(database=db,sample=ss,
          sample_type=st,comparison=comp,processing_1=p[1],processing_2=p[2],
          n_processing_1=length(a),n_processing_2=length(b),
          n_shared=length(intersect(a,b)),n_union=length(union(a,b)),Jaccard=jaccard_sets(a,b))
      }
    }
  }
  global_jaccard <- bind_rows(global_list)
  sample_jaccard <- bind_rows(sample_list)
  write_csv(global_jaccard,outdir,"06_GLOBAL_processing_Jaccard.csv")
  write_csv(sample_jaccard,outdir,"07_PER_SAMPLE_processing_Jaccard.csv")
  if (!nrow(sample_jaccard)) stop("No sample pairs found for ",level)
  jaccard_summary <- sample_jaccard %>% group_by(database,comparison) %>%
    summarise(n_samples=n(),mean_Jaccard=mean(Jaccard),median_Jaccard=median(Jaccard),
      sd_Jaccard=sd(Jaccard),min_Jaccard=min(Jaccard),max_Jaccard=max(Jaccard),.groups="drop")
  write_csv(jaccard_summary,outdir,"08_PER_SAMPLE_Jaccard_summary.csv")
  by_type <- sample_jaccard %>% group_by(database,comparison,sample_type) %>%
    summarise(n_samples=n(),mean_Jaccard=mean(Jaccard),median_Jaccard=median(Jaccard),
              sd_Jaccard=sd(Jaccard),.groups="drop")
  write_csv(by_type,outdir,"09_PER_SAMPLE_Jaccard_by_sample_type.csv")
  # V3 Wilcoxon paired within biological sample, BH separately within database.
  tests <- list()
  for(db in dbs) {
    wide <- recovery %>% filter(database==db) %>%
      select(sample,processing_layer,all_of(metric)) %>%
      pivot_wider(names_from=processing_layer,values_from=all_of(metric))
    for(p in processing_levels) if(!p %in% names(wide)) wide[[p]] <- NA_real_
    for(comp in names(comparisons)) {
      p <- comparisons[[comp]]
      a <- wide[[p[1]]]; b <- wide[[p[2]]]
      ok <- !is.na(a) & !is.na(b)
      n <- sum(ok)
      pv <- if(n>=2) tryCatch(suppressWarnings(wilcox.test(a[ok],b[ok],paired=TRUE,exact=FALSE)$p.value),error=function(e) NA_real_) else NA_real_
      tests[[length(tests)+1L]] <- data.frame(database=db,comparison=comp,
        processing_1=p[1],processing_2=p[2],n_pairs=n,
        median_1=if(n) median(a[ok]) else NA_real_,median_2=if(n) median(b[ok]) else NA_real_,p_value=pv)
    }
  }
  wilcox_results <- bind_rows(tests) %>% group_by(database) %>%
    mutate(p_BH=p.adjust(p_value,method="BH")) %>% ungroup()
  write_csv(wilcox_results,outdir,"10_recovery_paired_Wilcoxon.csv")
  # Figures reproduce V3 layout and color choices.
  p_recovery <- ggplot(recovery,aes(x=processing_layer,y=.data[[metric]],fill=processing_layer)) +
    geom_boxplot(width=.6,outlier.shape=NA) + geom_jitter(width=.12,alpha=.45,size=1.3) +
    facet_wrap(~database,nrow=1,scales="free_y") + scale_fill_manual(values=processing_colors) +
    labs(x=NULL,y=paste("Number of",if(level=="species") "species" else "genera","per sample"),
      title=paste(if(level=="species") "Species" else "Genus","recovery across processing strategies"),
      subtitle="Merged, demultiplexed R1 and demultiplexed R2 analysed separately") +
    theme_bw(base_size=11) + theme(legend.position="none",panel.grid.minor=element_blank(),strip.text=element_text(face="bold"))
  ggsave(file.path(outdir,"11_recovery_processing_comparison.pdf"),p_recovery,width=9,height=5.5)
  sample_jaccard$comparison_label <- factor(gsub("_vs_"," vs ",sample_jaccard$comparison),
    levels=c("Merged vs R1","Merged vs R2","R1 vs R2"))
  if(anyNA(sample_jaccard$comparison_label)) stop("Unexpected comparison label")
  p_jaccard <- ggplot(sample_jaccard,aes(x=comparison_label,y=Jaccard,
                         fill=if(level=="genus") comparison_label else NULL)) +
    geom_violin(trim=FALSE,alpha=if(level=="genus") .45 else .35,
                fill=if(level=="species") "#4C9BE8" else NULL) +
    geom_boxplot(width=.18,outlier.shape=NA,fill="white") +
    geom_jitter(width=.10,alpha=.35,size=1) + facet_wrap(~database,nrow=1) +
    coord_cartesian(ylim=c(0,1)) +
    labs(x=NULL,y="Jaccard similarity",title=paste("Per-sample",level,"concordance among processing strategies")) +
    theme_bw(base_size=11) + theme(legend.position="none",panel.grid.minor=element_blank(),
      strip.text=element_text(face="bold"),axis.text.x=element_text(angle=25,hjust=1))
  if(level=="genus") p_jaccard <- p_jaccard + scale_fill_manual(values=comparison_colors,drop=FALSE)
  ggsave(file.path(outdir,"12_processing_Jaccard.pdf"),p_jaccard,width=10,height=5.5)
  p_global <- ggplot(global_counts,aes(x=processing_layer,y=n_unique_taxa,fill=processing_layer)) +
    geom_col(width=.65) + geom_text(aes(label=n_unique_taxa),vjust=-.3,size=3.5) +
    facet_wrap(~database,nrow=1,scales="free_y") + scale_fill_manual(values=processing_colors) +
    labs(x=NULL,y=paste("Unique",if(level=="species") "species" else "genera"),
      title=paste("Total",level,"recovery by processing strategy")) +
    theme_bw(base_size=11) + theme(legend.position="none",panel.grid.minor=element_blank(),strip.text=element_text(face="bold")) +
    scale_y_continuous(expand=expansion(mult=c(0,.12)))
  ggsave(file.path(outdir,"13_GLOBAL_recovery.pdf"),p_global,width=8.5,height=5.5)
  availability <- sample_jaccard %>% count(database,comparison,name="n_comparable_samples")
  write_csv(availability,outdir,"14_PROCESSING_comparison_availability_QC.csv")
  if(any(sample_jaccard$Jaccard<0 | sample_jaccard$Jaccard>1,na.rm=TRUE) ||
     any(abs(sample_jaccard$Jaccard-sample_jaccard$n_shared/sample_jaccard$n_union)>1e-12,na.rm=TRUE))
    stop("Jaccard QC failed")
  writeLines(c(paste("Processing comparison V4 |",level),
    "Based on original SPECIES_V3 and GENUS_V3 scripts.",
    "Only merged/merged, demux/R1, demux/R2; never sum across processing layers.",
    "Species: taxonomic_rank == species; Genus: ranks species and genus collapsed by genus.",
    "Only detected taxon-positive sample-layers are included, as in V3.",
    "Paired Wilcoxon, exact=FALSE, BH by database.",
    "V4 may differ from V3 because input taxonomy was harmonized.",capture.output(sessionInfo())),
    file.path(outdir,"RUN_INFO.txt"))
  cat("\n",toupper(level)," complete: ",normalizePath(outdir),"\n",sep="")
  print(qc_samples);print(wilcox_results)
}
run_level("species")
run_level("genus")
