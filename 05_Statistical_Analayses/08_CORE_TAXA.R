# 08_CORE_TAXA

# Set PHD_PROJECT_DIR to override the default project location.
local_dir <- file.path(Sys.getenv("USERPROFILE"), "OneDrive", "Belgeler", "PhD")
project_dir <- Sys.getenv("PHD_PROJECT_DIR", unset = "")
if (!nzchar(project_dir)) {
  project_dir <- if (nzchar(Sys.getenv("USERPROFILE")) && dir.exists(local_dir)) local_dir else getwd()
}
input_file <- file.path(project_dir,"ALL_SAMPLES.tsv")
indval_dir <- file.path(project_dir,"R_ANALYSIS","07_INDVAL")
out_dir <- file.path(project_dir,"R_ANALYSIS","08_CORE_TAXA")
threshold <- 0.80
thresholds <- c(0.50,0.70,0.80,0.90)
dbs <- c("ENA","ITS2","Sanger")
groups <- c("Air","Pollen","Honey")
sample_colors <- c(Air="#4C9BE8",Pollen="#E78AC3",Honey="#F2A93B")

pkgs <- c("dplyr","tidyr","ggplot2","readr","scales")
missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop("Install missing packages: ",paste(missing,collapse=", "))
suppressPackageStartupMessages({library(dplyr);library(tidyr);library(ggplot2)})
if(!file.exists(input_file)) stop("V4 input not found: ",input_file)
raw <- readr::read_tsv(input_file,show_col_types=FALSE,progress=FALSE)
needed <- c("sample","sample_type","database","processing","read","taxonomic_rank","species","genus","abundance")
if(length(setdiff(needed,names(raw)))) stop("Missing columns: ",paste(setdiff(needed,names(raw)),collapse=", "))
raw <- raw %>% mutate(across(all_of(setdiff(needed,"abundance")),as.character),
                      abundance=suppressWarnings(as.numeric(abundance))) %>%
  filter(processing=="merged",read=="merged",database %in% dbs,
         sample_type %in% groups,!is.na(sample),nzchar(trimws(sample)),
         is.finite(abundance),abundance>0)
if(!nrow(raw)) stop("No merged/merged data found")
manifest <- raw %>% distinct(database,sample,sample_type)
if(anyDuplicated(manifest[c("database","sample")])) stop("Conflicting sample type labels")
valid_taxon <- function(x) !is.na(x) & nzchar(trimws(x)) &
  !(tolower(trimws(x)) %in% c("na","unknown","unassigned","unclassified","unidentified","none","null"))
write_csv <- function(x,filename) readr::write_csv(x,filename,na="")

for(level in c("SPECIES","GENUS")) {
  csv_dir <- file.path(out_dir,level,"CSV")
  pdf_dir <- file.path(out_dir,level,"FIGURES_PDF")
  dir.create(csv_dir,recursive=TRUE,showWarnings=FALSE)
  dir.create(pdf_dir,recursive=TRUE,showWarnings=FALSE)
  if(level=="SPECIES") {
    z <- raw %>% filter(taxonomic_rank=="species") %>% mutate(taxon=trimws(species))
  } else {
    z <- raw %>% filter(taxonomic_rank %in% c("species","genus")) %>% mutate(taxon=trimws(genus))
  }
  z <- z %>% filter(valid_taxon(taxon)) %>%
    group_by(database,sample,sample_type,taxon) %>%
    summarise(abundance=sum(abundance),.groups="drop")
  if(!nrow(z)) stop("No taxa at level ",level)
  # All samples in the merged dataset are retained as prevalence denominators.
  # Missing rank-resolved assignments are represented as zero for every taxon.
  sample_db <- manifest
  taxa_db <- z %>% distinct(database,taxon)
  rel <- z %>% group_by(database,sample) %>%
    mutate(relative_abundance=abundance/sum(abundance)) %>% ungroup()
  complete <- sample_db %>% inner_join(taxa_db,by="database") %>%
    left_join(rel,by=c("database","sample","sample_type","taxon")) %>%
    mutate(abundance=replace_na(abundance,0),
           relative_abundance=replace_na(relative_abundance,0))
  stats <- complete %>% group_by(database,sample_type,taxon) %>%
    summarise(n_samples=n(),n_present=sum(abundance>0),
              prevalence=n_present/n_samples,
              mean_relative_abundance=mean(relative_abundance),
              median_relative_abundance=median(relative_abundance),
              mean_relative_abundance_when_present=if(n_present>0)
                mean(relative_abundance[relative_abundance>0]) else 0,
              .groups="drop")
  core80 <- stats %>% mutate(core_80=prevalence>=threshold) %>% filter(core_80) %>%
    arrange(database,sample_type,desc(prevalence),desc(mean_relative_abundance))
  core_counts <- stats %>% group_by(database,sample_type) %>%
    summarise(n_core_taxa=sum(prevalence>=threshold),.groups="drop")
  sensitivity <- tidyr::crossing(stats,tibble(prevalence_threshold=thresholds)) %>%
    group_by(database,sample_type,prevalence_threshold) %>%
    summarise(n_core_taxa=sum(prevalence>=prevalence_threshold),.groups="drop")
  membership <- stats %>% mutate(is_core=prevalence>=threshold) %>%
    select(database,taxon,sample_type,is_core) %>%
    pivot_wider(names_from=sample_type,values_from=is_core,values_fill=FALSE) %>%
    mutate(core_region=case_when(
      Air & Pollen & Honey ~ "Air+Pollen+Honey",
      Air & Pollen & !Honey ~ "Air+Pollen",
      Air & !Pollen & Honey ~ "Air+Honey",
      !Air & Pollen & Honey ~ "Pollen+Honey",
      Air & !Pollen & !Honey ~ "Air only",
      !Air & Pollen & !Honey ~ "Pollen only",
      !Air & !Pollen & Honey ~ "Honey only",
      TRUE ~ "Not core"))
  region_counts <- membership %>% filter(core_region!="Not core") %>%
    count(database,core_region,name="n_taxa")
  universal <- membership %>% filter(core_region=="Air+Pollen+Honey") %>%
    arrange(database,taxon)
  qc <- stats %>% group_by(database,sample_type) %>%
    summarise(n_samples=first(n_samples),n_taxa_evaluated=n(),
              n_core_80=sum(prevalence>=threshold),
              prevalence_min=min(prevalence),prevalence_max=max(prevalence),
              .groups="drop")
  coverage <- manifest %>% left_join(z %>% distinct(database,sample) %>%
                                      mutate(has_rank_assignment=TRUE),
                                    by=c("database","sample")) %>%
    mutate(has_rank_assignment=replace_na(has_rank_assignment,FALSE))
  write_csv(stats,file.path(csv_dir,"01_taxa_prevalence_and_abundance.csv"))
  write_csv(core80,file.path(csv_dir,"02_CORE_taxa_prevalence80.csv"))
  write_csv(core_counts,file.path(csv_dir,"03_CORE_taxa_counts.csv"))
  write_csv(sensitivity,file.path(csv_dir,"04_CORE_threshold_sensitivity.csv"))
  write_csv(membership,file.path(csv_dir,"05_CORE_membership_across_sampletypes.csv"))
  write_csv(region_counts,file.path(csv_dir,"06_CORE_region_counts.csv"))
  write_csv(universal,file.path(csv_dir,"07_CORE_all_three_sampletypes.csv"))
  write_csv(qc,file.path(csv_dir,"11_CORE_QC.csv"))
  write_csv(coverage,file.path(csv_dir,"12_CORE_sample_coverage_QC.csv"))

  # Original figure: top 20 taxa per database, ordered by max prevalence and max mean RA.
  top_taxa <- stats %>% group_by(database,taxon) %>%
    summarise(core_any=any(prevalence>=threshold),
              max_prevalence=max(prevalence),max_mean_RA=max(mean_relative_abundance),
              .groups="drop") %>% filter(core_any) %>%
    group_by(database) %>% arrange(desc(max_prevalence),desc(max_mean_RA),taxon,.by_group=TRUE) %>%
    slice_head(n=20) %>% ungroup()
  plot_heat <- stats %>% inner_join(top_taxa %>% select(database,taxon),by=c("database","taxon")) %>%
    mutate(sample_type=factor(sample_type,levels=groups),
           database=factor(database,levels=dbs),
           taxon_plot=paste(taxon,database,sep="___"))
  if(nrow(plot_heat)) {
    taxon_order <- plot_heat %>% group_by(taxon_plot) %>%
      summarise(order_value=mean(prevalence),.groups="drop") %>%
      arrange(order_value) %>% pull(taxon_plot)
    plot_heat$taxon_plot <- factor(plot_heat$taxon_plot,levels=taxon_order)
    p_heat <- ggplot(plot_heat,aes(x=sample_type,y=taxon_plot,fill=prevalence)) +
      geom_tile(color="white",linewidth=0.3) +
      geom_text(aes(label=paste0(round(prevalence*100),"%")),size=2.8) +
      facet_wrap(~database,scales="free_y") +
      scale_fill_gradient(low="white",high="grey30",limits=c(0,1),
                          labels=scales::percent_format(accuracy=1)) +
      scale_y_discrete(labels=function(x) sub("___.*$","",x)) +
      labs(x=NULL,y=NULL,fill="Prevalence",
           title=paste("Prevalence of core plant",tolower(level)),
           subtitle="Core threshold: prevalence >=80% within sample type") +
      theme_classic(base_size=11) +
      theme(axis.text.y=element_text(face="italic",size=8),
            axis.text.x=element_text(face="bold"),
            strip.text=element_text(face="bold"),
            plot.title=element_text(face="bold"),legend.position="right")
    ggsave(file.path(pdf_dir,"08_CORE_taxa_prevalence_heatmap.pdf"),p_heat,width=12,height=10)
  }
  core_counts <- core_counts %>% mutate(sample_type=factor(sample_type,levels=groups),
                                         database=factor(database,levels=dbs))
  p_counts <- ggplot(core_counts,aes(x=sample_type,y=n_core_taxa,fill=sample_type)) +
    geom_col(width=0.7) + geom_text(aes(label=n_core_taxa),vjust=-0.4,size=3.5) +
    facet_wrap(~database,nrow=1) +
    scale_fill_manual(values=sample_colors,guide="none") +
    scale_y_continuous(expand=expansion(mult=c(0,0.12))) +
    labs(x=NULL,y=paste("Number of core",tolower(level)),
         title=paste("Core plant",tolower(level),"by sample type"),
         subtitle="Core threshold: prevalence >=80%") +
    theme_classic(base_size=12) +
    theme(axis.text.x=element_text(face="bold"),
          strip.text=element_text(face="bold"),plot.title=element_text(face="bold"))
  ggsave(file.path(pdf_dir,"09_CORE_taxa_counts.pdf"),p_counts,width=10,height=5)

  # IndVal overlap is retained as an OPTIONAL cross-analysis output.
  # Read new pipeline CSV first, then legacy TSV. No statistical re-estimation.
  indval_candidates <- c(
    file.path(indval_dir,level,"CSV","02_IndVal_SIGNIFICANT_single_group.csv"),
    file.path(indval_dir,level,"CSV","02_IndVal_SIGNIFICANT_single_group_taxa.csv"),
    file.path(indval_dir,level,"CSV","02_IndVal_SIGNIFICANT_single_group_species.csv"),
    file.path(indval_dir,level,"02_IndVal_SIGNIFICANT_single_group_species.tsv"))
  indval_file <- indval_candidates[file.exists(indval_candidates)]
  overlap <- tibble(database=character(),taxon=character(),sample_type=character(),
                    associated_group=character(),indicator_value=double(),
                    p.value=double(),q_BH=double(),core_indicator_agreement=logical())
  if(length(indval_file)) {
    indval <- if(grepl("\\.tsv$",indval_file[1],ignore.case=TRUE))
      readr::read_tsv(indval_file[1],show_col_types=FALSE) else
      readr::read_csv(indval_file[1],show_col_types=FALSE)
    if(!"taxon" %in% names(indval)) {
      old_taxon <- if(level=="SPECIES") "species" else "genus"
      if(old_taxon %in% names(indval)) names(indval)[names(indval)==old_taxon] <- "taxon"
    }
    cols <- c("database","taxon","associated_group","indicator_value","p.value","q_BH")
    if(all(cols %in% names(indval))) {
      overlap <- core80 %>% inner_join(indval %>% select(all_of(cols)),by=c("database","taxon")) %>%
        mutate(core_indicator_agreement=as.character(sample_type)==associated_group) %>%
        arrange(database,sample_type,desc(indicator_value))
    } else warning("IndVal overlap skipped: unexpected columns in ",indval_file[1])
  } else warning(level,": IndVal significant single-group CSV/TSV not found; overlap saved empty")
  write_csv(overlap,file.path(csv_dir,"10_CORE_IndVal_overlap.csv"))
  writeLines(c("08_CORE_TAXA standalone pipeline",paste("Run:",Sys.time()),
               paste("Level:",level),"Only processing=merged, read=merged",
               "Species: species rank only; Genus: species+genus collapsed by genus",
               "Prevalence denominator: all merged samples in each database and sample type",
               "Core: >=80%; sensitivity 50/70/80/90%; original heatmap and counts plots",
               paste("IndVal overlap source:",if(length(indval_file)) indval_file[1] else "not found"),
               capture.output(sessionInfo())),file.path(out_dir,level,"RUN_INFO.txt"))
  cat("\n",level," CORE TAXA completed\n",sep="")
  print(core_counts)
}
