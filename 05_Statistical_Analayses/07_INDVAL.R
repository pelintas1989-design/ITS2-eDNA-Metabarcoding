# 07_INDVAL


# 0 USER SETTINGS ----------------------------------------------------------
project_dir <- Sys.getenv("PHD_PROJECT_DIR", unset = "")
if (!nzchar(project_dir)) {
  local_dir <- file.path(Sys.getenv("USERPROFILE"), "OneDrive", "Belgeler", "PhD")
  project_dir <- if (dir.exists(local_dir)) local_dir else getwd()
}
input_file <- file.path(project_dir, "ALL_SMAPLES.tsv")
metadata_file <- file.path(project_dir, "metadata.xlsx")
out_dir <- file.path(project_dir, "R_ANALYSIS", "07_INDVAL")
seed <- 123L
nperm <- 9999L
n_top <- 10L
alpha <- 0.05
# Do not silently replace date-restricted permutation with unrestricted.
# If dates have no between-group exchangeability, mark p-values not interpretable.

packages <- c("dplyr", "tidyr", "readr", "readxl", "ggplot2", "indicspecies", "vegan")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) stop("Install missing packages: ", paste(missing, collapse=", "))
suppressPackageStartupMessages({library(dplyr);library(tidyr);library(ggplot2)})
if(!file.exists(input_file) || !file.exists(metadata_file))
  stop("Input files not found. Edit project_dir / input_file / metadata_file.")
set.seed(seed)
dbs <- c("ENA","ITS2","Sanger")
groups <- c("Air","Pollen","Honey")
sample_colors <- c(Air="#4C9BE8",Pollen="#E78AC3",Honey="#F2A93B")
valid_taxon <- function(x) !is.na(x) & nzchar(trimws(x)) &
  !(tolower(trimws(x)) %in% c("na","unknown","unassigned","unclassified","unidentified","none","null"))
save_csv <- function(x,path) readr::write_csv(x,path,na="")

# Compatibility fix for indicspecies::multipatt() and permute 0.9-10:
# multipatt(control=how(blocks=...)) may fail inside update.how().
# Official multipatt API supports control=NULL + explicit permutation matrix.
# Each permutation shuffles rows ONLY WITHIN THE SAME SAMPLING DATE.
# No unrestricted fallback; no dependence on permute::how().
make_date_permutations <- function(date, nperm, seed) {
  date <- as.character(date)
  n <- length(date)
  if(n < 2L || anyNA(date)) stop("Invalid sampling-date vector")
  blocks <- split(seq_len(n), date)
  set.seed(seed)
  pm <- matrix(rep(seq_len(n), times=nperm), nrow=nperm, byrow=TRUE)
  for (idx in blocks) {
    if(length(idx)>1L) {
      # Sample permutations independently within each block, per iteration.
      for (j in seq_len(nperm)) pm[j,idx] <- sample(idx,length(idx),replace=FALSE)
    }
  }
  storage.mode(pm) <- "integer"
  if(!all(matrix(date[pm],nrow=nperm,ncol=n)==
          matrix(rep(date,each=nperm),nrow=nperm,ncol=n)))
    stop("Date-block permutation validation FAILED")
  pm
}
if(!("permutations" %in% names(formals(indicspecies::multipatt))))
  stop("Installed indicspecies::multipatt does not support the 'permutations' argument. Update indicspecies.")


# 1 READ AND CHECK METADATA ------------------------------------------------
mr <- readxl::read_excel(metadata_file)
col_by_name <- function(pattern) {
  ix <- grep(pattern, names(mr), ignore.case=TRUE)
  if(length(ix)!=1L) stop("Metadata column missing/ambiguous: ",pattern,
                          "; found: ",paste(names(mr),collapse=", "))
  ix
}
meta <- tibble(
  sample=trimws(as.character(mr[[col_by_name("^sample$")]])),
  sample_type=trimws(as.character(mr[[col_by_name("^sample[ _.-]*type$")]])),
  date=as.Date(mr[[col_by_name("^date$")]])
)
if(anyNA(meta$sample) || anyDuplicated(meta$sample) ||
   anyNA(meta$date) || any(!meta$sample_type %in% groups))
  stop("Metadata has missing/duplicate samples, invalid types or missing dates")
raw <- readr::read_tsv(input_file,show_col_types=FALSE,progress=FALSE)
needed <- c("sample","sample_type","database","processing","read",
            "taxonomic_rank","species","genus","abundance")
if(length(setdiff(needed,names(raw)))) stop("Missing V4 columns: ",paste(setdiff(needed,names(raw)),collapse=", "))
raw <- raw %>% mutate(across(all_of(setdiff(needed,"abundance")),as.character),
                      abundance=suppressWarnings(as.numeric(abundance))) %>%
  filter(processing=="merged",read=="merged",database %in% dbs,
         sample_type %in% groups, !is.na(sample),nzchar(trimws(sample)),
         is.finite(abundance),abundance>0)
if(!nrow(raw)) stop("No merged/merged positive-abundance records")
manifest <- raw %>% distinct(database,sample,sample_type) %>%
  left_join(meta,by="sample",suffix=c("_V4","_metadata"))
if(anyNA(manifest$date) || any(manifest$sample_type_V4!=manifest$sample_type_metadata))
  stop("V4 and metadata sample types/dates do not match")
if(anyDuplicated(manifest[c("database","sample")])) stop("Conflicting sample types per database/sample")

# 2 BUILD RANK-SPECIFIC DATA ----------------------------------------------
rank_data <- function(level) {
  z <- if(level=="SPECIES") raw %>% filter(taxonomic_rank=="species") %>%
    mutate(taxon=trimws(species)) else
    raw %>% filter(taxonomic_rank %in% c("species","genus")) %>%
    mutate(taxon=trimws(genus))
  z %>% filter(valid_taxon(taxon)) %>%
    group_by(database,sample,sample_type,taxon) %>%
    summarise(abundance=sum(abundance),.groups="drop")
}

# 3 SINGLE ANALYSIS FOR EACH RANK AND DATABASE -----------------------------
for(level in c("SPECIES","GENUS")) {
  csv_dir <- file.path(out_dir,level,"CSV")
  pdf_dir <- file.path(out_dir,level,"FIGURES_PDF")
  dir.create(csv_dir,recursive=TRUE,showWarnings=FALSE)
  dir.create(pdf_dir,recursive=TRUE,showWarnings=FALSE)
  z <- rank_data(level)
  all_list <- list(); summary_list <- list(); coverage_list <- list()
  qc_list <- list(); simper_list <- list()
  for(db in dbs) {
    x <- z %>% filter(database==db)
    expected <- manifest %>% filter(database==db)
    available <- unique(x$sample)
    coverage_list[[db]] <- expected %>%
      transmute(database, sample, sample_type=sample_type_V4,date,
                has_rank_assignment=sample %in% available)
    if(!nrow(x)) {warning(level," ",db,": no rank-resolved assignments");next}
    wide <- x %>% select(sample,taxon,abundance) %>%
      pivot_wider(names_from=taxon,values_from=abundance,values_fill=0) %>%
      arrange(sample)
    mat <- as.matrix(wide[,setdiff(names(wide),"sample"),drop=FALSE])
    storage.mode(mat) <- "numeric"
    rownames(mat) <- wide$sample
    if(any(!is.finite(mat)) || any(rowSums(mat)<=0)) stop("Invalid abundance matrix: ",level," ",db)
    relative_mat <- sweep(mat,1,rowSums(mat),"/")
    md <- expected[match(rownames(mat),expected$sample),,drop=FALSE]
    stopifnot(!anyNA(md$sample),identical(as.character(md$sample),rownames(mat)))
    md$sample_type <- factor(md$sample_type_V4,levels=groups)
    md$date <- factor(md$date)
    if(any(table(md$sample_type)<2)) {
      warning(level," ",db,": at least one group has <2 samples; skipped")
      next
    }
    by_date <- md %>% count(date,sample_type,name="n") %>%
      group_by(date) %>% summarise(n_groups=sum(n>0),.groups="drop")
    n_mixed <- sum(by_date$n_groups>=2)
    # A block with a single sample type contributes no label permutations.
    permutation_interpretable <- n_mixed>0
    qc_list[[db]] <- tibble(database=db,n_samples=nrow(mat),n_taxa=ncol(mat),
      n_dates=n_distinct(md$date),n_mixed_dates=n_mixed,
      within_date_test_interpretable=permutation_interpretable,
      min_relative_sum=min(rowSums(relative_mat)),
      max_relative_sum=max(rowSums(relative_mat)))
    # Explicit date-constrained permutations: compatible with permute 0.9-10.
    # The matrix is passed via the documented indicspecies API.
    perm_matrix <- make_date_permutations(md$date,nperm,seed)
    n_unique_permutations <- nrow(unique(perm_matrix))
    qc_list[[db]] <- qc_list[[db]] %>% mutate(
      requested_permutations=nperm,
      unique_sampled_permutations=n_unique_permutations,
      permutation_implementation="explicit_within_date_matrix",
      pvalue_resolution=1/(nperm+1))
    if(n_unique_permutations < 100L && permutation_interpretable)
      warning(level," ",db,": only ",n_unique_permutations,
              " unique sampled permutations; interpret p-values cautiously")
    set.seed(seed)
    fit <- indicspecies::multipatt(
      relative_mat,md$sample_type,
      func="IndVal.g",duleg=FALSE,
      control=NULL,permutations=perm_matrix
    )
    sign_tab <- as.data.frame(fit$sign)
    sign_tab$taxon <- rownames(sign_tab)
    rownames(sign_tab) <- NULL
    membership_cols <- paste0("s.",groups)
    if(!all(membership_cols %in% names(sign_tab)))
      stop("Missing membership columns in indicspecies result: ",db)
    membership <- as.matrix(sign_tab[,membership_cols,drop=FALSE])
    storage.mode(membership) <- "numeric"
    sign_tab$associated_group <- apply(membership,1,function(v)
      paste(groups[which(v==1)],collapse="+"))
    sign_tab$n_associated_groups <- rowSums(membership==1)
    sign_tab$indicator_value <- sign_tab$stat
    # No exchangeable group labels -> permutation p-values must not be interpreted.
    if(!permutation_interpretable) {
      sign_tab$p.value <- NA_real_
      warning(level," ",db,": no mixed-date strata; IndVal p-values suppressed")
    }
    sign_tab$q_BH <- p.adjust(sign_tab$p.value,method="BH")
    sign_tab$significant_raw <- !is.na(sign_tab$p.value) & sign_tab$p.value<alpha
    sign_tab$significant_BH <- !is.na(sign_tab$q_BH) & sign_tab$q_BH<alpha
    sign_tab$database <- db
    sign_tab$permutation_scheme <- "within_date"
    # Descriptives: zeros included for absent taxa within each group.
    descriptive <- bind_rows(lapply(groups,function(g) {
      v <- relative_mat[md$sample_type==g,,drop=FALSE]
      tibble(taxon=colnames(v),sample_type=g,
             mean_relative_abundance=colMeans(v),prevalence=colMeans(v>0))
    }))
    mean_wide <- descriptive %>% select(taxon,sample_type,mean_relative_abundance) %>%
      pivot_wider(names_from=sample_type,values_from=mean_relative_abundance,names_prefix="mean_RA_")
    prev_wide <- descriptive %>% select(taxon,sample_type,prevalence) %>%
      pivot_wider(names_from=sample_type,values_from=prevalence,names_prefix="prevalence_")
    sign_tab <- sign_tab %>% left_join(mean_wide,by="taxon") %>%
      left_join(prev_wide,by="taxon") %>%
      arrange(q_BH,desc(indicator_value),taxon)
    all_list[[db]] <- sign_tab
    summary_list[[db]] <- tibble(database=db,n_taxa_tested=nrow(sign_tab),
      n_raw_significant=sum(sign_tab$significant_raw),
      n_BH_significant=sum(sign_tab$significant_BH),
      n_single_BH_significant=sum(sign_tab$significant_BH & sign_tab$n_associated_groups==1),
      n_combination_BH_significant=sum(sign_tab$significant_BH & sign_tab$n_associated_groups>1),
      permutation_interpretable=permutation_interpretable)
    # Standalone SIMPER overlap: same Bray-Curtis/relative-abundance
    # definition as 06_SIMPER, no external file or script dependency.
    for(pair in list(c("Air","Pollen"),c("Air","Honey"),c("Pollen","Honey"))) {
      keep <- md$sample_type %in% pair
      mm <- relative_mat[keep,,drop=FALSE]
      mm <- mm[,colSums(mm)>0,drop=FALSE]
      gg <- factor(as.character(md$sample_type[keep]),levels=pair)
      if(ncol(mm)==0) next
      # SIMPER contributions (not a second significance test).
      sp <- tryCatch(vegan::simper(mm,gg,permutations=0,trace=FALSE),
                     error=function(e) {warning("SIMPER overlap: ",conditionMessage(e));NULL})
      if(is.null(sp)) next
      # vegan::simper(permutations=0) returns list components with
      # differing lengths (average has taxa, p can have length zero).
      # Never coerce the entire comparison list to data.frame.
      avg <- sp[[1]][["average"]]
      if(is.null(avg) || !length(avg)) next
      taxon_names <- names(avg)
      if(is.null(taxon_names) || !length(taxon_names)) {
        taxon_names <- colnames(mm)
      }
      if(length(taxon_names) != length(avg))
        stop("SIMPER taxon names do not match contribution vector for ",db)
      total_avg <- sum(avg,na.rm=TRUE)
      if(!is.finite(total_avg) || total_avg<=0) next
      ss <- tibble(taxon=taxon_names,average=as.numeric(avg)) %>%
        arrange(desc(average),taxon) %>% slice_head(n=n_top)
      g1mean <- colMeans(mm[gg==pair[1],,drop=FALSE])
      g2mean <- colMeans(mm[gg==pair[2],,drop=FALSE])
      ss$higher_in <- ifelse(g1mean[ss$taxon]>g2mean[ss$taxon],pair[1],
                            ifelse(g2mean[ss$taxon]>g1mean[ss$taxon],pair[2],"Equal"))
      ss$comparison <- paste(pair,collapse=" vs ")
      ss$database <- db
      ss$contribution_percent <- 100*ss$average/total_avg
      simper_list[[paste(db,pair[1],pair[2],sep="_")]] <-
        as_tibble(ss) %>% select(database,comparison,taxon,contribution_percent,higher_in)
    }
    cat("Finished ",level," / ",db,"; taxa=",ncol(mat),"; mixed dates=",n_mixed,"\n",sep="")
  }
  all <- bind_rows(all_list)
  if(!nrow(all)) stop("No IndVal results for ",level)
  single_sig <- all %>% filter(significant_BH,n_associated_groups==1) %>%
    arrange(database,associated_group,q_BH,desc(indicator_value))
  combination_sig <- all %>% filter(significant_BH,n_associated_groups>1) %>%
    arrange(database,associated_group,q_BH,desc(indicator_value))
  summary <- bind_rows(summary_list)
  coverage <- bind_rows(coverage_list)
  qc <- bind_rows(qc_list)
  save_csv(all,file.path(csv_dir,"01_IndVal_ALL.csv"))
  save_csv(single_sig,file.path(csv_dir,"02_IndVal_SIGNIFICANT_single_group.csv"))
  save_csv(combination_sig,file.path(csv_dir,"03_IndVal_SIGNIFICANT_group_combinations.csv"))
  save_csv(summary,file.path(csv_dir,"04_IndVal_summary.csv"))
  simper_top10 <- bind_rows(simper_list)
  if(nrow(simper_top10)) {
    overlap <- simper_top10 %>% inner_join(
      single_sig %>% select(database,taxon,associated_group,indicator_value,p.value,q_BH),
      by=c("database","taxon")) %>%
      mutate(direction_agreement=higher_in==associated_group) %>%
      arrange(database,comparison,desc(contribution_percent))
  } else {
    overlap <- tibble(database=character(),comparison=character(),taxon=character(),
      contribution_percent=numeric(),higher_in=character(),associated_group=character(),
      indicator_value=numeric(),p.value=numeric(),q_BH=numeric(),direction_agreement=logical())
  }
  save_csv(overlap,file.path(csv_dir,"05_SIMPER_IndVal_overlap.csv"))
  save_csv(simper_top10,file.path(csv_dir,"05a_SIMPER_Top10_recomputed_for_overlap.csv"))
  plot_dat <- single_sig %>% group_by(database,associated_group) %>%
    arrange(desc(indicator_value),.by_group=TRUE) %>% slice_head(n=n_top) %>%
    ungroup() %>% mutate(database=factor(database,levels=dbs),
      associated_group=factor(associated_group,levels=groups),
      taxon_plot=paste(taxon,database,associated_group,sep="___"))
  if(nrow(plot_dat)) {
    plot_dat$taxon_plot <- reorder(plot_dat$taxon_plot,plot_dat$indicator_value)
    p <- ggplot(plot_dat,aes(x=indicator_value,y=taxon_plot,fill=associated_group)) +
      geom_col(width=.72) +
      facet_grid(associated_group~database,scales="free_y",space="free_y") +
      scale_fill_manual(values=sample_colors,drop=FALSE) +
      scale_y_discrete(labels=function(x)sub("___.*$","",x)) +
      scale_x_continuous(limits=c(0,1),expand=expansion(mult=c(0,.03))) +
      labs(x="Indicator value (IndVal.g)",y=NULL,fill="Sample type",
           title=paste("Plant",tolower(level),"associated with sample types"),
           subtitle="Significant single-group indicators after BH correction") +
      theme_classic(base_size=11) + theme(strip.text=element_text(face="bold"),
        axis.text.y=element_text(face="italic",size=8),
        plot.title=element_text(face="bold"),legend.position="bottom")
    ggsave(file.path(pdf_dir,"06_IndVal_significant_single_group.pdf"),p,
           width=13,height=11,device="pdf")
  } else {
    # Do not create a misleading empty figure.
    writeLines("No BH-significant single-group indicators; figure not generated.",
               file.path(pdf_dir,"06_figure_not_generated.txt"))
  }
  indicator_qc <- expand.grid(database=dbs,associated_group=groups,
                              stringsAsFactors=FALSE) %>%
    left_join(single_sig %>% count(database,associated_group,name="n_significant_indicators"),
              by=c("database","associated_group")) %>%
    mutate(n_significant_indicators=tidyr::replace_na(n_significant_indicators,0L))
  save_csv(indicator_qc,file.path(csv_dir,"07_IndVal_single_group_QC.csv"))
  save_csv(coverage,file.path(csv_dir,"08_sample_coverage_QC.csv"))
  save_csv(qc,file.path(csv_dir,"09_permutation_and_matrix_QC.csv"))
  writeLines(c("07_INDVAL | merged/merged only",paste("Run:",Sys.time()),
    paste("Rank:",level),paste("Seed:",seed),paste("Permutations:",nperm),
    paste("indicspecies:",as.character(packageVersion("indicspecies"))),
    "permute 0.9-10 compatible: explicit matrix; no permute::how() passed to multipatt",
    "IndVal.g; duleg=FALSE; explicit within-date permutation matrix; BH per database.",
    "No date-exchangeability -> p-values suppressed; descriptive IndVal retained.",
    "SIMPER overlap recomputed independently with Bray-Curtis contributions.",
    capture.output(sessionInfo())),file.path(out_dir,level,"RUN_INFO.txt"))
  cat("\n",level," INDVAL completed. Summary:\n",sep="")
  print(summary)
}
