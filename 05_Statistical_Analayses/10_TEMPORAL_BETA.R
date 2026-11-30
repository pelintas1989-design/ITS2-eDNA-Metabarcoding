# 10_TEMPORAL_BETA

# Set PHD_PROJECT_DIR to override the project directory.
project_dir <- Sys.getenv("PHD_PROJECT_DIR", unset = "")
if (!nzchar(project_dir)) {
  local_dir <- file.path(Sys.getenv("USERPROFILE"), "OneDrive", "Belgeler", "PhD")
  project_dir <- if (nzchar(Sys.getenv("USERPROFILE")) && dir.exists(local_dir)) local_dir else getwd()
}
input_file <- file.path(project_dir,"ALL_SAMPLES.tsv")
metadata_file <- file.path(project_dir,"metadata.xlsx")
out_dir <- file.path(project_dir,"R_ANALYSIS","10_TEMPORAL_BETA")
dbs <- c("ENA","ITS2","Sanger")
groups <- c("Air","Pollen","Honey")
sample_colors <- c(Air="#4C9BE8",Pollen="#E78AC3",Honey="#F2A93B")

pkgs <- c("dplyr","tidyr","ggplot2","readr","readxl","betapart","scales")
missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop("Install missing packages: ",paste(missing,collapse=", "))
suppressPackageStartupMessages({library(dplyr);library(tidyr);library(ggplot2)})
if(!file.exists(input_file)) stop("V4 input not found: ",input_file)
if(!file.exists(metadata_file)) stop("Metadata not found: ",metadata_file)

raw <- readr::read_tsv(input_file,show_col_types=FALSE,progress=FALSE)
needed <- c("sample","sample_type","database","processing","read","taxonomic_rank","species","genus","abundance")
if(length(setdiff(needed,names(raw)))) stop("Missing V4 columns: ",paste(setdiff(needed,names(raw)),collapse=", "))
raw <- raw %>% mutate(across(all_of(setdiff(needed,"abundance")),as.character),
                      abundance=suppressWarnings(as.numeric(abundance))) %>%
  filter(processing=="merged",read=="merged",database %in% dbs,
         sample_type %in% groups,!is.na(sample),nzchar(trimws(sample)),
         is.finite(abundance),abundance>0)
if(!nrow(raw)) stop("No merged/merged rows found")

meta <- readxl::read_excel(metadata_file)
if(!all(c("Sample","Sample Type","Date") %in% names(meta)))
  stop("metadata.xlsx requires Sample, Sample Type, Date columns")
meta <- meta %>% transmute(sample=trimws(as.character(.data[["Sample"]])),
                           sample_type=trimws(as.character(.data[["Sample Type"]])),
                           date=as.Date(.data[["Date"]])) %>% distinct()
if(anyNA(meta$date)) stop("Metadata contains missing/unparseable dates")
if(anyDuplicated(meta[c("sample","sample_type")])) stop("Conflicting metadata rows for sample/sample_type")
manifest <- raw %>% distinct(database,sample,sample_type) %>%
  left_join(meta,by=c("sample","sample_type"))
if(anyNA(manifest$date)) stop("Missing dates after metadata join; check sample naming and types")
if(anyDuplicated(manifest[c("database","sample")])) stop("Conflicting sample types or dates")
valid_taxon <- function(x) !is.na(x) & nzchar(trimws(x)) &
  !(tolower(trimws(x)) %in% c("na","unknown","unassigned","unclassified","unidentified","none","null"))
write_csv <- function(x,path) readr::write_csv(x,path,na="")

for(level in c("SPECIES","GENUS")) {
  csv_dir <- file.path(out_dir,level,"CSV")
  fig_dir <- file.path(out_dir,level,"FIGURES_PDF")
  dir.create(csv_dir,recursive=TRUE,showWarnings=FALSE)
  dir.create(fig_dir,recursive=TRUE,showWarnings=FALSE)
  if(level=="SPECIES") {
    z <- raw %>% filter(taxonomic_rank=="species") %>% mutate(taxon=trimws(species))
  } else {
    z <- raw %>% filter(taxonomic_rank %in% c("species","genus")) %>% mutate(taxon=trimws(genus))
  }
  z <- z %>% filter(valid_taxon(taxon)) %>%
    group_by(database,sample,sample_type,taxon) %>%
    summarise(abundance=sum(abundance),.groups="drop") %>%
    inner_join(manifest,by=c("database","sample","sample_type"))
  if(!nrow(z)) stop("No assigned taxa for ",level)
  # A taxon is present on a date if detected in >=1 biological sample on that date.
  presence <- z %>% distinct(database,sample_type,date,taxon) %>% mutate(presence=1L)
  date_qc <- manifest %>% count(database,sample_type,date,name="n_biological_samples")
  # Preserve original date-level presence and sampling QC.
  write_csv(presence,file.path(csv_dir,"01_taxa_presence_by_date.csv"))
  write_csv(date_qc,file.path(csv_dir,"02_temporal_sampling_QC.csv"))
  all_list <- list(); consec_list <- list(); summary_list <- list(); qc_list <- list()
  for(db in dbs) for(stype in groups) {
    sub <- presence %>% filter(database==db,sample_type==stype)
    sample_dates <- date_qc %>% filter(database==db,sample_type==stype) %>% arrange(date)
    dates <- sample_dates$date
    n_dates <- length(dates)
    taxa <- sort(unique(sub$taxon))
    key <- paste(db,stype,sep="_")
    qc_list[[key]] <- tibble(database=db,sample_type=stype,n_dates=n_dates,
       n_biological_samples=sum(sample_dates$n_biological_samples),n_taxa=length(taxa),
       first_date=if(n_dates) min(dates) else as.Date(NA),
       last_date=if(n_dates) max(dates) else as.Date(NA),
       status=if(n_dates<2) "fewer_than_two_dates" else if(!length(taxa)) "no_taxa" else "analysed")
    if(n_dates<2 || !length(taxa)) {
      warning("Temporal beta skipped: ",level," / ",db," / ",stype," (insufficient dates/taxa)")
      next
    }
    # Explicit matrix keeps all sampled dates, including those without rank-level taxa.
    mm <- matrix(0L,nrow=n_dates,ncol=length(taxa),
                 dimnames=list(as.character(dates),taxa))
    if(nrow(sub)) {
      ii <- match(as.character(sub$date),rownames(mm))
      jj <- match(sub$taxon,colnames(mm))
      mm[cbind(ii,jj)] <- 1L
    }
    if(any(rowSums(mm)==0)) {
      # betapart beta.pair can accept empty rows in some versions, but the
      # resulting distances are difficult to interpret. Preserve the dates
      # and record this condition rather than silently dropping them.
      warning("Empty rank-level date in ",level," / ",db," / ",stype)
      qc_list[[key]]$status <- "analysed_with_empty_date"
    }
    b <- betapart::beta.pair(mm,index.family="sorensen")
    sor <- as.matrix(b$beta.sor); sim <- as.matrix(b$beta.sim); sne <- as.matrix(b$beta.sne)
    # Use upper triangle for unique pairs; orient dates chronologically.
    ix <- which(upper.tri(sor),arr.ind=TRUE)
    pair_df <- tibble(database=db,sample_type=stype,
      date1=as.Date(rownames(sor)[ix[,1]]),date2=as.Date(colnames(sor)[ix[,2]]),
      beta_sor=as.numeric(sor[ix]),beta_sim=as.numeric(sim[ix]),beta_sne=as.numeric(sne[ix])) %>%
      mutate(days_between=as.numeric(date2-date1),
        turnover_fraction=if_else(beta_sor>0,beta_sim/beta_sor,NA_real_),
        nestedness_fraction=if_else(beta_sor>0,beta_sne/beta_sor,NA_real_)) %>%
      arrange(date1,date2)
    if(any(pair_df$days_between<=0)) stop("Invalid chronological date pairs in ",key)
    if(any(abs(pair_df$beta_sor-pair_df$beta_sim-pair_df$beta_sne)>1e-8,na.rm=TRUE))
      stop("Beta decomposition check failed for ",key)
    adjacent <- tibble(date1=dates[-n_dates],date2=dates[-1])
    consecutive <- pair_df %>% inner_join(adjacent,by=c("date1","date2")) %>% arrange(date1)
    safe_mean <- function(x) if(!length(x) || all(is.na(x))) NA_real_ else mean(x,na.rm=TRUE)
    summary_list[[key]] <- tibble(database=db,sample_type=stype,n_dates=n_dates,
      n_all_date_pairs=nrow(pair_df),n_consecutive_pairs=nrow(consecutive),
      mean_total_beta=safe_mean(consecutive$beta_sor),
      mean_turnover=safe_mean(consecutive$beta_sim),
      mean_nestedness=safe_mean(consecutive$beta_sne),
      mean_turnover_fraction=safe_mean(consecutive$turnover_fraction),
      mean_nestedness_fraction=safe_mean(consecutive$nestedness_fraction))
    all_list[[key]] <- pair_df
    consec_list[[key]] <- consecutive
  }
  all_pairs <- bind_rows(all_list)
  consecutive_pairs <- bind_rows(consec_list)
  temporal_summary <- bind_rows(summary_list)
  temporal_qc <- bind_rows(qc_list)
  if(!nrow(all_pairs)) stop("No temporal beta pairs generated for ",level)
  write_csv(all_pairs,file.path(csv_dir,"03_ALL_datepair_beta_decomposition.csv"))
  write_csv(consecutive_pairs,file.path(csv_dir,"04_CONSECUTIVE_date_beta_decomposition.csv"))
  write_csv(temporal_summary,file.path(csv_dir,"05_temporal_beta_summary.csv"))
  plot_consec <- consecutive_pairs %>%
    mutate(database=factor(database,levels=dbs),sample_type=factor(sample_type,levels=groups))
  p_total <- ggplot(plot_consec,aes(date2,beta_sor,color=sample_type,group=sample_type))+
    geom_line(linewidth=.7,alpha=.85)+geom_point(size=2.4)+
    facet_wrap(~database,nrow=1)+scale_color_manual(values=sample_colors)+
    scale_y_continuous(limits=c(0,1))+labs(x="Sampling date",y="Sørensen temporal dissimilarity",
      color="Sample type",title="Temporal change in plant community composition",
      subtitle="Dissimilarity between consecutive sampling dates")+
    theme_classic(base_size=12)+theme(strip.text=element_text(face="bold"),
      plot.title=element_text(face="bold"),axis.text.x=element_text(angle=45,hjust=1),
      legend.position="bottom")
  ggsave(file.path(fig_dir,"06_temporal_total_beta_consecutive_dates.pdf"),p_total,width=12,height=5.5)
  component_long <- plot_consec %>%
    select(database,sample_type,date1,date2,beta_sim,beta_sne) %>%
    pivot_longer(c(beta_sim,beta_sne),names_to="component",values_to="dissimilarity") %>%
    mutate(component=recode(component,beta_sim="Turnover",beta_sne="Nestedness"))
  p_comp <- ggplot(component_long,aes(date2,dissimilarity,color=sample_type,
        linetype=component,group=interaction(sample_type,component)))+
    geom_line(linewidth=.7)+geom_point(size=2)+facet_wrap(~database,nrow=1)+
    scale_color_manual(values=sample_colors)+scale_y_continuous(limits=c(0,1))+
    labs(x="Sampling date",y="Beta-diversity component",color="Sample type",linetype="Component",
         title="Temporal beta-diversity decomposition",
         subtitle="Turnover and nestedness between consecutive sampling dates")+
    theme_classic(base_size=12)+theme(strip.text=element_text(face="bold"),
      plot.title=element_text(face="bold"),axis.text.x=element_text(angle=45,hjust=1),
      legend.position="bottom")
  ggsave(file.path(fig_dir,"07_temporal_turnover_nestedness.pdf"),p_comp,width=12,height=6)
  fraction_plot <- temporal_summary %>%
    select(database,sample_type,mean_turnover_fraction,mean_nestedness_fraction) %>%
    pivot_longer(c(mean_turnover_fraction,mean_nestedness_fraction),
                 names_to="component",values_to="fraction") %>%
    mutate(component=recode(component,mean_turnover_fraction="Turnover",
                             mean_nestedness_fraction="Nestedness"),
           database=factor(database,levels=dbs),sample_type=factor(sample_type,levels=groups))
  p_frac <- ggplot(fraction_plot,aes(sample_type,fraction,fill=component))+
    geom_col(width=.7)+facet_wrap(~database,nrow=1)+
    scale_y_continuous(labels=scales::percent_format(accuracy=1),limits=c(0,1))+
    labs(x=NULL,y="Mean contribution to temporal beta diversity",fill="Component",
      title="Relative contribution of turnover and nestedness",
      subtitle="Based on consecutive sampling dates")+
    theme_classic(base_size=12)+theme(strip.text=element_text(face="bold"),
      axis.text.x=element_text(face="bold"),plot.title=element_text(face="bold"),
      legend.position="bottom")
  ggsave(file.path(fig_dir,"08_temporal_turnover_nestedness_fraction.pdf"),p_frac,width=10,height=5)
  plot_all <- all_pairs %>% mutate(database=factor(database,levels=dbs),
                                  sample_type=factor(sample_type,levels=groups))
  p_lag <- ggplot(plot_all,aes(days_between,beta_sor,color=sample_type))+
    geom_point(alpha=.5,size=1.5)+geom_smooth(method="lm",se=TRUE,linewidth=.7)+
    facet_wrap(~database,nrow=1)+scale_color_manual(values=sample_colors)+
    labs(x="Time lag between sampling dates (days)",y="Sørensen dissimilarity",
      color="Sample type",title="Temporal distance-decay of community similarity")+
    theme_classic(base_size=12)+theme(strip.text=element_text(face="bold"),
      plot.title=element_text(face="bold"),legend.position="bottom")
  ggsave(file.path(fig_dir,"09_temporal_distance_decay.pdf"),p_lag,width=11,height=5)
  lag_models <- all_pairs %>% group_by(database,sample_type) %>%
    group_modify(~{
      if(nrow(.x)<3 || length(unique(.x$days_between))<2 ||
         anyNA(.x[c("beta_sor","days_between")]))
        return(tibble(slope=NA_real_,intercept=NA_real_,R2=NA_real_,p_value=NA_real_))
      fit <- lm(beta_sor~days_between,data=.x); sm <- summary(fit)
      tibble(slope=unname(coef(fit)["days_between"]),
             intercept=unname(coef(fit)["(Intercept)"]),
             R2=unname(sm$r.squared),
             p_value=unname(coef(sm)["days_between","Pr(>|t|)"]))
    }) %>% ungroup()
  write_csv(lag_models,file.path(csv_dir,"10_temporal_distance_decay_exploratory.csv"))
  write_csv(temporal_qc,file.path(csv_dir,"11_temporal_beta_QC.csv"))
  writeLines(c("10_TEMPORAL_BETA | standalone",paste("Run:",Sys.time()),
    paste("Taxonomic level:",level),
    "Only merged/merged; ENA/ITS2/Sanger and Air/Pollen/Honey separately.",
    "Date-level presence: >=1 biological sample positive per date.",
    "beta.pair(index.family='sorensen'); all date pairs and consecutive dates.",
    "Distance-decay linear regression exploratory ONLY: pairwise distances are not independent.",
    "Mean turnover/nestedness fractions are means of individual pair fractions; their sum may be <1 if zero-dissimilarity pairs are excluded.",
    capture.output(sessionInfo())),file.path(out_dir,level,"RUN_INFO.txt"))
  cat("\n",level," TEMPORAL BETA completed:\n",sep="")
  print(temporal_summary)
  print(temporal_qc)
}
