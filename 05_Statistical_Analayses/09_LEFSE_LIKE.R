# LEfSe-inspired differential relative abundance
options(stringsAsFactors=FALSE)
# Set PHD_PROJECT_DIR to override the default project location.
local_dir <- file.path(Sys.getenv("USERPROFILE"), "OneDrive", "Belgeler", "PhD")
root <- Sys.getenv("PHD_PROJECT_DIR", unset = "")
if (!nzchar(root)) {
  root <- if (nzchar(Sys.getenv("USERPROFILE")) && dir.exists(local_dir)) local_dir else getwd()
}
out <- file.path(root,'LEfSe_Like')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
needed <- c('readr','readxl','dplyr','tidyr','ggplot2','stringr')
miss <- needed[!vapply(needed,requireNamespace,logical(1),quietly=TRUE)]
if(length(miss)) install.packages(miss,repos='https://cloud.r-project.org')
suppressPackageStartupMessages({library(readr);library(readxl);library(dplyr);library(tidyr);library(ggplot2);library(stringr)})
locate <- function(rx, canonical) {
  exact <- file.path(root, canonical)
  if (file.exists(exact)) return(exact)
  f <- list.files(root, pattern=rx, full.names=TRUE)
  if (!length(f)) stop('Missing file: ', canonical, ' in ', root)
  if (length(f)>1L) warning('Multiple matching inputs; using original first-match rule: ', f[1])
  message('Input: ', f[1])
  f[1]
}
raw <- read_tsv(locate('^ALL_SAMPLES.*\\.tsv$', 'ALL_SAMPLES.tsv'),show_col_types=FALSE,progress=FALSE)
metadata <- read_excel(locate('^metadata.*\\.xlsx$', 'metadata.xlsx'))
if (!"Sample_type" %in% names(metadata) && "Sample Type" %in% names(metadata)) names(metadata)[names(metadata) == "Sample Type"] <- "Sample_type"
stopifnot(all(c('Sample','Sample_type') %in% names(metadata)))
meta <- metadata %>% dplyr::transmute(sample=as.character(Sample),group=as.character(Sample_type)) %>% dplyr::filter(group %in% c('Air','Pollen','Honey')) %>% dplyr::distinct()
if(anyDuplicated(meta$sample)) stop('Duplicate sample identifiers in metadata')
groups <- c('Air','Pollen','Honey')
cols <- c(Air='#4C9BE8',Pollen='#E78AC3',Honey='#F2A93B')
required <- c('sample','sample_type','database','processing','taxonomic_rank','taxon','genus','abundance','taxonomy_qc_status','assignment_status','pident')
if(!all(required %in% names(raw))) stop('Missing TSV columns: ',paste(setdiff(required,names(raw)),collapse=', '))
readr::write_csv(raw %>% dplyr::count(database,processing,sample_type,taxonomic_rank,taxonomy_qc_status,name='rows'),file.path(out,'00_raw_QC.csv'))
base <- raw %>% dplyr::filter(processing=='merged',sample_type %in% groups,
  taxonomy_qc_status %in% c('ACCEPTED_AUTOMATIC','ACCEPTED_MANUAL_QC'),
  assignment_status != 'below 97%; manual check',taxonomic_rank %in% c('species','genus'),
  is.finite(abundance),abundance>0) %>% dplyr::inner_join(meta,by='sample') %>% dplyr::filter(sample_type==group)
readr::write_csv(base %>% dplyr::group_by(database,group,taxonomic_rank) %>% dplyr::summarise(rows=dplyr::n(),samples=dplyr::n_distinct(sample),reads=sum(abundance),pident_nonmissing=sum(!is.na(pident)),pident_below98=sum(pident<98,na.rm=TRUE),.groups='drop'),file.path(out,'00_assignment_and_identity_QC.csv'))
# Note: accepted assignments are primary. A blanket >=98 filter is NOT applied.
# Test relative abundance within the taxonomic resolution being analyzed.
# Samples absent after filtering are retained with zero features only if originally observed in that DB.
kw <- function(y,g) {if(length(unique(y))<2) return(c(H=0,p=1,epsilon2=0)); z<-suppressWarnings(kruskal.test(y~g));h<-unname(z$statistic);n<-length(y);k<-nlevels(g);c(H=h,p=z$p.value,epsilon2=max(0,min(1,(h-k+1)/(n-k))))}
allsummary<-list()
for(db in c('ENA','ITS2','Sanger')) for(rank in c('species','genus')) {
 tag<-paste(db,rank,sep='_'); folder<-file.path(out,tag);dir.create(folder,showWarnings=FALSE)
 dat<-base %>% dplyr::filter(database==db)
 dbsamples<-meta %>% dplyr::filter(sample %in% unique(dat$sample))
 missing_samples<-meta %>% dplyr::filter(!sample %in% dbsamples$sample)
 readr::write_csv(missing_samples,file.path(folder,'00_missing_samples_QC.csv'))
 if(nrow(missing_samples)) warning(tag,': samples absent from accepted records: ',paste(missing_samples$sample,collapse=', '))
 if(rank=='species') {
  dat<-dat %>% dplyr::filter(taxonomic_rank=='species') %>% dplyr::mutate(feature=str_trim(as.character(taxon)))
 } else {
  dat<-dat %>% dplyr::mutate(feature=str_trim(as.character(genus)))
 }
 dat<-dat %>% dplyr::filter(!is.na(feature),feature!='',!tolower(feature) %in% c('na','unresolved','unknown','unassigned'))
 counts<-dat %>% dplyr::group_by(sample,feature) %>% dplyr::summarise(reads=sum(abundance),.groups='drop')
 totals<-counts %>% dplyr::group_by(sample) %>% dplyr::summarise(total=sum(reads),.groups='drop')
 samples<-dbsamples %>% dplyr::filter(sample %in% totals$sample)
 readr::write_csv(meta %>% dplyr::filter(!sample %in% samples$sample),file.path(folder,'00_excluded_samples_QC.csv'))
 if(nrow(samples)<9 || dplyr::n_distinct(samples$group)<3) {warning('Insufficient samples: ',tag);next}
 counts<-counts %>% dplyr::left_join(totals,by='sample') %>% dplyr::mutate(relative=reads/total)
 features<-sort(unique(counts$feature))
 mat<-matrix(0,nrow=nrow(samples),ncol=length(features),dimnames=list(samples$sample,features))
 mat[cbind(match(counts$sample,rownames(mat)),match(counts$feature,colnames(mat)))]<-counts$relative
 grp<-factor(samples$group,levels=groups)
 readr::write_csv(dplyr::tibble(sample=samples$sample,group=as.character(grp),assigned_reads=totals$total[match(samples$sample,totals$sample)]),file.path(folder,'02_sample_depth_QC.csv'))
 prev<-colSums(mat>0);tested<-prev>=3
 readr::write_csv(dplyr::tibble(feature=features,prevalence_n=as.integer(prev),tested=tested),file.path(folder,'01_feature_filter_QC.csv'))
 if(!any(tested)) next
 statmat<-t(vapply(which(tested),function(j) kw(mat[,j],grp),numeric(3)))
 stats<-dplyr::tibble(feature=features[tested],prevalence_n=as.integer(prev[tested]),H=statmat[,'H'],p=statmat[,'p'],epsilon2=statmat[,'epsilon2']) %>% dplyr::mutate(q=p.adjust(p,'BH'))
 for(g in groups) {stats[[paste0('mean_',g)]]<-colMeans(mat[grp==g,stats$feature,drop=FALSE]);stats[[paste0('prevalence_',g)]]<-colMeans(mat[grp==g,stats$feature,drop=FALSE]>0)}
 means<-as.matrix(stats[,paste0('mean_',groups)]);stats$highest_mean_group<-groups[max.col(means,ties.method='first')]
 stats<-stats %>% dplyr::arrange(q,dplyr::desc(epsilon2))
 readr::write_csv(stats,file.path(folder,'03_KW_FDR_effect_sizes_ALL.csv'))
 pairlist<-combn(groups,2,simplify=FALSE)
 pw<-dplyr::bind_rows(lapply(pairlist,function(pair) dplyr::tibble(feature=stats$feature,group1=pair[1],group2=pair[2],p=vapply(stats$feature,function(f){a<-mat[grp==pair[1],f];b<-mat[grp==pair[2],f];if(length(unique(c(a,b)))<2)return(1);suppressWarnings(wilcox.test(a,b,exact=FALSE)$p.value)},numeric(1))))) %>% dplyr::mutate(q_global=p.adjust(p,'BH'))
 readr::write_csv(pw,file.path(folder,'05_pairwise_Wilcoxon_ALL.csv'))
 # Strict markers: global KW q<0.05, highest mean group significantly greater
 # than EACH other group in two-sided pairwise Wilcoxon (global BH q<0.05).
 # This is a conservative descriptive marker rule, not causal specificity.
 markers<-stats %>% dplyr::filter(q<0.05)
 markers$pairwise_supported<-vapply(seq_len(nrow(markers)),function(i){f<-markers$feature[i];g<-markers$highest_mean_group[i];all(vapply(setdiff(groups,g),function(other){z<-pw$q_global[pw$feature==f & ((pw$group1==g & pw$group2==other)|(pw$group2==g & pw$group1==other))];length(z)==1 && is.finite(z) && z<0.05},logical(1)))},logical(1))
 markers$marker_group<-ifelse(markers$pairwise_supported,markers$highest_mean_group,NA_character_)
 readr::write_csv(markers,file.path(folder,'04_significant_taxa_with_marker_validation.csv'))
 readr::write_csv(markers %>% dplyr::filter(pairwise_supported),file.path(folder,'06_conservative_markers.csv'))
 selected<-markers %>% dplyr::filter(pairwise_supported) %>% dplyr::slice_max(epsilon2,n=30,with_ties=FALSE)
 if(nrow(selected)) {
  heat<-selected %>% dplyr::select(feature,dplyr::starts_with('mean_')) %>% pivot_longer(dplyr::starts_with('mean_'),names_to='group',values_to='mean_relative') %>% dplyr::mutate(group=sub('^mean_','',group),feature=factor(feature,levels=rev(selected$feature)))
  p<-ggplot(heat,aes(group,feature,fill=mean_relative))+geom_tile(color='white')+scale_fill_gradient(low='#F4F7FB',high='#255E91')+labs(title=paste(tag,'validated markers'),x=NULL,y=NULL,fill='Mean relative\nabundance')+theme_minimal(base_size=10)+theme(panel.grid=element_blank(),axis.text.y=element_text(face='italic',size=8))
  ggsave(file.path(folder,'07_marker_heatmap.pdf'),p,width=7,height=max(4,1.5+.26*nrow(selected)),limitsize=FALSE)
  p2<-ggplot(selected,aes(epsilon2,reorder(feature,epsilon2),fill=marker_group))+geom_col()+scale_fill_manual(values=cols)+labs(title=paste(tag,'validated marker effect sizes'),x='Kruskal-Wallis epsilon squared',y=NULL,fill='Group')+theme_minimal(base_size=10)+theme(axis.text.y=element_text(face='italic',size=8))
  ggsave(file.path(folder,'08_marker_effect_sizes.pdf'),p2,width=8,height=max(4,1.5+.26*nrow(selected)),limitsize=FALSE)
 }
 allsummary[[tag]]<-dplyr::tibble(database=db,rank=rank,samples=nrow(samples),taxa_tested=nrow(stats),KW_FDR_significant=nrow(markers),strict_markers=sum(markers$pairwise_supported))
 message(tag,' done: ',nrow(stats),' tested, ',nrow(markers),' KW-significant, ',sum(markers$pairwise_supported),' validated markers')
}
readr::write_csv(dplyr::bind_rows(allsummary),file.path(out,'00_FINAL_summary.csv'))
writeLines(c('LEfSe-inspired analysis, NOT classical LEfSe. No LDA score.','Accepted harmonized taxonomic assignments, merged processing, biological samples only.','No blanket pident >=98 cutoff; identity distribution documented in QC.','Species relative abundance denominator: species-assigned reads; genus denominator: genus+species-assigned reads.','Kruskal-Wallis; BH FDR within each database/rank; prevalence >=3 samples.','Wilcoxon pairwise two-sided; BH FDR across all tested features x 3 comparisons.','Conservative marker: KW q<0.05 AND both comparisons of highest-mean group q_global<0.05.','Repeated sampling by hive/date may violate independence: evaluate design before inferential interpretation.','HTML taxonomy composition charts are separate from differential abundance tests.'),file.path(out,'README_METHOD.txt'))
message('Complete: ',out)
