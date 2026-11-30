# Reconstructed from archived concordance tables; original violin code retained.
project_dir <- Sys.getenv('PHD_PROJECT_DIR', unset=file.path(Sys.getenv('USERPROFILE'), 'OneDrive','Belgeler','PhD'))
if (!dir.exists(project_dir)) project_dir <- getwd()
setwd(project_dir)
library(dplyr)
library(tidyr)
library(ggplot2)
outdir <- 'R_ANALYSIS/12_DATABASE_CONCORDANCE/01_DATA_CONCORDANCE'
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
dat <- read.delim('ALL_SAMPLES.tsv', check.names=FALSE)
db <- c('ENA','ITS2','Sanger')
x <- dat %>% filter(processing=='merged', read=='merged', database %in% db, sample_type %in% c('Air','Pollen','Honey'), is.finite(abundance), abundance>0)
manifest <- x %>% distinct(database,sample,sample_type)
samples <- manifest %>% distinct(sample,sample_type) %>% arrange(sample)
write_out <- function(x,name) write.csv(x,file.path(outdir,name),row.names=FALSE)
write_out(count(manifest,database,sample_type,name='n_samples'),'01_sample_coverage.csv')
valid <- function(v) !is.na(v) & !tolower(trimws(v)) %in% c('','na','unknown','unassigned','unclassified','unidentified','none','null')
compare <- function(a,b) {
  a <- unique(a); b <- unique(b); i <- length(intersect(a,b)); u <- length(union(a,b))
  data.frame(n_taxa_1=length(a),n_taxa_2=length(b),intersection=i,union=u,jaccard=if(u>0) i/u else NA_real_)
}
global <- per <- list()
for (level in c('species','genus','family')) {
  z <- if(level=='species') x %>% filter(taxonomic_rank=='species') %>% mutate(feature=taxon) else if(level=='genus') x %>% filter(taxonomic_rank %in% c('species','genus')) %>% mutate(feature=genus) else x %>% filter(!is.na(family),trimws(family)!='') %>% mutate(feature=family)
  if(level!='family') z <- z %>% filter(valid(feature))
  for(pair in combn(db,2,simplify=FALSE)) {
    a <- pair[1]; b <- pair[2]; key <- paste(level,a,b)
    global[[key]] <- cbind(level=level,database_1=a,database_2=b,compare(z$feature[z$database==a],z$feature[z$database==b]))
    if(level=='family') next
    per[[key]] <- bind_rows(lapply(seq_len(nrow(samples)),function(i){
      s <- samples$sample[i]; q <- z[z$sample==s,]; v <- compare(q$feature[q$database==a],q$feature[q$database==b]);
      cbind(level=level,sample=s,sample_type=samples$sample_type[i],database_1=a,database_2=b,v,both_empty=v$union==0)
    }))
  }
}
g <- bind_rows(global); p <- bind_rows(per)
write_out(filter(g,level!='family'),'02_global_database_jaccard.csv')
write_out(p,'03_per_sample_database_jaccard.csv')
write_out(p %>% group_by(level,database_1,database_2,sample_type) %>% summarise(n_samples=n(),n_valid=sum(!is.na(jaccard)),n_both_empty=sum(both_empty),mean_jaccard=mean(jaccard,na.rm=TRUE),median_jaccard=median(jaccard,na.rm=TRUE),.groups='drop'),'04_jaccard_by_sample_type.csv')
paired <- p %>% select(sample,sample_type,database_1,database_2,level,jaccard) %>% pivot_wider(names_from=level,values_from=jaccard) %>% mutate(genus_minus_species=genus-species) %>% arrange(database_1,database_2,sample)
write_out(paired,'05_species_vs_genus_paired_jaccard.csv')
write_out(paired %>% group_by(database_1,database_2,sample_type) %>% summarise(n_pairs=sum(!is.na(genus_minus_species)),mean_difference=mean(genus_minus_species,na.rm=TRUE),.groups='drop'),'06_species_vs_genus_summary.csv')
plot1 <- p %>% mutate(pair=factor(paste(database_1,database_2,sep='–'),levels=c('ENA–ITS2','ENA–Sanger','ITS2–Sanger'))) %>% ggplot(aes(pair,jaccard,fill=sample_type))+geom_boxplot()+facet_wrap(~level)+scale_fill_manual(values=c(Air='#4C9BE8',Pollen='#E78AC3',Honey='#F2A93B'))+labs(x='Database pair',y='Jaccard similarity',fill='Sample type')+theme_bw()+theme(legend.position='top')
ggsave(file.path(outdir,'07_database_concordance.pdf'),plot1,width=10,height=5)
# Cross-rank calculations described in thesis; original script not recovered.
cross <- g %>% select(level,database_1,database_2,jaccard) %>% pivot_wider(names_from=level,values_from=jaccard) %>% mutate(genus_minus_species=genus-species,family_minus_genus=family-genus,family_minus_species=family-species,family_species_ratio=ifelse(species>0,family/species,NA_real_))
print(g); print(cross)

# Original violin figure and QC
input_file <- file.path(outdir,"03_per_sample_database_jaccard.csv")
x <- read.csv(input_file,stringsAsFactors=FALSE,check.names=FALSE)
needed <- c("sample","level","database_1","database_2","jaccard")
if(!all(needed %in% names(x))) stop("Missing columns: ",paste(setdiff(needed,names(x)),collapse=", "))

x <- x %>% mutate(
  level=ifelse(tolower(level)=="species","Species",ifelse(tolower(level)=="genus","Genus",NA_character_)),
  comparison=case_when(
    database_1=="ENA" & database_2=="ITS2" ~ "ENA vs ITS2",
    database_1=="ENA" & database_2=="Sanger" ~ "ENA vs Sanger",
    database_1=="ITS2" & database_2=="Sanger" ~ "ITS2 vs Sanger",
    TRUE ~ paste(database_1,"vs",database_2)),
  level=factor(level,levels=c("Species","Genus")),
  comparison=factor(comparison,levels=c("ENA vs ITS2","ENA vs Sanger","ITS2 vs Sanger"))
) %>% filter(!is.na(level),!is.na(comparison),!is.na(jaccard))
if(!nrow(x)) stop("No valid Jaccard records")
if(any(x$jaccard<0 | x$jaccard>1)) stop("Jaccard values must be between 0 and 1")
if(anyDuplicated(x[c("sample","level","comparison")])) stop("Duplicate sample × level × comparison records")

# Preserve exact original visual grammar (violin + box + points).
set.seed(123)
p <- ggplot(x,aes(x=level,y=jaccard,fill=level))+
  geom_violin(width=0.86,trim=FALSE,color="#303030",linewidth=0.6,alpha=0.60,na.rm=TRUE)+
  geom_boxplot(width=0.25,fill=NA,color="#252525",linewidth=0.65,
               outlier.shape=NA,na.rm=TRUE)+
  geom_jitter(width=0.12,height=0,shape=16,size=1.9,alpha=0.36,color="#333333")+
  facet_grid(.~comparison)+
  scale_fill_manual(values=c(Species="#F4A29B",Genus="#40C4CF"),guide="none")+
  scale_y_continuous(breaks=seq(0,1,by=0.25),limits=c(-0.045,1.05),expand=c(0,0))+
  labs(title="Taxonomic concordance among reference databases",
       subtitle="Comparison of species- and genus-level assignments",
       x=NULL,y="Database concordance (Jaccard)")+
  theme_classic(base_size=12)+
  theme(plot.title=element_text(size=17,face="bold",hjust=0),
        plot.subtitle=element_text(size=12,hjust=0,margin=margin(b=10)),
        strip.background=element_rect(fill="white",color="black",linewidth=0.9),
        strip.text=element_text(face="bold",size=11),
        panel.border=element_rect(color="black",fill=NA,linewidth=0.6),
        axis.text.x=element_text(face="bold",size=11,color="black"),
        axis.text.y=element_text(size=10,color="black"),
        panel.spacing.x=unit(0.10,"cm"),
        plot.margin=margin(10,12,10,12))

outdir <- dirname(input_file)
out_pdf <- file.path(outdir,"08_Taxonomic_concordance_species_vs_genus_violin.pdf")
ggsave(out_pdf,p,width=12.2,height=6.7,device=cairo_pdf)

qc <- x %>% group_by(comparison,level) %>% summarise(
  n_samples=n(),mean_jaccard=mean(jaccard),median_jaccard=median(jaccard),
  sd_jaccard=sd(jaccard),.groups="drop")
write.csv(qc,file.path(outdir,"09_Taxonomic_concordance_figure_QC.csv"),row.names=FALSE)
print(qc)
cat("Figure saved:",normalizePath(out_pdf,winslash="/"),"\n")
