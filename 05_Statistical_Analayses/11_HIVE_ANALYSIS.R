# 11_HIVE_ANALYSIS.R
local_dir <- file.path(Sys.getenv("USERPROFILE"), "OneDrive", "Belgeler", "PhD")
project_dir <- Sys.getenv("PHD_PROJECT_DIR", unset = "")
if (!nzchar(project_dir)) {
  project_dir <- if (nzchar(Sys.getenv("USERPROFILE")) && dir.exists(local_dir)) local_dir else getwd()
}
input_file <- file.path(project_dir,"ALL_SAMPLES.tsv")
metadata_file <- file.path(project_dir,"metadata.xlsx")
out_dir <- file.path(project_dir,"R_ANALYSIS","11_HIVE_ANALYSIS")
dbs <- c("ENA","ITS2","Sanger")
stypes <- c("Pollen","Honey")
hives <- c("HIVE-01","HIVE-02","HIVE-03")
hive_colors <- c("HIVE-01"="#4C9BE8","HIVE-02"="#E78AC3","HIVE-03"="#F2A93B")
seed <- 123L; nperm <- 9999L
packages <- c("dplyr","tidyr","readr","readxl","ggplot2","vegan","lme4","emmeans","permute")
missing <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop("Install required packages: ",paste(missing,collapse=", "))
suppressPackageStartupMessages({library(dplyr);library(tidyr);library(ggplot2)})
if(!file.exists(input_file)) stop("Input not found: ",input_file)
if(!file.exists(metadata_file)) stop("Metadata not found: ",metadata_file)
write_csv <- function(x,path) readr::write_csv(x,path,na="")
valid_taxon <- function(x) !is.na(x)&nzchar(trimws(x)) &
  !(tolower(trimws(x)) %in% c("na","unknown","unassigned","unclassified","unidentified","none","null"))
raw <- readr::read_tsv(input_file,show_col_types=FALSE,progress=FALSE) %>%
  mutate(across(any_of(c("sample","sample_type","database","processing","read","taxonomic_rank","species","genus")),as.character),
         abundance=as.numeric(abundance)) %>%
  filter(processing=="merged",read=="merged",database %in% dbs,
         sample_type %in% stypes,is.finite(abundance),abundance>0)
meta <- readxl::read_excel(metadata_file) %>%
  transmute(sample=as.character(Sample),sample_type=as.character(`Sample Type`),
            hive=as.character(HiveID),date=as.Date(Date)) %>%
  filter(sample_type %in% stypes,hive %in% hives) %>% distinct()
if(anyDuplicated(meta$sample)) stop("Metadata contains duplicated sample IDs")
if(anyNA(meta$date)) stop("Missing sampling dates in metadata")
manifest <- raw %>% distinct(database,sample,sample_type) %>%
  inner_join(meta,by=c("sample","sample_type"))
if(!nrow(manifest)) stop("No samples matched between V4 and metadata. Check sample naming")
if(anyDuplicated(manifest[c("database","sample")])) stop("Conflicting sample metadata")
# Explicit permutation matrix, avoiding permute::how update compatibility issues.
# If there is no possible exchange between hive labels within dates, p values are NA.
make_perms <- function(date,group,nperm,seed) {
  date <- as.character(date); group <- as.character(group); n <- length(date)
  blocks <- split(seq_len(n),date)
  can_exchange <- any(vapply(blocks,function(ii) length(unique(group[ii]))>1L,FALSE))
  if(!can_exchange) return(NULL)
  set.seed(seed)
  pm <- matrix(rep(seq_len(n),times=nperm),nrow=nperm,byrow=TRUE)
  for(ii in blocks) if(length(ii)>1L)
    for(j in seq_len(nperm)) pm[j,ii] <- sample(ii,length(ii),replace=FALSE)
  if(any(vapply(seq_len(nperm),function(j) any(date[pm[j,]]!=date),FALSE)))
    stop("Permutation crossed a sampling-date block")
  pm
}
safe_mean <- function(x) if(!length(x)||all(is.na(x))) NA_real_ else mean(x,na.rm=TRUE)
for(level in c("SPECIES","GENUS")) {
  csv_dir <- file.path(out_dir,level,"CSV")
  fig_dir <- file.path(out_dir,level,"FIGURES_PDF")
  dir.create(csv_dir,recursive=TRUE,showWarnings=FALSE)
  dir.create(fig_dir,recursive=TRUE,showWarnings=FALSE)
  tax <- if(level=="SPECIES") raw %>% filter(taxonomic_rank=="species") %>% mutate(taxon=trimws(species)) else
    raw %>% filter(taxonomic_rank %in% c("species","genus")) %>% mutate(taxon=trimws(genus))
  tax <- tax %>% filter(valid_taxon(taxon)) %>%
    group_by(database,sample,sample_type,taxon) %>% summarise(abundance=sum(abundance),.groups="drop") %>%
    inner_join(manifest,by=c("database","sample","sample_type"))
  if(!nrow(tax)) stop("No assigned taxa for ",level)
  alpha <- tax %>% group_by(database,sample,sample_type,hive,date) %>%
    summarise(Shannon=vegan::diversity(abundance,index="shannon"),.groups="drop")
  write_csv(manifest %>% count(sample_type,hive,name="n_samples") %>% arrange(sample_type,hive),file.path(csv_dir,"01_hive_metadata_QC.csv"))
  write_csv(alpha,file.path(csv_dir,"02_hive_Shannon_values.csv"))
  model_rows<-list();emm_rows<-list();pw_rows<-list()
  stress_rows<-list();coord_rows<-list();global_rows<-list();pair_rows<-list();disp_rows<-list();tukey_rows<-list();perm_qc<-list()
  for(db in dbs) for(st in stypes) {
    key <- paste(db,st,sep="_")
    aa <- alpha %>% filter(database==db,sample_type==st) %>%
      mutate(hive=droplevels(factor(hive,levels=hives)),date=factor(date))
    if(nrow(aa)<4 || n_distinct(aa$hive)<2L) {warning("Insufficient data: ",key);next}
    # Original Shannon ~ hive + (1|date), ML likelihood-ratio test.
    fit <- tryCatch(lme4::lmer(Shannon~hive+(1|date),data=aa,REML=FALSE),error=function(e) {warning(key,": ",conditionMessage(e));NULL})
    null <- tryCatch(lme4::lmer(Shannon~1+(1|date),data=aa,REML=FALSE),error=function(e) NULL)
    if(!is.null(fit)&&!is.null(null)) {
      lrt <- anova(null,fit)
      model_rows[[key]]<-data.frame(database=db,sample_type=st,n_samples=nrow(aa),LRT=lrt$Chisq[2],df=lrt$Df[2],p_value=lrt$`Pr(>Chisq)`[2])
      em <- emmeans::emmeans(fit,~hive)
      emm_rows[[key]]<-as.data.frame(em) %>% mutate(database=db,sample_type=st)
      pw_rows[[key]]<-as.data.frame(pairs(em,adjust="tukey")) %>% mutate(database=db,sample_type=st)
    }
    z <- tax %>% filter(database==db,sample_type==st) %>%
      group_by(sample,taxon) %>% summarise(abundance=sum(abundance),.groups="drop") %>%
      pivot_wider(names_from=taxon,values_from=abundance,values_fill=0)
    samples<-as.character(z$sample)
    mat<-as.matrix(z[,setdiff(names(z),"sample"),drop=FALSE]);rownames(mat)<-samples;storage.mode(mat)<-"numeric"
    mat<-mat[rowSums(mat)>0,colSums(mat)>0,drop=FALSE]
    md<-manifest %>% filter(database==db,sample_type==st) %>% slice(match(rownames(mat),sample))
    if(anyNA(md$sample)||!identical(as.character(md$sample),rownames(mat))) stop("Metadata matching error: ",key)
    md$hive<-droplevels(factor(md$hive,levels=hives));md$date<-factor(md$date)
    if(nrow(mat)<4 || nlevels(md$hive)<2) next
    mat<-sweep(mat,1,rowSums(mat),"/")
    bray<-vegan::vegdist(mat,method="bray")
    set.seed(seed)
    ord<-tryCatch(vegan::metaMDS(bray,k=2,trymax=200,autotransform=FALSE,trace=FALSE),error=function(e) {warning(key,": NMDS: ",conditionMessage(e));NULL})
    if(!is.null(ord)) {
      coords<-as.data.frame(vegan::scores(ord,display="sites"));coords$sample<-rownames(coords)
      coords<-coords %>% left_join(md %>% select(sample,hive,date),by="sample") %>% mutate(database=db,sample_type=st)
      coord_rows[[key]]<-coords
      stress_rows[[key]]<-data.frame(database=db,sample_type=st,stress=ord$stress,n_samples=nrow(mat))
    }
    pm<-make_perms(md$date,md$hive,nperm,seed)
    perm_qc[[key]]<-data.frame(database=db,sample_type=st,n_samples=nrow(mat),n_dates=n_distinct(md$date),
      n_hives=nlevels(md$hive),date_exchangeability=!is.null(pm),n_requested=nperm,
      n_unique_if_generated=if(is.null(pm)) 0L else nrow(unique(pm)))
    # Preserve descriptive F/R2 even when restricted permutations cannot test hive effects.
    gp<-vegan::adonis2(bray~hive,data=md,permutations=if(is.null(pm)) 0L else pm)
    global_rows[[key]]<-data.frame(database=db,sample_type=st,F=gp$F[1],R2=gp$R2[1],
      p_value=if(is.null(pm)) NA_real_ else gp$`Pr(>F)`[1])
    bd<-tryCatch(vegan::betadisper(bray,group=md$hive),error=function(e) {warning(key,": PERMDISP: ",conditionMessage(e));NULL})
    if(!is.null(bd)) {
      set.seed(seed);bperm<-vegan::permutest(bd,permutations=nperm)
      disp_rows[[key]]<-data.frame(database=db,sample_type=st,F=bperm$tab[1,"F"],p_value=bperm$tab[1,"Pr(>F)"])
      tk<-as.data.frame(TukeyHSD(bd)$group);tk$contrast<-rownames(tk);rownames(tk)<-NULL
      tukey_rows[[key]]<-tk %>% mutate(database=db,sample_type=st)
    }
    for(hp in combn(hives,2,simplify=FALSE)) {
      keep<-as.character(md$hive) %in% hp
      mp<-md[keep,,drop=FALSE];mp$hive<-droplevels(mp$hive);mp$date<-droplevels(mp$date)
      if(nlevels(mp$hive)!=2 || nrow(mp)<3) next
      bp<-vegan::vegdist(mat[keep,,drop=FALSE],method="bray")
      pp<-make_perms(mp$date,mp$hive,nperm,seed)
      ap<-vegan::adonis2(bp~hive,data=mp,permutations=if(is.null(pp)) 0L else pp)
      pair_rows[[paste(key,paste(hp,collapse="_"),sep="_")]]<-data.frame(database=db,sample_type=st,
        contrast=paste(hp,collapse=" vs "),R2=ap$R2[1],F=ap$F[1],
        p_value=if(is.null(pp)) NA_real_ else ap$`Pr(>F)`[1],date_exchangeability=!is.null(pp))
    }
  }
  bind <- function(x) dplyr::bind_rows(x)
  models<-bind(model_rows); if(nrow(models)) models$q_BH<-p.adjust(models$p_value,"BH")
  pairwise<-bind(pair_rows);if(nrow(pairwise)) pairwise<-pairwise %>% group_by(database,sample_type) %>% mutate(q_BH=p.adjust(p_value,"BH")) %>% ungroup()
  global<-bind(global_rows);if(nrow(global)) global$q_BH<-p.adjust(global$p_value,"BH")
  results<-list("03_Shannon_hive_global_tests.csv"=models,"04_Shannon_hive_Tukey_pairwise.csv"=bind(pw_rows),
    "05_Shannon_hive_EMM.csv"=bind(emm_rows),"07_hive_NMDS_stress.csv"=bind(stress_rows),
    "08_hive_NMDS_coordinates.csv"=bind(coord_rows),"09_hive_GLOBAL_PERMANOVA.csv"=global,
    "10_hive_PAIRWISE_PERMANOVA_BH.csv"=pairwise,"11_hive_PERMDISP.csv"=bind(disp_rows),
    "12_hive_PERMDISP_Tukey.csv"=bind(tukey_rows),"14_hive_permutation_QC.csv"=bind(perm_qc))
  for(nm in names(results)) write_csv(results[[nm]],file.path(csv_dir,nm))
  alpha$hive<-factor(alpha$hive,levels=hives);alpha$database<-factor(alpha$database,levels=dbs)
  alpha$sample_type<-factor(alpha$sample_type,levels=stypes)
  p1<-ggplot(alpha,aes(hive,Shannon,color=hive))+geom_boxplot(aes(fill=hive),alpha=.18,width=.65,outlier.shape=NA)+
    geom_jitter(width=.12,size=2,alpha=.8)+facet_grid(sample_type~database,scales="free_y")+
    scale_color_manual(values=hive_colors)+scale_fill_manual(values=hive_colors)+
    labs(x=NULL,y="Shannon diversity",color="Hive",fill="Hive",
         title=paste("Plant",tolower(level),"diversity among hives"),
         subtitle=paste("Pollen and Honey samples; merged",tolower(level),"-level assignments"))+
    theme_classic(base_size=11)+theme(strip.text=element_text(face="bold"),axis.text.x=element_text(angle=35,hjust=1),
                                     plot.title=element_text(face="bold"),legend.position="bottom")
  ggsave(file.path(fig_dir,"06_Shannon_diversity_by_hive.pdf"),p1,width=11,height=7)
  coords<-bind(coord_rows)
  if(nrow(coords)) {
    coords$database<-factor(coords$database,levels=dbs);coords$sample_type<-factor(coords$sample_type,levels=stypes)
    coords$hive<-factor(coords$hive,levels=hives)
    p2<-ggplot(coords,aes(NMDS1,NMDS2,color=hive))+
      stat_ellipse(aes(group=hive),type="t",level=.95,linewidth=.65,show.legend=FALSE)+
      geom_point(size=2.5,alpha=.85)+facet_grid(sample_type~database,scales="free")+
      scale_color_manual(values=hive_colors)+
      labs(x="NMDS1",y="NMDS2",color="Hive",title="Bray-Curtis community composition among hives",
           subtitle=paste("Pollen and Honey samples; merged",tolower(level),"-level assignments"))+
      theme_classic(base_size=11)+theme(strip.text=element_text(face="bold"),plot.title=element_text(face="bold"),legend.position="bottom")
    ggsave(file.path(fig_dir,"13_BrayCurtis_NMDS_by_hive.pdf"),p2,width=11,height=7)
  }
  writeLines(c("11_HIVE_ANALYSIS",paste("Date:",Sys.time()),paste("Level:",level),
    "Shannon ~ hive + (1|date), ML LRT, emmeans Tukey", "Bray-Curtis relative abundance, NMDS k=2 trymax=200",
    "Global and pairwise PERMANOVA: 9999 within-date permutations where exchangeable",
    "PERMDISP: original unrestricted 9999 permutations, TukeyHSD", "BH global across six database/sample-type tests, pairwise BH within database/sample-type",
    "When date blocks cannot exchange hive labels, PERMANOVA p values are NA; F and R2 remain descriptive.",
    capture.output(sessionInfo())),file.path(out_dir,level,"RUN_INFO.txt"))
  cat("\n",level," HIVE analysis completed.\n",sep="")
  print(global)
}
