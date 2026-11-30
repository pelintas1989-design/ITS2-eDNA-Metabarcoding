# 02_ALPHA_DIVERSITY

alpha_inputs <- local({
# ALPHA DIVERSITY | standalone
# Run in directory containing the two input files, or edit paths below.
# R >= 4.2. Outputs: CSV tables and PDF figures only.
options(stringsAsFactors=FALSE)
input_tsv <- 'ALL_SAMPLES.tsv'
if (!file.exists(input_tsv)) input_tsv <- file.choose()
input_metadata <- 'metadata.xlsx'
if (!file.exists(input_metadata)) input_metadata <- file.choose()
out <- 'ALPHA_FINAL_V2'; dir.create(out,showWarnings=FALSE,recursive=TRUE)
packages <- c('dplyr','tidyr','readr','readxl','ggplot2','vegan','MASS','DHARMa','emmeans','glmmTMB','car','patchwork')
missing <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop('Install required packages: install.packages(c(',paste(sprintf('"%s"',missing),collapse=','),'))')
library(dplyr);library(tidyr);library(ggplot2)
write_csv <- function(x,n) readr::write_csv(x,file.path(out,paste0(n,'.csv')))
palette <- c(Air='#4C9BE8',Pollen='#E78AC3',Honey='#F2A93B')
set.seed(20261026)
raw <- readr::read_tsv(input_tsv,show_col_types=FALSE,progress=FALSE)
meta <- readxl::read_excel(input_metadata)
if ('Sample Type' %in% names(meta)) names(meta)[names(meta) == 'Sample Type'] <- 'Sample_type'
meta <- meta %>% rename(sample=Sample,sample_type=Sample_type) %>% mutate(sample=as.character(sample),sample_type=as.character(sample_type))
required <- c('sample','sample_type','database','processing','taxonomic_rank','genus','species','abundance','assignment_status','kingdom','qseqid')
stopifnot(all(required %in% names(raw)),!anyDuplicated(meta$sample))
write_csv(raw %>% count(database,processing,sample_type,taxonomic_rank,assignment_status,name='n_rows'),'00_input_structure')
raw <- raw %>% filter(processing=='merged',sample_type %in% names(palette),sample %in% meta$sample) %>% mutate(abundance=as.numeric(abundance))
stopifnot(all(is.finite(raw$abundance)),all(raw$abundance>=0))
# QC: qseqid is not uniformly available (ENA often uses aggregated ambiguous assignments).
# Therefore do not collapse by qseqid alone. Detect exact duplicates, conflicting IDs and
# taxon-rank consistency. Exact duplicate rows are reported, not silently removed.
write_csv(raw %>% group_by(database,sample) %>% summarise(n_rows=n(),missing_qseqid=sum(is.na(qseqid)),exact_duplicates=sum(duplicated(across(everything()))),.groups='drop'),'01_sample_record_QC')
idqc <- raw %>% filter(!is.na(qseqid),nzchar(qseqid)) %>% group_by(database,sample,qseqid) %>% summarise(n_taxa=n_distinct(taxon,na.rm=TRUE),n_abundance=n_distinct(abundance),n_rows=n(),.groups='drop') %>% filter(n_taxa>1|n_abundance>1|n_rows>1)
write_csv(idqc,'02_repeated_qseqid_QC')
# Guard: do not count ambiguous or genus-only assignments as species.
# genus-level: accepted genus or species classifications with a valid genus;
# species-level: only rows explicitly classified to species and a single binomial.
valid <- raw %>% filter(kingdom=='Plantae',taxonomic_rank %in% c('genus','species'),abundance>0)
valid <- valid %>% mutate(genus_name=trimws(as.character(genus)),species_name=trimws(as.character(species)),
 genus_ok=!is.na(genus_name)&grepl('^[A-Z][A-Za-z-]+$',genus_name),
 species_ok=taxonomic_rank=='species' & !is.na(species_name) & grepl('^[A-Z][A-Za-z-]+ [a-z][a-z-]+$',species_name) & !grepl('[;|]',species_name))
write_csv(valid %>% group_by(database,sample_type,taxonomic_rank) %>% summarise(rows=n(),reads=sum(abundance),valid_genus_rows=sum(genus_ok),valid_species_rows=sum(species_ok),.groups='drop'),'03_taxonomic_QC')
# IMPORTANT: abundance semantics depend on upstream pipeline. A repeated qseqid with
# identical genus/taxon may be distinct assignments or duplicate export records.
# Refuse conflicting qseqid assignments; export repeated-ID details for audit.
if(any(idqc$n_taxa>1|idqc$n_abundance>1)) stop('Conflicting qseqid assignments detected: inspect 02_repeated_qseqid_QC.csv')
# We intentionally retain repeated exact rows; upstream provenance must determine whether
# these are biological counts. The QC reports them transparently.
make_alpha <- function(level){
 x <- if(level=='genus') valid %>% filter(genus_ok) %>% transmute(database,sample,taxon=genus_name,abundance) else valid %>% filter(species_ok) %>% transmute(database,sample,taxon=species_name,abundance)
 counts <- x %>% group_by(database,sample,taxon) %>% summarise(abundance=sum(abundance),.groups='drop')
 write_csv(counts,paste0('04_',level,'_long_abundance'))
 wide <- counts %>% pivot_wider(names_from=taxon,values_from=abundance,values_fill=0)
 write_csv(wide,paste0('05_',level,'_wide_abundance'))
 alpha <- counts %>% group_by(database,sample) %>% summarise(Observed=n(),Shannon=vegan::diversity(abundance,index='shannon'),Simpson=vegan::diversity(abundance,index='simpson'),total_reads=sum(abundance),.groups='drop')
 # Complete sample grid; zeros are not interpreted as ecological absence if all reads unassigned.
 grid <- tidyr::crossing(database=sort(unique(raw$database)),sample=meta$sample)
 alpha <- grid %>% left_join(alpha,by=c('database','sample')) %>% left_join(meta,by='sample') %>% mutate(level=level,sample_type=factor(sample_type,levels=names(palette)))
 write_csv(alpha,paste0('06_',level,'_alpha_values'))
 alpha
}
alpha <- bind_rows(make_alpha('genus'),make_alpha('species'))
write_csv(alpha,'07_all_alpha_values')
write_csv(alpha %>% group_by(level,database,sample_type) %>% summarise(n=n(),n_valid=sum(!is.na(Observed)),across(c(Observed,Shannon,Simpson,total_reads),list(median=~median(.x,na.rm=TRUE),IQR=~IQR(.x,na.rm=TRUE))),.groups='drop'),'08_descriptives')
# Primary comparison: Air/Pollen/Honey WITHIN each database and rank. No pseudoreplication
# of database classifications. Model selection is distribution/diagnostics driven,
# not selected by significance. Inference conditional on reads / assignment quality.
fit_one <- function(dat,metric){
 dat <- dat %>% filter(!is.na(.data[[metric]])) %>% mutate(y=.data[[metric]])
 if(n_distinct(dat$sample_type)<2 || nrow(dat)<12 || n_distinct(dat$y)<3) return(NULL)
 fam <- NA_character_; fit <- NULL
 if(metric=='Observed'){
  p <- glm(y~sample_type,data=dat,family=poisson())
  dispersion <- sum(residuals(p,type='pearson')^2)/df.residual(p)
  if(dispersion>1.5){fit <- MASS::glm.nb(y~sample_type,data=dat);fam <- 'negative_binomial'} else {fit<-p;fam<-'poisson'}
 } else if(metric=='Shannon'){
  fit <- lm(y~sample_type,data=dat);fam <- 'gaussian'
 } else {
  # Simpson = 1-D, in [0,1]. Boundary-aware model for 0/1 values.
  if(any(dat$y<0|dat$y>1)) stop('Simpson outside [0,1]')
  if(any(dat$y %in% c(0,1))){
   # quasibinomial fractional-response GLM accepts exact 0 and 1.
   fit <- glm(y~sample_type,data=dat,family=quasibinomial(link='logit'));fam<-'fractional_quasibinomial'
  } else {
   fit <- glmmTMB::glmmTMB(y~sample_type,data=dat,family=glmmTMB::beta_family(link='logit'));fam<-'beta'
  }
 }
 list(fit=fit,family=fam,data=dat)
}
results <- list(); contrasts <- list(); diagnostics <- list(); problems <- list()
for(lvl in unique(alpha$level)) for(db in unique(alpha$database)) for(metric in c('Observed','Shannon','Simpson')){
 dat <- alpha %>% filter(level==lvl,database==db)
 key <- paste(lvl,db,metric,sep='_')
 tryCatch({
  obj <- fit_one(dat,metric);if(is.null(obj)) stop('Insufficient data')
  fit <- obj$fit; fam <- obj$family
  # Omnibus: Type-II Wald for GLMs; F test for Gaussian; LR for beta/NB where available.
  omnibus <- if(fam=='gaussian') anova(fit)[1,'Pr(>F)'] else if(fam=='fractional_quasibinomial') car::Anova(fit,type=2,test.statistic='F')[1,'Pr(>F)'] else car::Anova(fit,type=2)[1,'Pr(>Chisq)']
  em <- emmeans::emmeans(fit,~sample_type)
  ct <- as.data.frame(summary(pairs(em,adjust='holm'))) %>% mutate(level=lvl,database=db,metric=metric,family=fam)
  contrasts[[key]] <- ct
  results[[key]] <- tibble(level=lvl,database=db,metric=metric,family=fam,n=nrow(obj$data),omnibus_p=as.numeric(omnibus),dispersion=if(fam=='poisson') sum(residuals(fit,type='pearson')^2)/df.residual(fit) else NA_real_)
  # DHARMa simulation diagnostics for count and beta GLMs; Gaussian residual checks.
  if(fam=='gaussian'){
   sh <- if(nrow(obj$data)<=5000) shapiro.test(residuals(fit))$p.value else NA_real_
   diagnostics[[key]] <- tibble(level=lvl,database=db,metric=metric,family=fam,test='Shapiro_residuals',p=sh)
   grDevices::pdf(file.path(out,paste0('09_diagnostic_',key,'.pdf')),width=9,height=4.5)
   par(mfrow=c(1,2));plot(fitted(fit),residuals(fit),xlab='Fitted',ylab='Residual');abline(h=0,lty=2);qqnorm(residuals(fit));qqline(residuals(fit));dev.off()
  } else if(fam!='fractional_quasibinomial'){
   sim <- DHARMa::simulateResiduals(fittedModel=fit,n=500,plot=FALSE)
   diagnostics[[key]] <- tibble(level=lvl,database=db,metric=metric,family=fam,test=c('DHARMa_uniformity','DHARMa_dispersion','DHARMa_outliers'),p=c(DHARMa::testUniformity(sim,plot=FALSE)$p.value,DHARMa::testDispersion(sim,plot=FALSE)$p.value,DHARMa::testOutliers(sim,plot=FALSE)$p.value))
   grDevices::pdf(file.path(out,paste0('09_diagnostic_',key,'.pdf')),width=9,height=4.5);plot(sim);dev.off()
  } else {
   diagnostics[[key]] <- tibble(level=lvl,database=db,metric=metric,family=fam,test='boundary_fractional_model_manual_review',p=NA_real_)
   grDevices::pdf(file.path(out,paste0('09_diagnostic_',key,'.pdf')),width=9,height=4.5)
   par(mfrow=c(1,2));plot(fitted(fit),residuals(fit,type='pearson'),xlab='Fitted',ylab='Pearson residual');abline(h=0,lty=2);qqnorm(residuals(fit,type='pearson'));qqline(residuals(fit,type='pearson'));dev.off()
  }
 },error=function(e){problems[[key]] <<- tibble(level=lvl,database=db,metric=metric,error=conditionMessage(e))})
}
write_csv(bind_rows(results),'10_model_omnibus')
write_csv(bind_rows(contrasts),'11_posthoc_Holm')
write_csv(bind_rows(diagnostics),'12_model_diagnostics')
write_csv(bind_rows(problems),'13_model_errors')
# Sensitivity: distribution-free Kruskal-Wallis + pairwise Wilcoxon, each database separately.
kw <- list();pw <- list()
for(lvl in unique(alpha$level)) for(db in unique(alpha$database)) for(metric in c('Observed','Shannon','Simpson')){
 d <- alpha %>% filter(level==lvl,database==db,!is.na(.data[[metric]]))
 if(n_distinct(d$sample_type)<2) next
 key <- paste(lvl,db,metric,sep='_')
 kw[[key]] <- tibble(level=lvl,database=db,metric=metric,p=kruskal.test(d[[metric]]~d$sample_type)$p.value)
 p <- pairwise.wilcox.test(d[[metric]],d$sample_type,p.adjust.method='holm',exact=FALSE)$p.value
 pw[[key]] <- as.data.frame(as.table(p)) %>% filter(!is.na(Freq)) %>% transmute(level=lvl,database=db,metric=metric,group1=Var1,group2=Var2,p_holm=Freq)
}
write_csv(bind_rows(kw),'14_Kruskal_sensitivity');write_csv(bind_rows(pw),'15_Wilcoxon_sensitivity')
# Plot: 3 metrics in each database/rank, with actual points; no significance stars
# until model diagnostics and multiple-testing scope have been reviewed.
for(lvl in unique(alpha$level)) for(db in unique(alpha$database)){
 d <- alpha %>% filter(level==lvl,database==db) %>% pivot_longer(c(Observed,Shannon,Simpson),names_to='metric',values_to='value')
 d$metric <- factor(d$metric,levels=c('Observed','Shannon','Simpson'),labels=c('Observed richness','Shannon index','Simpson index (1-D)'))
 g <- ggplot(d,aes(sample_type,value,fill=sample_type)) + geom_boxplot(width=.65,alpha=.85,outlier.shape=NA,na.rm=TRUE) + geom_jitter(width=.14,height=0,size=1.5,alpha=.75,na.rm=TRUE) + facet_wrap(~metric,scales='free_y',nrow=1) + scale_fill_manual(values=palette,drop=FALSE) + labs(x='Sample type',y='Alpha diversity',title=paste(db,'—',lvl)) + theme_bw(base_size=11) + theme(legend.position='none',panel.grid.minor=element_blank(),strip.background=element_rect(fill='white'))
 ggsave(file.path(out,paste0('16_ALPHA_',lvl,'_',db,'.pdf')),g,width=11,height=4.2,device=cairo_pdf)
}
writeLines(c('FINAL V2: merged only; sample types Air/Pollen/Honey; separate database/rank inference.',
 'IMPORTANT: repeated qseqid and exact duplicates are audited but not automatically dropped.',
 'Species alpha uses species-assigned binomials only; genus alpha includes genus + species assignments.',
 'Missing alpha values indicate zero retained assignments, not ecological zero.',
 'Cross-database repeated measures are NOT treated as independent replicates.',
 'Review QC and diagnostics before reporting inferential results.',
 'Read-depth differences and sample date/hive clustering require sensitivity assessment before causal interpretation.'),file.path(out,'README_ANALYSIS.txt'))
message('Completed: ',normalizePath(out))

list(tsv = input_tsv, metadata = input_metadata)
})

local({
# ALPHA DIVERSITY | MODEL VALIDATION
# Inputs: 07_all_alpha_values.csv and optionally 10_model_omnibus.csv.
options(stringsAsFactors=FALSE)
input_dir <- 'ALPHA_FINAL_V2'
if(!file.exists(file.path(input_dir,'07_all_alpha_values.csv')) && file.exists('07_all_alpha_values.csv')) input_dir <- '.'
out <- 'ALPHA_VALIDATION_V3'; dir.create(out,showWarnings=FALSE,recursive=TRUE)
needed <- c('dplyr','readr','ggplot2','glmmTMB','DHARMa','sandwich','lmtest','car','tidyr')
missing <- needed[!vapply(needed,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop('Install packages: install.packages(c(',paste(shQuote(missing),collapse=','),'))')
library(dplyr); library(ggplot2)
set.seed(20261026)
write_csv <- function(x,name) readr::write_csv(x,file.path(out,paste0(name,'.csv')))
pal <- c(Air='#4C9BE8',Pollen='#E78AC3',Honey='#F2A93B')
a <- readr::read_csv(file.path(input_dir,'07_all_alpha_values.csv'),show_col_types=FALSE) %>%
 mutate(sample_type=factor(sample_type,levels=names(pal)),database=as.character(database),level=as.character(level))
stopifnot(all(c('database','sample','sample_type','level','Observed','Shannon','Simpson','total_reads') %in% names(a)))
stopifnot(!anyDuplicated(a[c('database','sample','level')]))
stopifnot(all(is.na(a$total_reads) | a$total_reads>=0))
old_path <- file.path(input_dir,'10_model_omnibus.csv')
old <- if(file.exists(old_path)) readr::read_csv(old_path,show_col_types=FALSE) else tibble()
# HC3 covariance; joint 2-df robust Wald F test, and 3 Holm-adjusted contrasts.
robust_lm <- function(d,metric){
 f <- lm(reformulate('sample_type',metric),data=d)
 V <- sandwich::vcovHC(f,type='HC3')
 co <- coef(f); idx <- grep('^sample_type',names(co)); B <- co[idx]; S <- V[idx,idx,drop=FALSE]
 W <- as.numeric(t(B)%*%solve(S,B)); p <- pf(W/length(idx),length(idx),df.residual(f),lower.tail=FALSE)
 lev <- levels(droplevels(d$sample_type)); nd <- data.frame(sample_type=factor(lev,levels=levels(d$sample_type)))
 X <- model.matrix(delete.response(terms(f)),nd,contrasts.arg=f$contrasts)
 pairs <- combn(seq_along(lev),2,simplify=FALSE)
 ct <- lapply(pairs,function(ix){z <- X[ix[1],]-X[ix[2],]; est <- as.numeric(z%*%co); se <- sqrt(as.numeric(t(z)%*%V%*%z));
  tibble(comparison=paste(lev[ix],collapse=' - '),estimate=est,se=se,statistic=est/se,p_raw=2*pt(-abs(est/se),df.residual(f)))}) %>% bind_rows() %>% mutate(p_holm=p.adjust(p_raw,'holm'))
 list(fit=f,omnibus=p,contrasts=ct,V=V)
}
results <- list(); posthoc <- list(); diagnostics <- list(); errors <- list(); depth <- list()
for(lvl in c('genus','species')) for(db in c('ENA','ITS2','Sanger')){
 d <- a %>% filter(level==lvl,database==db,!is.na(sample_type))
 if(nrow(d)<15) next
 # Read depth is assignment-retained reads, NOT raw sequencing depth. This is an association check only.
 for(metric in c('Observed','Shannon','Simpson')){
  dd <- d %>% filter(is.finite(.data[[metric]]),is.finite(total_reads),total_reads>0)
  key <- paste(lvl,db,metric,sep='_')
  if(nrow(dd)<15) next
  spearman <- suppressWarnings(cor.test(dd[[metric]],log10(dd$total_reads),method='spearman',exact=FALSE))
  depth[[key]] <- tibble(level=lvl,database=db,metric=metric,n=nrow(dd),spearman_rho=unname(spearman$estimate),spearman_p=spearman$p.value,min_retained_reads=min(dd$total_reads),max_retained_reads=max(dd$total_reads))
  # Depth-adjusted sensitivity, not a substitute for coverage-standardized richness.
  tryCatch({
   if(metric=='Observed'){
    fam <- if(db=='Sanger') 'compois' else 'nbinom2'
    fit <- glmmTMB::glmmTMB(Observed~sample_type+log(total_reads),data=dd,family=if(fam=='compois') glmmTMB::compois(link='log') else glmmTMB::nbinom2(link='log'))
    null <- update(fit,.~.-sample_type)
    lrt <- anova(null,fit)
    p <- as.numeric(lrt$`Pr(>Chisq)`[2])
    diagnostics[[paste0(key,'_depth')]] <- tibble(level=lvl,database=db,metric=metric,model=paste0(fam,'_depth'),test='AIC',value=AIC(fit))
    results[[paste0(key,'_depth')]] <- tibble(level=lvl,database=db,metric=metric,model=paste0(fam,'_depth'),n=nrow(dd),omnibus_p=p,notes='LRT sample_type given log retained reads; sensitivity only')
   } else {
    f <- lm(reformulate(c('sample_type','log(total_reads)'),metric),data=dd)
    V <- sandwich::vcovHC(f,type='HC3'); idx <- grep('^sample_type',names(coef(f))); b <- coef(f)[idx]
    w <- as.numeric(t(b)%*%solve(V[idx,idx,drop=FALSE],b)); p <- pf(w/length(idx),length(idx),df.residual(f),lower.tail=FALSE)
    results[[paste0(key,'_depth')]] <- tibble(level=lvl,database=db,metric=metric,model='Gaussian_HC3_depth',n=nrow(dd),omnibus_p=p,notes='HC3 joint F, log retained reads covariate; sensitivity only')
   }
  },error=function(e) errors[[paste0(key,'_depth')]] <<- tibble(level=lvl,database=db,metric=metric,stage='depth',error=conditionMessage(e)))
 }
 if(db != 'Sanger') next
 # Sanger Observed: compare Poisson vs COM-Poisson, including simulation diagnostics.
 tryCatch({
  pfit <- glm(Observed~sample_type,data=d,family=poisson())
  cmp <- glmmTMB::glmmTMB(Observed~sample_type,data=d,family=glmmTMB::compois(link='log'))
  cmp0 <- update(cmp,.~1)
  p <- as.numeric(anova(cmp0,cmp)$`Pr(>Chisq)`[2]);
  for(nm in c('Poisson','COMPoisson')){
   fit <- if(nm=='Poisson') pfit else cmp
   sim <- DHARMa::simulateResiduals(fit,n=1000,plot=FALSE)
   tests <- c(uniformity=DHARMa::testUniformity(sim,plot=FALSE)$p.value,dispersion=DHARMa::testDispersion(sim,plot=FALSE)$p.value,outliers=DHARMa::testOutliers(sim,plot=FALSE)$p.value)
   diagnostics[[paste(lvl,nm)]] <- tibble(level=lvl,database='Sanger',metric='Observed',model=nm,test=c(names(tests),'AIC'),value=c(unname(tests),AIC(fit)))
   grDevices::pdf(file.path(out,paste0('01_DHARMa_',lvl,'_Sanger_',nm,'.pdf')),width=9,height=5)
   plot(sim); grDevices::dev.off()
  }
  results[[paste0(lvl,'_Sanger_Observed')]] <- tibble(level=lvl,database='Sanger',metric='Observed',model='COMPoisson',n=nrow(d),omnibus_p=p,notes='Likelihood ratio test versus intercept-only COM-Poisson')
  # Link-scale estimates and Wald intervals, Holm-adjusted across the 3 comparisons.
  cf <- glmmTMB::fixef(cmp)$cond; V <- as.matrix(stats::vcov(cmp)$cond)
  X <- model.matrix(~sample_type,data.frame(sample_type=factor(names(pal),levels=names(pal))))
  pair <- combn(1:3,2,simplify=FALSE)
  tab <- bind_rows(lapply(pair,function(ix){z <- X[ix[1],]-X[ix[2],]; est <- as.numeric(z%*%cf); se <- sqrt(as.numeric(t(z)%*%V%*%z));
    tibble(comparison=paste(names(pal)[ix],collapse=' - '),log_ratio=est,se=se,rate_ratio=exp(est),CI_low=exp(est-1.96*se),CI_high=exp(est+1.96*se),p_raw=2*pnorm(-abs(est/se)))})) %>% mutate(p_holm=p.adjust(p_raw,'holm'),level=lvl,database='Sanger',metric='Observed',model='COMPoisson')
  posthoc[[paste0(lvl,'_cmp')]] <- tab
 },error=function(e) errors[[paste0(lvl,'_cmp')]] <<- tibble(level=lvl,database='Sanger',metric='Observed',stage='COMPoisson',error=conditionMessage(e)))
 # Sanger Shannon: HC3 robust Gaussian; graphical checks.
 tryCatch({
  obj <- robust_lm(d,'Shannon')
  results[[paste0(lvl,'_shannon')]] <- tibble(level=lvl,database='Sanger',metric='Shannon',model='Gaussian_HC3',n=nrow(d),omnibus_p=obj$omnibus,notes='HC3 joint Wald F test')
  posthoc[[paste0(lvl,'_shannon')]] <- obj$contrasts %>% mutate(level=lvl,database='Sanger',metric='Shannon',model='Gaussian_HC3')
  f <- obj$fit
  diagnostics[[paste0(lvl,'_shannon')]] <- tibble(level=lvl,database='Sanger',metric='Shannon',model='Gaussian_HC3',test='Shapiro_residuals',value=shapiro.test(residuals(f))$p.value)
  grDevices::pdf(file.path(out,paste0('02_Gaussian_HC3_',lvl,'_Sanger_Shannon.pdf')),width=9,height=4.5)
  par(mfrow=c(1,2));plot(fitted(f),residuals(f),xlab='Fitted',ylab='Residual');abline(h=0,lty=2);qqnorm(residuals(f));qqline(residuals(f));dev.off()
 },error=function(e) errors[[paste0(lvl,'_shannon')]] <<- tibble(level=lvl,database='Sanger',metric='Shannon',stage='HC3',error=conditionMessage(e)))
}
write_csv(bind_rows(results),'01_model_validation_omnibus')
write_csv(bind_rows(posthoc),'02_model_validation_posthoc_Holm')
write_csv(bind_rows(diagnostics),'03_model_validation_diagnostics')
write_csv(bind_rows(depth),'04_retained_read_depth_associations')
write_csv(bind_rows(errors),'05_validation_errors')
if(nrow(old)){
 comparison <- bind_rows(results) %>% left_join(old %>% select(level,database,metric,old_family=family,old_p=omnibus_p),by=c('level','database','metric'))
 write_csv(comparison,'06_old_vs_validation_models')
}
# Scatter panels: descriptive read-depth sensitivity, not a causal interpretation.
plotdata <- a %>% filter(is.finite(total_reads),total_reads>0) %>% tidyr::pivot_longer(c(Observed,Shannon,Simpson),names_to='metric',values_to='value')
for(lvl in c('genus','species')){
 g <- ggplot(filter(plotdata,level==lvl),aes(x=total_reads,y=value,color=sample_type))+
  geom_point(alpha=.65,size=1.2)+scale_x_log10()+scale_color_manual(values=pal)+
  facet_grid(metric~database,scales='free_y')+theme_bw(base_size=10)+
  labs(title=paste('Retained assigned reads and alpha diversity:',lvl),x='Retained assigned reads (log10)',y='Alpha diversity',color='Sample type')
 ggsave(file.path(out,paste0('03_read_depth_',lvl,'.pdf')),g,width=10,height=8,device='pdf')
}
writeLines(c('V3: Model validation, based on V2 07_all_alpha_values.csv; V2 is not modified.',
 'COM-Poisson replaces the inadequate Sanger Poisson candidate only if simulation diagnostics support fit.',
 'Gaussian HC3 uses heteroskedasticity-consistent inference; it does not repair nonnormal residuals.',
 'Retained assigned read counts are not raw sequencing depth. Adjustment is sensitivity, not rarefaction or coverage standardization.',
 'COM-Poisson Wald pairwise intervals are asymptotic. Interpret carefully.',
 'V3 does not audit upstream qseqid/duplicate abundance semantics or sample date/hive confounding.',
 'Omnibus p values across multiple metrics/databases are not family-wise adjusted.'),file.path(out,'README_VALIDATION.txt'))
message('Validation finished. Results: ',normalizePath(out))

})

local({
alpha_input_tsv <- alpha_inputs$tsv
alpha_input_metadata <- alpha_inputs$metadata
# ALPHA DIVERSITY | standalone read-depth 
# Inputs: ALL_SAMPLES.tsv and metadata.xlsx
options(stringsAsFactors = FALSE)
input_tsv <- alpha_input_tsv
input_metadata <- alpha_input_metadata
out <- 'ALPHA_DEPTH_VALIDATION_V4'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
needed <- c('dplyr','tidyr','readr','readxl','ggplot2','vegan')
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) stop('Install missing packages: ',paste(missing,collapse=', '))
library(dplyr); library(tidyr); library(ggplot2)
set.seed(20261026)
pal <- c(Air='#4C9BE8',Pollen='#E78AC3',Honey='#F2A93B')
save_csv <- function(x, name) readr::write_csv(x,file.path(out,paste0(name,'.csv')))
raw <- readr::read_tsv(input_tsv,show_col_types=FALSE,progress=FALSE)
meta <- readxl::read_excel(input_metadata)
if ('Sample Type' %in% names(meta)) names(meta)[names(meta) == 'Sample Type'] <- 'Sample_type'
meta <- meta %>%
  transmute(sample=as.character(Sample),sample_type=as.character(Sample_type))
stopifnot(!anyDuplicated(meta$sample))
raw <- raw %>% filter(processing=='merged', sample %in% meta$sample,
                      sample_type %in% names(pal),kingdom=='Plantae',
                      taxonomic_rank %in% c('genus','species')) %>%
  mutate(abundance=as.numeric(abundance),
         genus_name=trimws(as.character(genus)),
         species_name=trimws(as.character(species)),
         genus_ok=!is.na(genus_name)&grepl('^[A-Z][A-Za-z-]+$',genus_name),
         species_ok=taxonomic_rank=='species' & !is.na(species_name) &
           grepl('^[A-Z][A-Za-z-]+ [a-z][a-z-]+$',species_name) & !grepl('[;|]',species_name))
stopifnot(all(is.finite(raw$abundance)),all(raw$abundance>=0))
# Match V2 assignment rules exactly. Do NOT silently remove duplicated source records.
# Their provenance remains an upstream QC dependency, not resolved by rarefaction.
q <- raw %>% group_by(database,sample) %>% summarise(
  rows=n(),missing_qseqid=sum(is.na(qseqid)|!nzchar(coalesce(qseqid,''))),
  exact_duplicate_rows=sum(duplicated(across(everything()))),.groups='drop')
save_csv(q,'00_source_QC')
results <- list(); within <- list(); rare <- list(); depth <- list(); dominance <- list(); errors <- list()
B <- 200L # repeated subsampling, uncertainty from read subsampling (not biological CI)
for(lvl in c('genus','species')) for(db in sort(unique(raw$database))){
  key <- paste(lvl,db,sep='_')
  x <- raw %>% filter(database==db,abundance>0)
  if(lvl=='genus') x <- x %>% filter(genus_ok) %>% mutate(taxon=genus_name)
  else x <- x %>% filter(species_ok) %>% mutate(taxon=species_name)
  x <- x %>% group_by(sample,taxon) %>% summarise(n=sum(abundance),.groups='drop')
  if(!nrow(x)) next
  mat <- xtabs(n~sample+taxon,data=x)
  mat <- as.matrix(mat)
  if(any(abs(mat-round(mat))>1e-8)) stop('Noninteger read abundances in ',key)
  storage.mode(mat) <- 'integer'
  totals <- rowSums(mat)
  if(any(totals<=0)) next
  samples <- tibble(sample=rownames(mat),total_reads=as.numeric(totals)) %>%
    left_join(meta,by='sample') %>% mutate(sample_type=factor(sample_type,levels=names(pal)))
  p <- sweep(mat,1,totals,'/')
  obs <- rowSums(mat>0)
  sh <- vegan::diversity(mat,index='shannon')
  si <- vegan::diversity(mat,index='simpson')
  # Singletons/doubletons in assigned read-count table; not a guarantee of sampling coverage.
  f1 <- rowSums(mat==1); f2 <- rowSums(mat==2)
  coverage <- ifelse(totals>0,1-f1/totals,NA_real_)
  dom <- apply(p,1,max)
  dat <- samples %>% mutate(level=lvl,database=db,Observed=as.numeric(obs),
    Shannon=as.numeric(sh),Simpson=as.numeric(si),top_taxon_fraction=as.numeric(dom),
    singleton_taxa=as.numeric(f1),doubleton_taxa=as.numeric(f2),
    good_coverage_approx=as.numeric(coverage),effective_Shannon=exp(Shannon))
  results[[key]] <- dat
  dominance[[key]] <- dat %>% select(level,database,sample,sample_type,total_reads,
    top_taxon_fraction,singleton_taxa,doubleton_taxa,good_coverage_approx,effective_Shannon)
  # Overall and within-sample-type Spearman associations; BH within 3 indices per group.
  for(group in c('ALL',names(pal))){
    d <- if(group=='ALL') dat else filter(dat,sample_type==group)
    for(metric in c('Observed','Shannon','Simpson','top_taxon_fraction','good_coverage_approx')){
      xx <- d[[metric]]; yy <- log10(d$total_reads)
      ok <- is.finite(xx)&is.finite(yy)
      test <- if(sum(ok)>=5 && length(unique(xx[ok]))>1 && length(unique(yy[ok]))>1)
        suppressWarnings(cor.test(xx[ok],yy[ok],method='spearman',exact=FALSE)) else NULL
      within[[paste(key,group,metric)]] <- tibble(level=lvl,database=db,group=group,
        metric=metric,n=sum(ok),rho=if(is.null(test)) NA_real_ else unname(test$estimate),
        p=if(is.null(test)) NA_real_ else test$p.value)
    }
  }
  # Equal-depth sensitivity: rarefy WITHOUT replacement, separately by db and rank.
  # Use minimum retained assigned reads; do not claim this equalizes sequencing depth or coverage.
  target <- min(totals)
  depth[[key]] <- tibble(level=lvl,database=db,n_samples=nrow(mat),
    min_reads=min(totals),median_reads=median(totals),max_reads=max(totals),
    target_assigned_reads=target,replicates=B,
    note=if(target<500) 'LOW DEPTH: interpret rarefied richness cautiously' else 'Read-count standardization only')
  if(target<2) next
  arr <- matrix(NA_real_,nrow=nrow(mat),ncol=3*B)
  colnames(arr) <- rep(c('Observed','Shannon','Simpson'),each=B)
  for(b in seq_len(B)){
    rr <- suppressWarnings(vegan::rrarefy(mat,sample=target)) # vegan warns for low counts; depth QC reports them
    arr[,b] <- rowSums(rr>0)
    arr[,B+b] <- vegan::diversity(rr,index='shannon')
    arr[,2*B+b] <- vegan::diversity(rr,index='simpson')
  }
  for(j in seq_along(c('Observed','Shannon','Simpson'))){
    metric <- c('Observed','Shannon','Simpson')[j]
    sub <- arr[,((j-1)*B+1):(j*B),drop=FALSE]
    raw_values <- dat[[metric]]
    rare[[paste(key,metric)]] <- samples %>% mutate(level=lvl,database=db,metric=.env$metric,
      target_reads=target,B=B,raw_value=raw_values,
      rarefied_mean=rowMeans(sub),rarefied_sd=apply(sub,1,sd),
      rarefied_q025=apply(sub,1,quantile,probs=.025),
      rarefied_q975=apply(sub,1,quantile,probs=.975))
  }
}
alpha <- bind_rows(results)
correlations <- bind_rows(within) %>% group_by(level,database,group) %>%
  mutate(p_BH_within_group=p.adjust(p,method='BH')) %>% ungroup()
rare_tab <- bind_rows(rare)
save_csv(alpha,'01_alpha_recomputed')
save_csv(correlations,'02_within_type_spearman')
save_csv(bind_rows(dominance),'03_dominance_and_coverage_QC')
save_csv(bind_rows(depth),'04_rarefaction_depths')
save_csv(rare_tab,'05_repeated_rarefaction_per_sample')
# Omnibus and Holm pairwise tests: sensitivity only, on per-sample rarefaction means.
# Averages over subsamples are NOT independent biological replicates.
tests <- list(); pairs <- list()
for(lvl in unique(rare_tab$level)) for(db in unique(rare_tab$database)) for(metric in c('Observed','Shannon','Simpson')){
 d <- rare_tab %>% filter(level==lvl,database==db,.data$metric==.env$metric,!is.na(sample_type))
 if(n_distinct(d$sample_type)!=3) next
 kw <- kruskal.test(rarefied_mean~sample_type,data=d)
 tests[[paste(lvl,db,metric)]] <- tibble(level=lvl,database=db,metric=metric,
   n=nrow(d),method='Kruskal_Wallis_rarefied_mean',statistic=unname(kw$statistic),p=kw$p.value)
 pw <- pairwise.wilcox.test(d$rarefied_mean,d$sample_type,p.adjust.method='holm',exact=FALSE)
 pairs[[paste(lvl,db,metric)]] <- as.data.frame(as.table(pw$p.value)) %>%
   transmute(level=lvl,database=db,metric=metric,group1=as.character(Var1),
     group2=as.character(Var2),p_holm=Freq) %>% filter(!is.na(p_holm))
}
save_csv(bind_rows(tests),'06_rarefied_Kruskal_sensitivity')
save_csv(bind_rows(pairs),'07_rarefied_pairwise_Holm_sensitivity')
# PDF figures, fixed sample-type colors.
for(lvl in c('genus','species')){
 d <- alpha %>% filter(level==lvl) %>% pivot_longer(c(Observed,Shannon,Simpson),names_to='metric',values_to='value')
 g <- ggplot(d,aes(x=total_reads,y=value,color=sample_type))+
   geom_point(alpha=.8,size=1.7)+scale_x_log10()+scale_color_manual(values=pal)+
   facet_grid(metric~database,scales='free_y')+theme_bw(base_size=11)+
   labs(x='Retained assigned reads (log10)',y='Alpha diversity',color='Sample type',
        title=paste('Within-type read-depth patterns:',lvl))
 ggsave(file.path(out,paste0('08_depth_scatter_',lvl,'.pdf')),g,width=11,height=8,device='pdf')
 d2 <- rare_tab %>% filter(level==lvl) %>% pivot_longer(c(raw_value,rarefied_mean),
   names_to='condition',values_to='value') %>%
   mutate(condition=factor(condition,levels=c('raw_value','rarefied_mean'),labels=c('Original','Equal assigned reads')))
 g2 <- ggplot(d2,aes(x=sample_type,y=value,fill=sample_type))+
   geom_boxplot(outlier.shape=NA,alpha=.75,width=.62)+
   geom_jitter(width=.12,height=0,size=1.2,alpha=.7)+
   scale_fill_manual(values=pal)+facet_grid(metric~database+condition,scales='free_y')+
   theme_bw(base_size=9)+theme(legend.position='none',axis.text.x=element_text(angle=45,hjust=1))+
   labs(x=NULL,y='Alpha diversity',title=paste('Original versus repeated subsampling:',lvl))
 ggsave(file.path(out,paste0('09_original_vs_rarefied_',lvl,'.pdf')),g2,width=15,height=8,device='pdf')
 d3 <- alpha %>% filter(level==lvl)
 g3 <- ggplot(d3,aes(x=total_reads,y=top_taxon_fraction,color=sample_type))+
   geom_point(size=1.8,alpha=.8)+scale_x_log10()+scale_color_manual(values=pal)+
   facet_wrap(~database)+theme_bw(base_size=11)+
   labs(x='Retained assigned reads (log10)',y='Largest taxon relative abundance',color='Sample type',
        title=paste('Dominance and assigned reads:',lvl))
 ggsave(file.path(out,paste0('10_dominance_',lvl,'.pdf')),g3,width=10,height=4.5,device='pdf')
}
writeLines(c(
 'V4: standalone, merged-only, same genus/species taxonomic filters as V2.',
 'Outputs are sensitivity checks, not a replacement for primary inferential models.',
 'Read counts represent retained assigned abundance, NOT raw sequencing depth.',
 'Good coverage 1-f1/N is an approximate descriptive indicator; it is not coverage-based rarefaction.',
 'Repeated rarefaction without replacement at minimum assigned read count, 200 draws.',
 'Rarefaction subsamples are not independent biological replicates; inference uses one mean per biological sample.',
 'If minimum depth is low, rarefaction can discard substantial information.',
 'Source exact duplicates and abundance provenance remain unresolved; see 00_source_QC.csv.',
 'Across-database measurements are repeated assignments, not independent biological samples.',
 'Taxon ranks and retained assignment rules can make genus/species depths differ.',
 'Kruskal and Wilcoxon sensitivity p values do not control across all 18 tests.',
 'Review sample type, sampling date and hive clustering before final thesis interpretation.'
),file.path(out,'README_V4.txt'))
message('V4 completed: ',normalizePath(out))

})
