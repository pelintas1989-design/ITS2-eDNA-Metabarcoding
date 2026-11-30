05_BETA_DIVERSITY

project_dir <- Sys.getenv("PHD_PROJECT_DIR", unset = "")
if (!nzchar(project_dir)) {
  local_dir <- file.path(Sys.getenv("USERPROFILE"), "OneDrive", "Belgeler", "PhD")
  project_dir <- if (dir.exists(local_dir)) local_dir else getwd()
}
input_file <- file.path(project_dir, "ALL_SAMPLES.tsv")
metadata_file <- file.path(project_dir, "metadata.xlsx")
output_dir <- file.path(project_dir, "R_ANALYSIS", "05_BETA_DIVERSITY")
seed <- 123L
nperm <- 9999L
nmds_trymax <- 200L
# Date-stratified permutations are the primary design, provided date strata
# permit exchangeability. Unrestricted tests are reported as SENSITIVITY only.
`%||%` <- function(a,b) if(is.null(a)) b else a
set.seed(seed)

pkgs <- c("dplyr","tidyr","readr","readxl","ggplot2","vegan","permute","ape","patchwork")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing_pkgs)) stop("Install packages: ",paste(missing_pkgs,collapse=", "))
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(vegan)
})
if(!file.exists(input_file) || !file.exists(metadata_file))
  stop("Missing V4 or metadata file. Check paths at top of script.")
csv_dir <- file.path(output_dir,"CSV")
pdf_dir <- file.path(output_dir,"FIGURES_PDF")
dir.create(csv_dir, recursive=TRUE, showWarnings=FALSE)
dir.create(pdf_dir, recursive=TRUE, showWarnings=FALSE)
save_csv <- function(x,name) readr::write_csv(x,file.path(csv_dir,name),na="")
dbs <- c("ENA","ITS2","Sanger")
groups <- c("Air","Pollen","Honey")
colors <- c(Air="#4C9BE8",Pollen="#E78AC3",Honey="#F2A93B")
valid_taxon <- function(x) !is.na(x) & nzchar(trimws(x)) &
  !(tolower(trimws(x)) %in% c("na","unknown","unassigned","unclassified",
                              "unidentified","none","null"))
# Metadata: one row per sample; exact mapping to V4 sample IDs.
meta_raw <- readxl::read_excel(metadata_file)
find_col <- function(pattern) {
  i <- grep(pattern,names(meta_raw),ignore.case=TRUE)
  if(length(i)!=1) stop("Metadata column ambiguous/missing: ",pattern)
  i
}
meta <- tibble(
  sample=trimws(as.character(meta_raw[[find_col("^sample$")]])),
  sample_type=trimws(as.character(meta_raw[[find_col("^sample[ ._]*type$")]])),
  date=as.Date(meta_raw[[find_col("^date$")]])
)
if(anyNA(meta$sample) || anyNA(meta$date) ||
   anyDuplicated(meta$sample) || any(!meta$sample_type %in% groups))
  stop("Invalid/duplicated metadata sample, type, or date")
raw <- readr::read_tsv(input_file,show_col_types=FALSE,progress=FALSE)
required <- c("sample","sample_type","database","processing","read",
              "taxonomic_rank","species","genus","abundance")
if(length(setdiff(required,names(raw))))
  stop("Missing V4 columns: ",paste(setdiff(required,names(raw)),collapse=", "))
raw <- raw %>%
  mutate(across(all_of(setdiff(required,"abundance")),as.character),
         abundance=suppressWarnings(as.numeric(abundance))) %>%
  filter(processing=="merged",read=="merged",database %in% dbs,
         sample_type %in% groups, !is.na(sample),is.finite(abundance),
         abundance>0)
if(!nrow(raw)) stop("No merged records with positive abundance")
manifest <- raw %>% distinct(database,sample,sample_type) %>%
  left_join(meta,by="sample",suffix=c("_v4","_meta"))
if(anyNA(manifest$date) ||
   any(manifest$sample_type_v4!=manifest$sample_type_meta))
  stop("V4 sample labels and metadata do not match")
if(anyDuplicated(manifest[c("database","sample")]))
  stop("Duplicated database/sample in manifest")
save_csv(manifest,"01_metadata_matching_QC.csv")

prepare_rank <- function(rank) {
  x <- if(rank=="Species") raw %>%
    filter(taxonomic_rank=="species") %>% mutate(taxon=trimws(species))
  else raw %>% filter(taxonomic_rank %in% c("species","genus")) %>%
    mutate(taxon=trimws(genus))
  x %>% filter(valid_taxon(taxon)) %>%
    group_by(database,sample,sample_type,taxon) %>%
    summarise(abundance=sum(abundance),.groups="drop")
}
# Permutation scheme: blocks never shuffled between sampling dates.
# Restriction only valid if group labels can exchange within at least some dates.
permutation_info <- function(meta_db) {
  by_date <- meta_db %>% count(date,sample_type,name="n")
  exchangeable_dates <- by_date %>% group_by(date) %>%
    summarise(n_types=n_distinct(sample_type),n_samples=sum(n),.groups="drop")
  list(n_dates=nrow(exchangeable_dates),
       n_mixed_dates=sum(exchangeable_dates$n_types>=2),
       n_samples_mixed=sum(exchangeable_dates$n_samples[
         exchangeable_dates$n_types>=2]))
}
make_perm <- function(m) permute::how(nperm=nperm,
                                      blocks=as.factor(m$date))
get_adonis <- function(dst,m,perms,scheme) {
  fit <- vegan::adonis2(dst~sample_type,data=m,permutations=perms)
  a <- as.data.frame(fit)
  tibble(Df=a$Df[1],SumOfSqs=a$SumOfSqs[1],R2=a$R2[1],
         F=a$F[1],p_value=a[["Pr(>F)"]][1],
         permutation_scheme=scheme)
}
get_pair <- function(dst,m,g1,g2,scheme) {
  keep <- as.character(m$sample_type) %in% c(g1,g2)
  mp <- droplevels(m[keep,,drop=FALSE])
  if(n_distinct(mp$sample_type)<2 || nrow(mp)<4) return(NULL)
  dp <- as.dist(as.matrix(dst)[keep,keep,drop=FALSE])
  inf <- permutation_info(mp)
  if(scheme=="within_date" && inf$n_mixed_dates==0) return(NULL)
  perm <- if(scheme=="within_date") make_perm(mp) else nperm
  z <- tryCatch(get_adonis(dp,mp,perm,scheme),error=function(e) NULL)
  if(is.null(z)) return(NULL)
  mutate(z,contrast=paste(g1,"vs",g2),group1=g1,group2=g2,
         n_group1=sum(mp$sample_type==g1),
         n_group2=sum(mp$sample_type==g2),
         n_mixed_dates=inf$n_mixed_dates,.before=1)
}
# Collect results once, then save once.
tables <- list(coverage=list(),matrices=list(),stress=list(),coordinates=list(),
               global=list(),pairs=list(),disp=list(),disp_pairs=list(),
               permutations=list(),ordination_qc=list(),
               pcoa_coordinates=list(),pcoa_variance=list(),pcoa_qc=list())
plot_data <- list()
pcoa_plot_data <- list()
for(rank in c("Species","Genus")) {
  long <- prepare_rank(rank)
  if(!nrow(long)) stop("No valid taxa for ",rank)
  for(db in dbs) {
    cat("\nProcessing: ",rank," / ",db,"\n",sep="")
    md <- manifest %>% filter(database==db) %>%
      transmute(sample,sample_type=sample_type_v4,date) %>%
      arrange(sample)
    db_long <- long %>% filter(database==db)
    wide <- db_long %>% select(sample,taxon,abundance) %>%
      tidyr::pivot_wider(names_from=taxon,values_from=abundance,values_fill=0)
    valid <- intersect(md$sample,wide$sample)
    missing_samples <- setdiff(md$sample,valid)
    tables$coverage[[length(tables$coverage)+1]] <-
      tibble(rank=rank,database=db,n_metadata_samples=nrow(md),
             n_valid_samples=length(valid),n_without_rank_assignment=length(missing_samples),
             missing_sample_ids=paste(missing_samples,collapse=";"))
    if(length(valid)<6) {
      warning("Skipping ",rank," ",db,": fewer than 6 assigned samples")
      next
    }
    md <- md[match(valid,md$sample),,drop=FALSE]
    wide <- wide[match(valid,wide$sample),,drop=FALSE]
    mat <- as.matrix(wide[,setdiff(names(wide),"sample"),drop=FALSE])
    storage.mode(mat)<-"numeric"
    rownames(mat)<-wide$sample
    if(any(rowSums(mat)<=0) || any(!is.finite(mat))) stop("Invalid matrix")
    rel <- sweep(mat,1,rowSums(mat),"/")
    pa <- (mat>0)*1L
    stopifnot(all(abs(rowSums(rel)-1)<1e-8),identical(rownames(rel),md$sample))
    for(kind in c("relative","presence_absence")) {
      mm <- if(kind=="relative") rel else pa
      save_csv(tibble(sample=rownames(mm)) %>% bind_cols(as_tibble(mm,.name_repair="minimal")),
               paste0("02_",tolower(rank),"_",db,"_",kind,"_matrix.csv"))
    }
    tables$matrices[[length(tables$matrices)+1]] <-
      tibble(rank=rank,database=db,n_samples=nrow(mat),n_taxa=ncol(mat),
             min_relative_sum=min(rowSums(rel)),max_relative_sum=max(rowSums(rel)),
             zero_sum_samples=sum(rowSums(mat)==0))
    md$sample_type <- factor(md$sample_type,levels=groups)
    pi <- permutation_info(md)
    tables$permutations[[length(tables$permutations)+1]] <-
      tibble(rank=rank,database=db,n_dates=pi$n_dates,
             n_mixed_dates=pi$n_mixed_dates,n_samples_mixed=pi$n_samples_mixed,
             primary_permutation_feasible=pi$n_mixed_dates>0)
    dists <- list(Bray_Curtis=vegan::vegdist(rel,method="bray"),
                  Jaccard=vegan::vegdist(pa,method="jaccard",binary=TRUE))
    for(dist_name in names(dists)) {
      dst <- dists[[dist_name]]
      label <- paste(rank,db,dist_name,sep="_")
      if(dist_name=="Bray_Curtis") {
      # Original PCoA: Bray-Curtis only, stats::cmdscale(add=TRUE).
      # PCoA of the same dissimilarity matrix; Cailliez correction makes
      # negative eigenvalues non-negative for non-Euclidean distances.
      pco <- tryCatch(stats::cmdscale(dst,k=2,eig=TRUE,add=TRUE),
                      error=function(e) {warning(label,": PCoA ",conditionMessage(e));NULL})
      if(!is.null(pco)) {
        eig <- pco$eig
        pos <- eig[eig > 1e-10]
        explained <- if(length(pos)) 100 * pos/sum(pos) else numeric(0)
        xy <- as.data.frame(pco$points)
        if(ncol(xy)<2) xy$V2 <- 0
        colnames(xy)[1:2] <- c("PCoA1","PCoA2")
        xy$sample <- rownames(pco$points)
        xy <- xy %>% left_join(md,by="sample") %>%
          mutate(rank=rank,database=db,distance=dist_name,.before=1)
        tables$pcoa_coordinates[[label]] <- xy
        tables$pcoa_variance[[label]] <- tibble(
          rank=rank,database=db,distance=dist_name,
          axis=seq_along(eig),eigenvalue=as.numeric(eig),
          explained_percent=ifelse(eig>1e-10,100*eig/sum(pos),0),
          correction="Cailliez (cmdscale add=TRUE)")
        tables$pcoa_qc[[label]] <- tibble(
          rank=rank,database=db,distance=dist_name,n_samples=nrow(xy),
          n_positive_eigenvalues=length(pos),
          axis1_explained_percent=if(length(explained)>=1) explained[1] else NA_real_,
          axis2_explained_percent=if(length(explained)>=2) explained[2] else NA_real_,
          correction_constant=as.numeric(pco$ac),
          negative_eigenvalues=sum(eig < -1e-8))
        pcoa_plot_data[[label]] <- xy
      }
      }
      set.seed(seed)
      ord <- tryCatch(vegan::metaMDS(dst,k=2,trymax=nmds_trymax,
                         autotransform=FALSE,trace=FALSE),
                      error=function(e) {warning(label,": NMDS ",conditionMessage(e));NULL})
      if(!is.null(ord)) {
        coords <- as.data.frame(vegan::scores(ord,display="sites"))
        coords$sample <- rownames(coords)
        coords <- coords %>% left_join(md,by="sample") %>%
          mutate(rank=rank,database=db,distance=dist_name,.before=1)
        tables$coordinates[[label]] <- coords
        tables$stress[[label]] <- tibble(rank=rank,database=db,distance=dist_name,
                                        stress=ord$stress,n_samples=nrow(coords))
        tables$ordination_qc[[label]] <- tibble(
          rank=rank,database=db,distance=dist_name,
          stress=ord$stress,stress_warning=ord$stress>=0.2,
          converged=ord$converged %||% NA)
        plot_data[[label]] <- coords
      }
      for(scheme in c("within_date","unrestricted_sensitivity")) {
        if(scheme=="within_date" && pi$n_mixed_dates==0) {
          warning(label,": no mixed-date strata; restricted PERMANOVA not estimable")
          next
        }
        set.seed(seed)
        perms <- if(scheme=="within_date") make_perm(md) else nperm
        glob <- tryCatch(get_adonis(dst,md,perms,scheme),
                         error=function(e){warning(label,": ",conditionMessage(e));NULL})
        if(!is.null(glob)) tables$global[[paste(label,scheme)]] <-
          mutate(glob,rank=rank,database=db,distance=dist_name,.before=1)
        for(pair in combn(groups,2,simplify=FALSE)) {
          set.seed(seed)
          pw <- get_pair(dst,md,pair[1],pair[2],scheme)
          if(!is.null(pw)) tables$pairs[[paste(label,scheme,pair[1],pair[2])]] <-
            mutate(pw,rank=rank,database=db,distance=dist_name,.before=1)
        }
      }
      bd <- tryCatch(vegan::betadisper(dst,md$sample_type,bias.adjust=TRUE),
                     error=function(e){warning(label,": PERMDISP ",conditionMessage(e));NULL})
      if(!is.null(bd)) {
        # Same within-date restriction for permutation test; distances to centroids
        # are descriptive even when no valid restricted permutations exist.
        if(pi$n_mixed_dates>0) {
          set.seed(seed)
          bt <- tryCatch(vegan::permutest(bd,permutations=make_perm(md)),
                         error=function(e) NULL)
          if(!is.null(bt)) {
            tab <- as.data.frame(bt$tab)
            tables$disp[[label]] <- tibble(
              rank=rank,database=db,distance=dist_name,
              F=tab[["F"]][1],p_value=tab[["Pr(>F)"]][1],
              permutation_scheme="within_date")
          }
        }
        set.seed(seed)
        bt_un <- tryCatch(vegan::permutest(bd,permutations=nperm),
                          error=function(e) NULL)
        if(!is.null(bt_un)) {
          tab <- as.data.frame(bt_un$tab)
          tables$disp[[paste0(label,"_sensitivity")]] <- tibble(
            rank=rank,database=db,distance=dist_name,
            F=tab[["F"]][1],p_value=tab[["Pr(>F)"]][1],
            permutation_scheme="unrestricted_sensitivity")
        }
        # TukeyHSD is an approximate parametric comparison, reported separately.
        tuk <- tryCatch(as.data.frame(TukeyHSD(bd)$group),error=function(e) NULL)
        if(!is.null(tuk)) {
          tuk$contrast <- rownames(tuk)
          tables$disp_pairs[[label]] <- mutate(as_tibble(tuk),
                  rank=rank,database=db,distance=dist_name,.before=1)
        }
      }
    }
  }
}
# Save tables; include headers even for empty result families via notice CSV.
output_names <- c(coverage="03_rank_coverage_QC.csv",
                  matrices="04_beta_matrix_QC.csv",
                  permutations="05_permutation_design_QC.csv",
                  stress="06_NMDS_stress.csv",
                  coordinates="07_NMDS_coordinates.csv",
                  global="08_GLOBAL_PERMANOVA.csv",
                  pairs="09_PAIRWISE_PERMANOVA_BH.csv",
                  disp="10_PERMDISP_global.csv",
                  disp_pairs="11_PERMDISP_Tukey_approximate.csv",
                  ordination_qc="12_ordination_QC.csv",
                  pcoa_coordinates="13_PCoA_coordinates.csv",
                  pcoa_variance="14_PCoA_variance_explained.csv",
                  pcoa_qc="15_PCoA_QC.csv")
for(nm in names(output_names)) {
  x <- dplyr::bind_rows(tables[[nm]])
  if(nm=="pairs" && nrow(x)) x <- x %>%
    group_by(rank,database,distance,permutation_scheme) %>%
    mutate(q_BH=p.adjust(p_value,method="BH")) %>% ungroup()
  if(!nrow(x)) x <- tibble(note="No estimable results for this table")
  save_csv(x,output_names[[nm]])
}
if(length(plot_data)) {
  coords <- bind_rows(plot_data)
  coords$sample_type <- factor(coords$sample_type,levels=groups)
  coords$database <- factor(coords$database,levels=dbs)
  coords$distance <- factor(coords$distance,levels=c("Bray_Curtis","Jaccard"))
  for(rank in c("Species","Genus")) {
    for(dist_name in c("Bray_Curtis","Jaccard","Both")) {
      dd <- coords %>% filter(.data$rank==.env$rank)
      if(dist_name!="Both") dd <- dd %>% filter(.data$distance==.env$dist_name)
      if(!nrow(dd)) next
      p <- ggplot(dd,aes(NMDS1,NMDS2,color=sample_type)) +
        geom_point(size=2.1,alpha=.83) +
        stat_ellipse(aes(group=sample_type),type="t",level=.95,
                     linewidth=.55,show.legend=FALSE,na.rm=TRUE) +
        scale_color_manual(values=colors,drop=FALSE) +
        labs(title=paste(rank,"beta diversity"),
             subtitle="Merged ITS2 metabarcoding | independently ordinated panels",
             color="Sample type",x="NMDS1",y="NMDS2") +
        theme_classic(base_size=11) +
        theme(strip.text=element_text(face="bold"),
              legend.position="bottom",plot.title=element_text(face="bold"))
      if(dist_name=="Both") p <- p+facet_grid(distance~database,scales="free")
      else p <- p+facet_wrap(~database,nrow=1,scales="free")
      ggsave(file.path(pdf_dir,paste0(tolower(rank),"_",dist_name,"_NMDS.pdf")),
             p,width=if(dist_name=="Both") 12 else 11,
             height=if(dist_name=="Both") 8 else 5,device=cairo_pdf)
    }
  }
}
# PCoA figures: individual database panels and a three-database comparison.
# Convex hulls are descriptive envelopes, NOT confidence intervals.
if(length(pcoa_plot_data)) {
  pcoa_all <- dplyr::bind_rows(pcoa_plot_data)
  pcoa_all$sample_type <- factor(pcoa_all$sample_type,levels=groups)
  pcoa_all$database <- factor(pcoa_all$database,levels=dbs)
  pcoa_all$distance <- factor(pcoa_all$distance,levels=c("Bray_Curtis","Jaccard"))
  hull_data <- function(d) {
    d %>% group_by(database,distance,sample_type) %>%
      filter(n()>=3) %>%
      slice(chull(PCoA1,PCoA2)) %>% ungroup()
  }
  for(rank_name in c("Species","Genus")) {
    for(dist_name in c("Bray_Curtis")) {
      dd <- pcoa_all %>% filter(rank==rank_name,distance==dist_name)
      if(!nrow(dd)) next
      hulls <- hull_data(dd)
      p <- ggplot(dd,aes(PCoA1,PCoA2,color=sample_type)) +
        geom_polygon(data=hulls,aes(PCoA1,PCoA2,fill=sample_type,
                     group=interaction(database,sample_type)),
                     inherit.aes=FALSE,alpha=.16,color=NA) +
        geom_point(size=2.3,alpha=.85) +
        facet_wrap(~database,nrow=1,scales="free") +
        scale_color_manual(values=colors,drop=FALSE) +
        scale_fill_manual(values=colors,guide="none") +
        labs(title=paste("PCoA of plant",tolower(rank_name),"composition"),
             subtitle="Bray–Curtis dissimilarity; merged assignments",
             x="PCoA1",y="PCoA2",color="Sample type") +
        theme_classic(base_size=12) +
        theme(strip.text=element_text(face="bold"),
              plot.title=element_text(face="bold"),legend.position="bottom")
      ggsave(file.path(pdf_dir,paste0(tolower(rank_name),"_",dist_name,
             "_PCoA_convex_hulls.pdf")),p,width=12,height=5.6,device=cairo_pdf)
      for(db_name in dbs) {
        one <- dd %>% filter(database==db_name)
        if(!nrow(one)) next
        h <- hull_data(one)
        p1 <- ggplot(one,aes(PCoA1,PCoA2,color=sample_type)) +
          geom_polygon(data=h,aes(PCoA1,PCoA2,fill=sample_type,
                       group=sample_type),inherit.aes=FALSE,
                       alpha=.16,color=NA) +
          geom_point(size=2.5,alpha=.85) +
          scale_color_manual(values=colors,drop=FALSE) +
          scale_fill_manual(values=colors,guide="none") +
          labs(title=paste(db_name,rank_name,dist_name,"PCoA"),
               subtitle="Bray–Curtis dissimilarity; merged assignments",
               color="Sample type") + theme_classic(base_size=12) +
          theme(legend.position="bottom")
        ggsave(file.path(pdf_dir,paste0(tolower(rank_name),"_",db_name,"_",
               dist_name,"_PCoA_convex_hulls.pdf")),p1,
               width=6.4,height=5.5,device=cairo_pdf)
      }
    }
  }
}
writeLines(c("05_BETA_DIVERSITY reproducibility log",
             paste("Run:",Sys.time()),
             paste("Input:",input_file),
             paste("Metadata:",metadata_file),
             paste("Seed:",seed,"Permutations:",nperm),
             "Within-date permutations primary where exchangeable;",
             "unrestricted permutations sensitivity only.",
             "Samples with zero rank-resolved assignments excluded, recorded in QC.",
             capture.output(sessionInfo())),
           file.path(output_dir,"RUN_INFO.txt"))
cat("\n05_BETA_DIVERSITY complete. Results in: ",output_dir,"\n")

# ---- Jaccard PCoA: original supplementary workflow, corrected coordinates ----
local({
  library(patchwork)
  output_dir <- file.path(output_dir, "PCoA_Jaccard_FINAL")
  dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
colors <- c(
  Air = "#4C9BE8",
  Pollen = "#E78AC3",
  Honey = "#F2A93B"
)

databases <- c("ENA", "ITS2", "Sanger")
levels_tax <- c("genus", "species")

all_coordinates <- list()
all_variance <- list()
all_qc <- list()

for (tax_level in levels_tax) {
  
  plots <- list()
  
  for (db in databases) {
    
    pattern <- paste0(
      "^02_", tax_level, "_", db,
      "_presence_absence_matrix.*\\.csv$"
    )
    
    files <- list.files(
      csv_dir, pattern = pattern, full.names = TRUE
    )
    
    if (length(files) != 1) {
      stop("Missing or ambiguous matrix: ", pattern)
    }
    
    df <- readr::read_csv(
      files[1], show_col_types = FALSE
    )
    
    samples <- df$sample
    mat <- as.matrix(df[, -1])
    storage.mode(mat) <- "numeric"
    rownames(mat) <- samples
    
    stopifnot(
      !anyNA(mat),
      all(mat %in% c(0, 1)),
      !anyDuplicated(samples),
      all(rowSums(mat) > 0)
    )
    
    groups <- dplyr::case_when(
      grepl("^A", samples) ~ "Air",
      grepl("^P", samples) ~ "Pollen",
      grepl("^H", samples) ~ "Honey",
      TRUE ~ NA_character_
    )
    
    if (anyNA(groups)) stop("Unknown sample group.")
    
    # Binary Jaccard distance
    dist_j <- vegan::vegdist(
      mat, method = "jaccard", binary = TRUE
    )
    
    # Lingoes-corrected PCoA
    ord <- ape::pcoa(
      dist_j, correction = "lingoes"
    )
    
    corrected <- !is.null(ord$vectors.cor) && ncol(ord$vectors.cor) >= 2
    xy <- if (corrected) ord$vectors.cor else ord$vectors
    coords <- data.frame(
      sample = samples,
      Sample_type = factor(
        groups, levels = c("Air", "Pollen", "Honey")
      ),
      Database = db,
      Taxonomic_level = tax_level,
      PCoA1 = xy[, 1],
      PCoA2 = xy[, 2]
    )
    
    # Corrected eigenvalue percentages
    eig <- if (corrected) ord$values$Rel_corr_eig else ord$values$Relative_eig
    
    variance <- data.frame(
      Taxonomic_level = tax_level,
      Database = db,
      Axis = paste0("PCoA", seq_along(eig)),
      Explained_percent = eig * 100
    )
    
    qc <- data.frame(
      Taxonomic_level = tax_level,
      Database = db,
      Samples = nrow(mat),
      Taxa = ncol(mat),
      Air = sum(groups == "Air"),
      Pollen = sum(groups == "Pollen"),
      Honey = sum(groups == "Honey"),
      Lingoes_constant = if (corrected) max(0, -min(ord$values$Eigenvalues)) else 0
    )
    
    all_coordinates[[paste(tax_level, db)]] <- coords
    all_variance[[paste(tax_level, db)]] <- variance
    all_qc[[paste(tax_level, db)]] <- qc
    
    # Descriptive convex hulls (not confidence intervals).
    # ============================================================
    # PCoA VISUALIZATION - CONVEX HULL POLYGONS
    # ============================================================
    
    # Identify the outermost points of each group.
    hulls <- coords %>%
      dplyr::group_by(Sample_type) %>%
      dplyr::slice(chull(PCoA1, PCoA2)) %>%
      dplyr::ungroup()
    
    p <- ggplot(coords, aes(x = PCoA1, y = PCoA2)) +
      
      # Semi-transparent polygons.
      geom_polygon(
        data = hulls,
        aes(
          x = PCoA1,
          y = PCoA2,
          fill = Sample_type,
          group = Sample_type
        ),
        alpha = 0.18,
        color = NA,
        show.legend = FALSE
      ) +
      
      # Sample points.
      geom_point(
        aes(color = Sample_type),
        size = 2.1,
        alpha = 0.85
      ) +
      
      scale_color_manual(values = colors) +
      scale_fill_manual(values = colors) +
      
      facet_wrap(~Database, nrow = 1) +
      
      labs(
        x = "PCoA1",
        y = "PCoA2",
        color = "Sample type"
      ) +
      
      theme_classic(base_size = 10) +
      
      theme(
        strip.background = element_rect(
          fill = "white",
          color = "black",
          linewidth = 0.7
        ),
        strip.text = element_text(
          size = 9,
          face = "bold"
        ),
        panel.border = element_rect(
          color = "black",
          fill = NA,
          linewidth = 0.5
        ),
        legend.position = "bottom",
        legend.title = element_text(size = 9),
        legend.text = element_text(size = 9),
        axis.title = element_text(size = 10),
        axis.text = element_text(size = 8)
      )
    
    plots[[db]] <- p
}
  
  combined <- patchwork::wrap_plots(
    plots, nrow = 1, guides = "collect"
  ) +
    patchwork::plot_annotation(
      title = paste(
        "Jaccard PCoA -",
        ifelse(tax_level == "genus", "Genus", "Species")
      )
    ) &
    theme(legend.position = "bottom")
  
  ggsave(
    file.path(
      output_dir,
      paste0("PCoA_Jaccard_", tax_level, ".pdf")
    ),
    combined,
    width = 12,
    height = 4.7
  )
}

readr::write_csv(
  dplyr::bind_rows(all_coordinates),
  file.path(output_dir, "01_Jaccard_PCoA_coordinates.csv")
)

readr::write_csv(
  dplyr::bind_rows(all_variance),
  file.path(output_dir, "02_Jaccard_PCoA_variance.csv")
)

readr::write_csv(
  dplyr::bind_rows(all_qc),
  file.path(output_dir, "03_Jaccard_PCoA_QC.csv")
)

cat("\nJaccard PCoA complete.\n")
cat("Output directory:", output_dir, "\n")

})

# ---- Combined ordination figures from the existing supplementary figure workflow ----
local({
  out_dir <- file.path(output_dir, "ORDINATION_CORRECTED")
  dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
  ranks <- c("Genus", "Species")
  distances <- c("Bray_Curtis", "Jaccard")
  cols <- colors
  n <- bind_rows(tables$coordinates) %>% transmute(sample, sample_type, Rank=rank, Database=database, Distance=distance, Analysis="NMDS", X=NMDS1, Y=NMDS2)
  b <- bind_rows(tables$pcoa_coordinates) %>% transmute(sample, sample_type, Rank=rank, Database=database, Distance=distance, Analysis="PCoA", X=PCoA1, Y=PCoA2)
  j <- readr::read_csv(file.path(output_dir,"PCoA_Jaccard_FINAL","01_Jaccard_PCoA_coordinates.csv"),show_col_types=FALSE) %>% transmute(sample, sample_type=Sample_type, Rank=if_else(Taxonomic_level=="genus","Genus","Species"), Database, Distance="Jaccard", Analysis="PCoA", X=PCoA1, Y=PCoA2)
  coords <- bind_rows(n,b,j)
  readr::write_csv(coords,file.path(out_dir,"ORDINATION_coordinates.csv"))
  nq <- bind_rows(tables$stress) %>% transmute(Rank=rank,Database=database,Distance=distance,Analysis="NMDS",Stress=stress,Axis1=NA_real_,Axis2=NA_real_)
  bq <- bind_rows(tables$pcoa_qc) %>% transmute(Rank=rank,Database=database,Distance=distance,Analysis="PCoA",Stress=NA_real_,Axis1=axis1_explained_percent,Axis2=axis2_explained_percent)
  jq <- readr::read_csv(file.path(output_dir,"PCoA_Jaccard_FINAL","02_Jaccard_PCoA_variance.csv"),show_col_types=FALSE) %>% filter(Axis %in% c("PCoA1","PCoA2")) %>% pivot_wider(names_from=Axis,values_from=Explained_percent) %>% transmute(Rank=if_else(Taxonomic_level=="genus","Genus","Species"),Database,Distance="Jaccard",Analysis="PCoA",Stress=NA_real_,Axis1=PCoA1,Axis2=PCoA2)
  qc <- bind_rows(nq,bq,jq)
  readr::write_csv(qc,file.path(out_dir,"ORDINATION_QC.csv"))
make_figure <- function(rank, analysis) {

  dd <- coords %>%
    filter(Rank == rank, Analysis == analysis) %>%
    mutate(
      Database = factor(Database, levels = dbs),
      Distance = factor(Distance, levels = distances),
      sample_type = factor(
        sample_type,
        levels = c("Air", "Pollen", "Honey")
      )
    )

  p <- ggplot(
    dd,
    aes(X, Y, color = sample_type)
  )

  if (analysis == "PCoA") {

    hulls <- dd %>%
      group_by(Database, Distance, sample_type) %>%
      filter(n() >= 3) %>%
      slice(chull(X, Y)) %>%
      ungroup()

    p <- p +
      geom_polygon(
        data = hulls,
        aes(
          fill = sample_type,
          group = sample_type
        ),
        alpha = 0.16,
        color = NA
      ) +
      scale_fill_manual(values = cols, guide = "none")

  } else {

    p <- p +
      stat_ellipse(
        aes(group = sample_type),
        type = "t",
        level = 0.95,
        linewidth = 0.55,
        na.rm = TRUE,
        show.legend = FALSE
      )
  }

  p +
    geom_point(size = 2.1, alpha = 0.85) +
    facet_grid(Distance ~ Database, scales = "free") +
    scale_color_manual(values = cols) +
    labs(
      title = paste(
        ifelse(rank == "Genus", "Genus", "Species"),
        "düzeyinde", analysis
      ),
      subtitle = "ITS2 metabarcoding",
      x = ifelse(analysis == "NMDS", "NMDS1", "PCoA1"),
      y = ifelse(analysis == "NMDS", "NMDS2", "PCoA2"),
      color = "Sample type"
    ) +
    theme_classic(base_size = 12) +
    theme(
      strip.text = element_text(face = "bold"),
      legend.position = "bottom",
      plot.title = element_text(face = "bold")
    )
}

for (rank in ranks) {
  for (analysis in c("NMDS", "PCoA")) {

    p <- make_figure(rank, analysis)

    ggsave(
      file.path(
        out_dir,
        paste0(rank, "_", analysis, "_Both.pdf")
      ),
      p,
      width = 13,
      height = 8,
      device = cairo_pdf
    )
  }
}


})
