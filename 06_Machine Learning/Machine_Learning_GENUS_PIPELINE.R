# ================================================================
# AI PIPELINE | Genus only
# ================================================================

options(stringsAsFactors=FALSE)
WORK_DIR <- "C:/Users/PhD"
if (!dir.exists(WORK_DIR)) stop("Working directory not found: ", WORK_DIR)
setwd(WORK_DIR)
SEED <- 123L
N_FOLDS <- 5L
N_REPEATS <- 10L
N_TREES <- as.integer(Sys.getenv("AI_N_TREES","1000"))
N_PERM <- as.integer(Sys.getenv("AI_N_PERM","200"))
N_FEATURE_PERM <- as.integer(Sys.getenv("AI_N_FEATURE_PERM","20"))
PLOTS_ONLY <- tolower(Sys.getenv("AI_PLOTS_ONLY","false")) == "true"
MASTER_FILE <- Sys.getenv("AI_MASTER_FILE","ALL_SAMPLES.tsv")
OUT <- Sys.getenv("AI_OUT_DIR","AI_ANALYSIS_GENUS_FINAL")
CLASSES <- c("Air","Honey","Pollen")
DBS <- c("ENA","ITS2","Sanger")
REPS <- c("Hellinger","PA")
LEVELS <- "Genus"
COLORS <- c(Air="#4C9BE8",Pollen="#E78AC3",Honey="#F2A93B")
for (d in c("01_QC","02_MATRICES","03_MODELS","04_PERMUTATIONS","05_EXPLAINABILITY","06_FIGURES"))
  dir.create(file.path(OUT,d),recursive=TRUE,showWarnings=FALSE)
write_csv <- function(x,sub,name) write.csv(x,file.path(OUT,sub,name),row.names=FALSE,na="")
need <- function(pkg) if (!requireNamespace(pkg,quietly=TRUE)) stop("Install required R package: ",pkg)
need("ggplot2")

make_figures <- function() {
  pf <- file.path(OUT,"03_MODELS","performance_summary.csv")
  if (!file.exists(pf)) stop("Performance summary missing: ",pf)
  d <- read.csv(pf,check.names=FALSE)
  d$database <- factor(d$database,levels=DBS)
  d$representation <- factor(d$representation,levels=REPS)
  theme_pub <- ggplot2::theme_bw(base_size=11)+ggplot2::theme(
    legend.position="top",panel.grid.minor=ggplot2::element_blank(),
    strip.text=ggplot2::element_text(face="bold"))
  p <- ggplot2::ggplot(d,ggplot2::aes(database,balanced_accuracy,
                                      group=1))+
    ggplot2::geom_hline(yintercept=1/3,linetype="dashed",colour="grey60")+
    ggplot2::geom_errorbar(ggplot2::aes(ymin=pmax(0,balanced_accuracy-balanced_accuracy_sd),
                                        ymax=pmin(1,balanced_accuracy+balanced_accuracy_sd)),
                           width=.13)+
    ggplot2::geom_point(size=2.8)+
    ggplot2::facet_wrap(~representation)+ggplot2::coord_cartesian(ylim=c(0,1))+
    ggplot2::labs(x="Reference database",y="Balanced accuracy (mean +/- SD)")+theme_pub
  ggplot2::ggsave(file.path(OUT,"06_FIGURES","01_GENUS_balanced_accuracy.pdf"),p,width=8,height=5)
  q <- ggplot2::ggplot(d,ggplot2::aes(database,macro_F1,
                                      group=1))+
    ggplot2::geom_point(size=2.8)+
    ggplot2::facet_wrap(~representation)+ggplot2::coord_cartesian(ylim=c(0,1))+
    ggplot2::labs(x="Reference database",y="Macro F1")+theme_pub
  ggplot2::ggsave(file.path(OUT,"06_FIGURES","02_GENUS_macro_F1.pdf"),q,width=8,height=5)
  pp <- file.path(OUT,"04_PERMUTATIONS","permutation_results.csv")
  if (file.exists(pp)) {
    z <- read.csv(pp)
    z$scenario <- paste(z$database,z$representation,sep=" / ")
    obs <- d[,c("taxonomic_level","database","representation","balanced_accuracy")]
    obs$scenario <- paste(obs$database,obs$representation,sep=" / ")
    g <- ggplot2::ggplot(z,ggplot2::aes(balanced_accuracy))+
      ggplot2::geom_histogram(bins=20,fill="grey70",colour="white")+
      ggplot2::geom_vline(data=obs,ggplot2::aes(xintercept=balanced_accuracy),colour="firebrick")+
      ggplot2::facet_wrap(~scenario,ncol=3,scales="free_y")+
      ggplot2::labs(x="Null balanced accuracy",y="Number of permutations")+theme_pub
    ggplot2::ggsave(file.path(OUT,"06_FIGURES","03_permutation_distributions.pdf"),g,width=12,height=11)
  }
  imp_path <- file.path(OUT,"05_EXPLAINABILITY","importance_summary.csv")
  if (file.exists(imp_path)) {
    im <- read.csv(imp_path,check.names=FALSE)
    for (lev in LEVELS) for (db in DBS) {
      z <- subset(im,taxonomic_level==lev & database==db)
      if (!nrow(z)) next
      z <- head(z[order(-z$mean_importance),],10)
      z$taxon <- factor(z$taxon,levels=rev(z$taxon))
      g <- ggplot2::ggplot(z,ggplot2::aes(mean_importance,taxon))+
        ggplot2::geom_col(fill="#4C78A8")+
        ggplot2::labs(x="Mean held-out decrease in balanced accuracy",y=NULL,
                      title=paste(db,lev,"predictive importance"))+
        theme_pub+ggplot2::theme(axis.text.y=ggplot2::element_text(face="italic"))
      ggplot2::ggsave(file.path(OUT,"06_FIGURES",paste0("IMPORTANCE_",lev,"_",db,".pdf")),g,width=8,height=5)
    }
  }
  profile_path <- file.path(OUT,"05_EXPLAINABILITY","top_taxon_class_profiles.csv")
  if (file.exists(profile_path)) {
    z <- read.csv(profile_path,check.names=FALSE)
    for (lev in LEVELS) for (db in DBS) {
      x <- subset(z,taxonomic_level==lev & database==db)
      if (!nrow(x)) next
      x$sample_type <- factor(x$sample_type,levels=CLASSES)
      x$taxon <- factor(x$taxon,levels=rev(unique(x$taxon)))
      g <- ggplot2::ggplot(x,ggplot2::aes(sample_type,taxon,fill=mean_Hellinger))+
        ggplot2::geom_tile()+ggplot2::scale_fill_gradient(low="white",high="#31688E")+
        ggplot2::labs(x=NULL,y=NULL,fill="Mean Hellinger",
                      title=paste(db,lev,"sample-type profiles"))+
        theme_pub+ggplot2::theme(axis.text.y=ggplot2::element_text(face="italic"))
      ggplot2::ggsave(file.path(OUT,"06_FIGURES",paste0("PROFILES_",lev,"_",db,".pdf")),g,width=7,height=5)
    }
  }
  message("PDF figures regenerated: ",file.path(OUT,"06_FIGURES"))
}
if (PLOTS_ONLY) {
  make_figures()
} else {
  need("ranger")
  if (!file.exists(MASTER_FILE)) stop("Missing harmonized master TSV: ",MASTER_FILE,
                                      "\nRun Sys.setenv(AI_MASTER_FILE=file.choose()) BEFORE source(), or place TSV in working directory.")
  master <- read.delim(MASTER_FILE,check.names=FALSE,stringsAsFactors=FALSE)
  if (!"processing" %in% names(master) && "processing_layer" %in% names(master))
    master$processing <- master$processing_layer
  required <- c("sample","sample_type","database","processing","read","taxonomic_rank",
                "genus","abundance")
  missing <- setdiff(required,names(master))
  if (length(missing)) stop("Input TSV missing columns: ",paste(missing,collapse=", "))
  master$abundance <- suppressWarnings(as.numeric(master$abundance))
  if (any(!is.finite(master$abundance[!is.na(master$abundance)])) ||
      any(master$abundance<0,na.rm=TRUE)) stop("Invalid abundances")
  bio <- subset(master,sample_type %in% CLASSES)
  meta <- unique(bio[,c("sample","sample_type")]); meta <- meta[order(meta$sample),]
  if (anyDuplicated(meta$sample)) stop("Conflicting sample_type for sample")
  meta$sample_type <- factor(meta$sample_type,levels=CLASSES)
  if (nrow(meta)!=87) warning("Expected 87 biological samples; found ",nrow(meta))
  write_csv(data.frame(sample_type=CLASSES,n=as.integer(table(meta$sample_type))),
            "01_QC","sample_counts.csv")
  write_csv(data.frame(database=names(table(bio$database)),n=as.integer(table(bio$database))),
            "01_QC","database_row_counts.csv")
  
  make_matrix <- function(level,db) {
    # Consistent with finalized genus analyses: collapse accepted species- and
    # genus-rank assignments to their existing genus labels (no reclassification).
    z <- bio[tolower(trimws(bio$taxonomic_rank)) %in% c("species","genus") &
               bio$database==db & tolower(trimws(bio$processing))=="merged" &
               tolower(trimws(bio$read))=="merged" &
               !is.na(bio$genus) & nzchar(trimws(bio$genus)) & !is.na(bio$abundance),]
    if (!nrow(z)) stop("No merged species/genus records for ",level," / ",db)
    z$taxon <- trimws(z$genus)
    xt <- xtabs(abundance~sample+taxon,data=z)
    x <- matrix(0,nrow(meta),ncol(xt),dimnames=list(meta$sample,colnames(xt)))
    x[rownames(xt),] <- as.matrix(xt)
    x
  }
  mats <- list(); qc <- list(); prevalence <- list()
  for (lev in LEVELS) for (db in DBS) {
    key <- paste(lev,db,sep="_"); x <- make_matrix(lev,db); mats[[key]] <- x
    write_csv(data.frame(sample=meta$sample,sample_type=meta$sample_type,x,check.names=FALSE),
              "02_MATRICES",paste0(key,"_raw.csv"))
    qc[[key]] <- data.frame(taxonomic_level=lev,database=db,sample=meta$sample,
                            sample_type=as.character(meta$sample_type),n_taxa=rowSums(x>0),total_abundance=rowSums(x))
    prev <- colMeans(x>0)
    pc <- sapply(CLASSES,function(cl) colMeans(x[meta$sample_type==cl,,drop=FALSE]>0))
    prevalence[[key]] <- data.frame(taxonomic_level=lev,database=db,taxon=colnames(x),
                                    n_present=colSums(x>0),prevalence=prev,
                                    prevalence_Air=pc[,"Air"],prevalence_Honey=pc[,"Honey"],prevalence_Pollen=pc[,"Pollen"])
  }
  write_csv(do.call(rbind,qc),"01_QC","matrix_sample_QC.csv")
  write_csv(do.call(rbind,prevalence),"01_QC","taxon_prevalence.csv")
  
  make_folds <- function(y,seed) {
    set.seed(seed); out <- vector("list",N_FOLDS*N_REPEATS); k <- 0L
    for (r in seq_len(N_REPEATS)) {
      fold <- integer(length(y))
      for (cl in CLASSES) { ix <- which(y==cl)
      fold[ix] <- sample(rep(seq_len(N_FOLDS),length.out=length(ix))) }
      for (f in seq_len(N_FOLDS)) { k<-k+1L;out[[k]]<-which(fold==f) }
    }
    out
  }
  filter_features <- function(x,y) {
    present <- x>0
    global <- colSums(present)>=5
    class_pass <- vapply(seq_len(ncol(x)),function(j)
      any(vapply(CLASSES,function(cl) {
        ix <- which(y==cl);length(ix)>0 && mean(present[ix,j])>=.20
      },logical(1))),logical(1))
    which(global|class_pass)
  }
  transform_x <- function(x,rep) {
    if (rep=="PA") return(1*(x>0))
    total <- rowSums(x);total[total==0]<-1
    sqrt(x/total)
  }
  metric <- function(truth,pred) {
    cm <- table(factor(truth,levels=CLASSES),factor(pred,levels=CLASSES))
    recall <- diag(cm)/pmax(rowSums(cm),1)
    precision <- diag(cm)/pmax(colSums(cm),1)
    f1 <- ifelse(recall+precision>0,2*recall*precision/(recall+precision),0)
    c(accuracy=sum(diag(cm))/sum(cm),balanced_accuracy=mean(recall),macro_F1=mean(f1),
      sensitivity_Air=recall[1],sensitivity_Honey=recall[2],sensitivity_Pollen=recall[3])
  }
  repeat_metrics <- function(pred) do.call(rbind,lapply(split(pred,pred$repeat_id),function(z)
    data.frame(repeat_id=z$repeat_id[1],as.list(metric(z$truth,z$prediction)),check.names=FALSE)))
  
  run_cv <- function(x,y,rep,folds,seed_base,collect_importance=FALSE,n_feature_perm=20) {
    pred <- vector("list",length(folds));fold_qc <- vector("list",length(folds))
    selections <- vector("list",length(folds));importance <- list(); imp_i <- 0L
    for (i in seq_along(folds)) {
      test <- folds[[i]];train <- setdiff(seq_along(y),test)
      feats <- filter_features(x[train,,drop=FALSE],y[train])
      if (!length(feats)) stop("No features retained in fold ",i)
      xx <- transform_x(x[,feats,drop=FALSE],rep)
      xtrain <- as.data.frame(xx[train,,drop=FALSE],check.names=FALSE)
      xtest <- as.data.frame(xx[test,,drop=FALSE],check.names=FALSE)
      # x/y interface retains taxon names containing spaces.
      weights <- length(train)/(length(CLASSES)*as.numeric(table(factor(y[train],levels=CLASSES))))
      names(weights) <- CLASSES
      fit <- ranger::ranger(x=xtrain,y=factor(y[train],levels=CLASSES),probability=TRUE,
                            num.trees=N_TREES,mtry=max(1L,floor(sqrt(length(feats)))),min.node.size=1,
                            class.weights=weights,importance="none",num.threads=1L,seed=seed_base+i)
      prob <- predict(fit,data=xtest)$predictions
      label <- colnames(prob)[max.col(prob,ties.method="first")]
      pred[[i]] <- data.frame(sample=meta$sample[test],resample=i,repeat_id=ceiling(i/N_FOLDS),
                              truth=as.character(y[test]),prediction=label,
                              prob_Air=prob[,"Air"],prob_Honey=prob[,"Honey"],prob_Pollen=prob[,"Pollen"])
      fold_qc[[i]] <- data.frame(resample=i,repeat_id=ceiling(i/N_FOLDS),
                                 n_train=length(train),n_test=length(test),n_features=length(feats))
      selections[[i]] <- data.frame(resample=i,taxon=colnames(x)[feats])
      if (collect_importance) {
        baseline <- metric(y[test],label)["balanced_accuracy"]
        for (j in seq_along(feats)) {
          drops <- numeric(n_feature_perm)
          for (b in seq_len(n_feature_perm)) {
            shuffled <- xtest
            set.seed(300000L+i*100000L+j*100L+b)
            shuffled[[j]] <- sample(shuffled[[j]])
            p2 <- predict(fit,data=shuffled)$predictions
            c2 <- colnames(p2)[max.col(p2,ties.method="first")]
            drops[b] <- baseline-metric(y[test],c2)["balanced_accuracy"]
          }
          imp_i<-imp_i+1L
          importance[[imp_i]] <- data.frame(resample=i,taxon=colnames(x)[feats[j]],
                                            importance=mean(drops),n_feature_permutations=n_feature_perm)
        }
      }
    }
    list(predictions=do.call(rbind,pred),fold_info=do.call(rbind,fold_qc),
         selected=do.call(rbind,selections),
         importance=if(length(importance)) do.call(rbind,importance) else NULL)
  }
  
  obs_folds <- make_folds(meta$sample_type,SEED)
  perf <- list(); observed_predictions <- list(); stability <- list(); raw_imp <- list()
  for (lev in LEVELS) for (db in DBS) for (rep in REPS) {
    key <- paste(lev,db,rep,sep="_")
    message("Observed RF: ",key)
    fit <- run_cv(mats[[paste(lev,db,sep="_")]],meta$sample_type,rep,obs_folds,
                  seed_base=1000L,collect_importance=(rep=="Hellinger"),
                  n_feature_perm=N_FEATURE_PERM)
    pred <- fit$predictions
    pred$taxonomic_level<-lev;pred$database<-db;pred$representation<-rep
    observed_predictions[[key]]<-pred
    write_csv(pred,"03_MODELS",paste0(key,"_OOF_predictions.csv"))
    write_csv(fit$fold_info,"03_MODELS",paste0(key,"_fold_info.csv"))
    rm <- repeat_metrics(pred)
    write_csv(rm,"03_MODELS",paste0(key,"_repeat_metrics.csv"))
    perf[[key]] <- data.frame(taxonomic_level=lev,database=db,representation=rep,
                              accuracy=mean(rm$accuracy),accuracy_sd=sd(rm$accuracy),
                              balanced_accuracy=mean(rm$balanced_accuracy),balanced_accuracy_sd=sd(rm$balanced_accuracy),
                              macro_F1=mean(rm$macro_F1),macro_F1_sd=sd(rm$macro_F1))
    if (rep=="Hellinger") {
      counts <- table(fit$selected$taxon)
      stability[[paste(lev,db,sep="_")]] <- data.frame(taxonomic_level=lev,database=db,
                                                       taxon=names(counts),n_folds_selected=as.integer(counts),
                                                       selection_frequency=as.integer(counts)/length(obs_folds))
      if (!is.null(fit$importance)) {
        fit$importance$taxonomic_level<-lev;fit$importance$database<-db
        raw_imp[[paste(lev,db,sep="_")]]<-fit$importance
      }
    }
  }
  performance <- do.call(rbind,perf)
  write_csv(performance,"03_MODELS","performance_summary.csv")
  write_csv(do.call(rbind,stability),"05_EXPLAINABILITY","feature_selection_stability.csv")
  if (length(raw_imp)) {
    im <- do.call(rbind,raw_imp)
    write_csv(im,"05_EXPLAINABILITY","CV_permutation_importance_raw.csv")
    groups <- split(im,interaction(im$taxonomic_level,im$database,im$taxon,drop=TRUE))
    imp_summary <- do.call(rbind,lapply(groups,function(z) data.frame(
      taxonomic_level=z$taxonomic_level[1],database=z$database[1],taxon=z$taxon[1],
      n_folds_selected=nrow(z),selection_frequency=nrow(z)/length(obs_folds),
      mean_importance=mean(z$importance),median_importance=median(z$importance),
      sd_importance=sd(z$importance),positive_frequency=mean(z$importance>0))))
    imp_summary <- imp_summary[order(imp_summary$taxonomic_level,imp_summary$database,
                                     -imp_summary$mean_importance),]
    write_csv(imp_summary,"05_EXPLAINABILITY","importance_summary.csv")
    tops <- do.call(rbind,lapply(split(imp_summary,interaction(imp_summary$taxonomic_level,
                                                               imp_summary$database,drop=TRUE)),function(z) head(z[order(-z$mean_importance),],15)))
    write_csv(tops,"05_EXPLAINABILITY","top15_importance.csv")
    profiles <- list();k<-0L
    for (lev in LEVELS) for (db in DBS) {
      z <- subset(tops,taxonomic_level==lev & database==db)
      x <- mats[[paste(lev,db,sep="_")]]
      hel <- transform_x(x,"Hellinger")
      for (tax in z$taxon) for (cl in CLASSES) {
        ix <- which(meta$sample_type==cl);k<-k+1L
        profiles[[k]]<-data.frame(taxonomic_level=lev,database=db,taxon=tax,
                                  sample_type=cl,prevalence=mean(x[ix,tax]>0),
                                  mean_Hellinger=mean(hel[ix,tax]),median_Hellinger=median(hel[ix,tax]))
      }
    }
    write_csv(do.call(rbind,profiles),"05_EXPLAINABILITY","top_taxon_class_profiles.csv")
  }
  
  # Permutation test: one shuffled label vector per permutation, reused across scenarios.
  # New stratified CV folds are constructed from the permuted labels.
  # Incremental scenario-specific CSVs allow restart without losing completed permutations.
  null_results <- list()
  for (lev in LEVELS) for (db in DBS) for (rep in REPS) {
    key <- paste(lev,db,rep,sep="_")
    path <- file.path(OUT,"04_PERMUTATIONS",paste0(key,"_null.csv"))
    existing <- if(file.exists(path)) read.csv(path) else data.frame()
    # Do not mix benchmark settings with final inference: tree count is recorded and checked.
    if(nrow(existing) && (any(existing$n_trees!=N_TREES) ||
                          any(existing$n_folds!=N_FOLDS) || any(existing$n_repeats!=N_REPEATS)))
      stop("Existing null CSV has incompatible model settings: ",path,
           "\nUse a different AI_OUT_DIR for a new run.")
    done <- if(nrow(existing)) existing$permutation_id else integer()
    for (b in setdiff(seq_len(N_PERM),done)) {
      set.seed(50000L+b)
      shuffled <- factor(sample(as.character(meta$sample_type)),levels=CLASSES)
      folds <- make_folds(shuffled,60000L+b)
      fit <- run_cv(mats[[paste(lev,db,sep="_")]],shuffled,rep,folds,
                    seed_base=700000L+100L*b)
      m <- repeat_metrics(fit$predictions)
      row <- data.frame(taxonomic_level=lev,database=db,representation=rep,
                        permutation_id=b,balanced_accuracy=mean(m$balanced_accuracy),
                        macro_F1=mean(m$macro_F1),n_trees=N_TREES,n_folds=N_FOLDS,n_repeats=N_REPEATS)
      existing <- rbind(existing,row)
      write.csv(existing,path,row.names=FALSE)
      if (b%%10L==0L || b==N_PERM) message(key," permutations: ",b,"/",N_PERM)
    }
    null_results[[key]] <- subset(existing,permutation_id<=N_PERM)
  }
  null_all <- do.call(rbind,null_results)
  write_csv(null_all,"04_PERMUTATIONS","permutation_results.csv")
  ptest <- do.call(rbind,lapply(seq_len(nrow(performance)),function(i) {
    o <- performance[i,]
    z <- subset(null_all,taxonomic_level==o$taxonomic_level &
                  database==o$database & representation==o$representation)
    data.frame(taxonomic_level=o$taxonomic_level,database=o$database,
               representation=o$representation,observed_BA=o$balanced_accuracy,
               null_BA_mean=mean(z$balanced_accuracy),null_BA_sd=sd(z$balanced_accuracy),
               delta_BA=o$balanced_accuracy-mean(z$balanced_accuracy),
               n_null_ge_observed_BA=sum(z$balanced_accuracy>=o$balanced_accuracy),
               empirical_p_BA=(1+sum(z$balanced_accuracy>=o$balanced_accuracy))/(1+nrow(z)),
               observed_F1=o$macro_F1,null_F1_mean=mean(z$macro_F1),
               empirical_p_F1=(1+sum(z$macro_F1>=o$macro_F1))/(1+nrow(z)),
               n_permutations=nrow(z))
  }))
  write_csv(ptest,"04_PERMUTATIONS","permutation_summary.csv")
  writeLines(c(paste("Date:",Sys.time()),paste("Master:",normalizePath(MASTER_FILE)),
               paste("Seed:",SEED),paste("Folds:",N_FOLDS),paste("Repeats:",N_REPEATS),
               paste("Trees:",N_TREES),paste("Permutations:",N_PERM),
               paste("Feature permutations:",N_FEATURE_PERM)),file.path(OUT,"RUN_INFO.txt"))
  writeLines(capture.output(sessionInfo()),file.path(OUT,"sessionInfo.txt"))
  make_figures()
  message("Completed: ",normalizePath(OUT))
}
