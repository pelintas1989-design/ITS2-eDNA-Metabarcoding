# Krona-like
options(stringsAsFactors = FALSE)
# Set PHD_PROJECT_DIR to override the default project location.
local_dir <- file.path(Sys.getenv("USERPROFILE"), "OneDrive", "Belgeler", "PhD")
root <- Sys.getenv("PHD_PROJECT_DIR", unset = "")
if (!nzchar(root)) {
  root <- if (nzchar(Sys.getenv("USERPROFILE")) && dir.exists(local_dir)) local_dir else getwd()
}
out <- file.path(root, 'LEfSe_Like', 'Krona_like_HTML')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
pkgs <- c('readr','readxl','dplyr','tidyr','plotly','htmlwidgets')
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
if(length(missing)) install.packages(missing, repos='https://cloud.r-project.org')
suppressPackageStartupMessages({library(readr);library(readxl);library(dplyr);library(tidyr);library(plotly);library(htmlwidgets)})
locate <- function(pattern) {
  x <- list.files(root, pattern=pattern, full.names=TRUE)
  if(length(x)!=1) stop('Expected exactly one input matching ', pattern, '; found ',length(x))
  x
}
raw <- readr::read_tsv(locate('^ALL_SAMPLES.*\\.tsv$'),show_col_types=FALSE,progress=FALSE)
metadata <- readxl::read_excel(locate('^metadata.*\\.xlsx$'))
if (!"Sample_type" %in% names(metadata) && "Sample Type" %in% names(metadata)) names(metadata)[names(metadata) == "Sample Type"] <- "Sample_type"
meta <- metadata %>%
  dplyr::transmute(sample=as.character(Sample), group=as.character(Sample_type))
stopifnot(!anyDuplicated(meta$sample))
groups <- c('Air','Pollen','Honey')
ranks <- c('kingdom','phylum','class','order','family','genus','species')
# Match the differential-abundance analysis inclusion rules.
x <- raw %>%
  dplyr::filter(processing=='merged', sample_type %in% groups,
         taxonomy_qc_status %in% c('ACCEPTED_AUTOMATIC','ACCEPTED_MANUAL_QC'),
         assignment_status != 'below 97%; manual check',
         taxonomic_rank %in% c('species','genus'),
         !is.na(abundance), abundance>0) %>%
  dplyr::inner_join(meta,by='sample') %>% dplyr::filter(sample_type==group)
# Prevent genus-only assignments from being incorrectly represented as species.
x$species[x$taxonomic_rank!='species'] <- NA_character_
# Missing ranks become explicitly named 'Unclassified' nodes under their parent.
for(r in ranks) {
  v <- trimws(as.character(x[[r]]))
  v[is.na(v) | v=='' | tolower(v) %in% c('na','unresolved','unknown','none')] <- paste0('Unclassified ',r)
  x[[r]] <- v
}
# Read-level counts: each source row contributes once to exactly one leaf.
# Within each sample, relative abundances sum to 1; group plots average sample proportions.
leaves <- x %>% dplyr::group_by(database,group,sample,dplyr::across(dplyr::all_of(ranks))) %>%
  dplyr::summarise(reads=sum(as.numeric(abundance)),.groups='drop')
depths <- leaves %>% dplyr::group_by(database,group,sample) %>% dplyr::summarise(total=sum(reads),.groups='drop')
leaves <- leaves %>% dplyr::left_join(depths,by=c('database','group','sample')) %>% dplyr::mutate(relative=reads/total)
# Add zero-valued absent leaves implicitly by dividing group sums by ALL samples in group.
ns <- meta %>% dplyr::filter(group %in% groups) %>% dplyr::count(group,name='n_samples')
leaves <- leaves %>% dplyr::left_join(ns,by='group')
if(anyNA(leaves$n_samples)) stop('Missing sample group size')
leaves <- leaves %>% dplyr::mutate(contribution=relative/n_samples)
readr::write_csv(leaves %>% dplyr::select(database,group,sample,dplyr::all_of(ranks),reads,relative),
          file.path(out,'01_taxonomic_leaf_abundance_by_sample.csv'))
qc <- leaves %>% dplyr::group_by(database,group) %>% dplyr::summarise(n_samples=dplyr::n_distinct(sample),sum_group_fraction=sum(contribution),.groups='drop')
readr::write_csv(qc,file.path(out,'00_composition_QC.csv'))
if(any(abs(qc$sum_group_fraction-1)>1e-7)) stop('Some database/group totals are not 1: inspect QC')
make_nodes <- function(df) {
  # Each hierarchical path has a unique ID, even if labels repeat at different branches.
  out_nodes <- vector('list',length(ranks))
  for(i in seq_along(ranks)) {
    keys <- ranks[seq_len(i)]
    z <- df %>% dplyr::group_by(dplyr::across(dplyr::all_of(keys))) %>% dplyr::summarise(value=sum(contribution),.groups='drop')
    z$id <- apply(z[,keys,drop=FALSE],1,paste,collapse=' | ')
    z$parent <- if(i==1) rep('',nrow(z)) else apply(z[,keys[-length(keys)],drop=FALSE],1,paste,collapse=' | ')
    z$label <- z[[ranks[i]]]
    out_nodes[[i]] <- z %>% dplyr::select(id,parent,label,value)
  }
  dplyr::bind_rows(out_nodes)
}
for(db in c('ENA','ITS2','Sanger')) for(g in groups) {
  df <- leaves %>% dplyr::filter(database==db,group==g)
  if(!nrow(df)) stop('No data: ',db,' ',g)
  nodes <- make_nodes(df)
  fig <- plotly::plot_ly(type='sunburst', ids=nodes$id, labels=nodes$label,
                 parents=nodes$parent, values=nodes$value,
                 branchvalues='total', maxdepth=7,
                 hovertemplate='<b>%{label}</b><br>Mean sample relative abundance: %{value:.3%}<extra></extra>') %>%
    plotly::layout(title=list(text=paste0(db,' — ',g,' | Taxonomic composition (mean relative abundance)'),x=0.5),
           margin=list(t=75,l=5,r=5,b=5))
  dest <- file.path(out,paste0('Krona_like_',db,'_',g,'.html'))
  htmlwidgets::saveWidget(fig,file=dest,selfcontained=TRUE,title=paste(db,g,'taxonomic sunburst'))
  message('Saved: ',dest)
}
message('Finished. Nine interactive HTML files in: ',out)
