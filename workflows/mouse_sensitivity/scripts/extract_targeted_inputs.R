suppressPackageStartupMessages({library(Seurat);library(Matrix)})
project<-Sys.getenv('HYPOTHALAMUS_PROJECT');if(!nzchar(project))stop('Set HYPOTHALAMUS_PROJECT to the original Hypothalamus project folder.')
sf<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]);root<-normalizePath(file.path(dirname(sf),'..'),winslash='/',mustWork=TRUE);src<-file.path(root,'source_data')
dir.create(src,recursive=TRUE,showWarnings=FALSE)
ref<-file.path(project,'analysis_5001000/10_manuscript_gating_checks/csv')
sets<-read.csv(file.path(ref,'10_fixed_program_gene_sets.csv'));params<-read.csv(file.path(ref,'10_WT_balanced_reference_parameters_custom_programs.csv'))
write.csv(sets,file.path(src,'program_gene_sets.csv'),row.names=FALSE);write.csv(params,file.path(src,'frozen_WT_gene_parameters.csv'),row.names=FALSE)
gs<-unique(c(sets$gene,'Emp3','Raet1e','Apoe'))
for(n in c('development_scRNA_myeloid_span_CLEAN_sct_clustered','adult_WT_scRNA_microglia_scored','adult_KO_scRNA_microglia_scored')){
 cat('Reading',n,'\n');x<-readRDS(file.path(project,'analysis_5001000/07_projection_scores/rds',paste0(n,'.rds')))
 md<-x@meta.data;md$cell_id<-rownames(md)
 if(n=='adult_WT_scRNA_microglia_scored'){write.csv(md,file.path(src,'adult_WT_scRNA_microglia_scored_metadata.csv'),row.names=FALSE);rm(x,md);gc();next}
 keep<-if(grepl('development',n))as.logical(md$use_for_primary_trajectory)else as.character(md$region)=='Hypothalamus'&as.character(md$final_qc_flag)=='pass'
 ids<-rownames(md)[keep];dat<-LayerData(x,assay='RNA',layer='counts');stopifnot(all(ids%in%colnames(dat)))
 lib<-Matrix::colSums(dat[,ids,drop=FALSE]);present<-intersect(gs,rownames(dat));m<-as.matrix(dat[present,ids,drop=FALSE]);stopifnot(all(lib>0))
 logdat<-log1p(sweep(m,2,lib,'/')*10000)
 d<-md[ids,,drop=FALSE];d$library_size_full_RNA<-lib
 for(g in present){d[[paste0('count_',g)]]<-as.numeric(m[g,]);d[[paste0('log_',g)]]<-as.numeric(logdat[g,])}
 name<-if(grepl('development',n))'development_primary_cells'else'KO_hypothalamus_QCpass_cells'
 con<-gzfile(file.path(src,paste0(name,'.csv.gz')),'wt');write.csv(d,con,row.names=FALSE);close(con)
 write.csv(data.frame(gene=gs,present=gs%in%present),file.path(src,paste0(name,'_gene_coverage.csv')),row.names=FALSE)
 cat('Extracted',nrow(d),'cells;',length(present),'genes\n');rm(x,dat,m,logdat,d,md);gc()
}
# Preserve existing analyses used for supplementary panels, without regenerating discovery selection.
files<-c('10_CHECK1_sensing_leave_one_gene_out_separation.csv','10_CHECK1_sensing_leave_one_gene_out_sample_scores.csv','10_CHECK1_program_gene_regional_effects.csv','10_CHECK3_sensing_score_microglia_subsets_by_sample.csv','10_CHECK2_KO_program_genes_pseudobulk_DE.csv','10_CHECK2_KO_hypothalamus_component_scores_by_sample.csv')
for(f in files)file.copy(file.path(ref,f),file.path(src,f),overwrite=TRUE)
file.copy(file.path(project,'analysis_5001000/08_pseudobulk/csv/pseudobulk_comparison_manifest.csv'),file.path(src,'comparison_replication_manifest.csv'),overwrite=TRUE)
