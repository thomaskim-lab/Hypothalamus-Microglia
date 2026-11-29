.libPaths(c(Sys.getenv('HYPOTHALAMUS_R_LIBRARY'),.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(Matrix)})
project<-Sys.getenv('HYPOTHALAMUS_PROJECT');if(!nzchar(project))stop('Set HYPOTHALAMUS_PROJECT to the original project folder.')
script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
root<-normalizePath(file.path(dirname(script),'..'),winslash='/',mustWork=TRUE);src<-file.path(root,'source_data')
dir.create(src,recursive=TRUE,showWarnings=FALSE)
ref<-file.path(project,'analysis_5001000/10_manuscript_gating_checks/csv')
sets<-read.csv(file.path(ref,'10_fixed_program_gene_sets.csv'));params<-read.csv(file.path(ref,'10_WT_balanced_reference_parameters_custom_programs.csv'))
mods<-read.csv(file.path(project,'analysis_5001000/06_fixed_modules/csv/fixed_module_gene_sets.csv'));mp<-read.csv(file.path(project,'analysis_5001000/06_fixed_modules/csv/fixed_module_reference_parameters.csv'))
for(n in c('sets','params','mods','mp'))write.csv(get(n),file.path(src,paste0(n,'.csv')),row.names=FALSE)
programs<-c('Sensing_primary','Canonical_maturation','Lipid_uptake_synthesis','Cholesterol_efflux','Core_microglia_identity')
modules<-c('DAM_activation','ISG_interferon','MHCII_antigen_presentation','Inflammatory_NFkB')
genes<-unique(c(sets$gene[sets$program%in%programs],mods$gene[mods$module%in%modules],'Apoe','Emp3','Raet1e'))
cov<-list()
for(n in c('adult_WT','adult_KO','aging','AD_hypothalamus')){
 fn<-paste0(n,'_scRNA_microglia_scored.rds');cat('Loading',fn,'\n')
 x<-readRDS(file.path(project,'analysis_5001000/07_projection_scores/rds',fn));md<-x@meta.data
 keep<-as.character(md$final_qc_flag)=='pass';if(n!='adult_WT')keep<-keep&as.character(md$region)=='Hypothalamus'
 if(n=='aging')keep<-keep&md$sample_id%in%c('TKI5','TKI6')
 if(n=='AD_hypothalamus')keep<-keep&md$sample_id%in%c('TL17','TL18','TL19','TL20')
 ids<-rownames(md)[keep];dat<-LayerData(x,assay='RNA',layer='counts');lib<-Matrix::colSums(dat[,ids,drop=FALSE]);present<-intersect(genes,rownames(dat));m<-as.matrix(dat[present,ids,drop=FALSE]);norm<-log1p(sweep(m,2,lib,'/')*10000)
 d<-md[ids,,drop=FALSE];d$cell_id<-ids;d$library_size_full_RNA<-lib
 if('umap'%in%names(x@reductions)){emb<-Embeddings(x,'umap')[ids,];d$UMAP_1<-emb[,1];d$UMAP_2<-emb[,2]}
 for(g in present){d[[paste0('count_',g)]]<-as.numeric(m[g,]);d[[paste0('log_',g)]]<-as.numeric(norm[g,])}
 score<-function(gs,p){p<-p[p$gene%in%gs&p$gene%in%rownames(norm)&is.finite(p$reference_sd)&p$reference_sd>0,];if(!nrow(p))return(rep(NA_real_,ncol(norm)));colMeans(sweep(sweep(norm[p$gene,,drop=FALSE],1,p$reference_mean,'-'),1,p$reference_sd,'/'))}
 for(pr in programs){gs<-sets$gene[sets$program==pr];d[[pr]]<-score(gs,params);cov[[paste(n,pr)]]<-data.frame(dataset=n,program=pr,defined=length(gs),present=sum(gs%in%present))}
 for(mod in modules){p<-mp[mp$module==mod,];gs<-mods$gene[mods$module==mod];d[[mod]]<-score(gs,p);cov[[paste(n,mod)]]<-data.frame(dataset=n,program=mod,defined=length(gs),present=sum(gs%in%present))}
 outname<-if(n=='adult_KO')'KO_hypothalamus_QCpass_cells' else paste0(n,'_cells')
 con<-gzfile(file.path(src,paste0(outname,'.csv.gz')),'wt');write.csv(d,con,row.names=FALSE);close(con)
 cat(nrow(d),'cells extracted\n');rm(x,md,dat,m,norm,d);gc()
}
write.csv(do.call(rbind,cov),file.path(src,'gene_coverage.csv'),row.names=FALSE)
# Existing sample-level pseudobulk effects and developmental sample/state profiles.
files<-c('adult_WT_Hypothalamus_vs_Cortex_pseudobulk_DE.csv','adult_KO_Hypothalamus_Stat1-null_vs_WT_pseudobulk_DE.csv','adult_KO_Hypothalamus_Irf1-null_vs_WT_pseudobulk_DE.csv','aging_Hypothalamus_18M_vs_8WK_pseudobulk_DE_EXPLORATORY.csv','AD_hypothalamus_App_vs_WT_DESCRIPTIVE.csv','AD_hypothalamus_Tau_vs_WT_DESCRIPTIVE.csv','AD_hypothalamus_Tau_App_vs_WT_DESCRIPTIVE.csv')
for(f in files)file.copy(file.path(project,'analysis_5001000/08_pseudobulk/csv',f),file.path(src,f),overwrite=TRUE)
for(f in c('development_subset_gene_profiles.csv','development_state_composition.csv','KO_within_state_program_profiles.csv')){
 if(!file.exists(file.path(src,f)))stop('Required precomputed developmental / core-state profile is missing: ',f)
}
fv<-file.path(project,'FigVer2-20261010T081101Z-1-001/FigVer2')
file.copy(file.path(fv,'Figure3/source_data/Fig3B_component_scores_by_sample_source.csv'),file.path(src,'KO_existing_component_scores.csv'),overwrite=TRUE)
file.copy(file.path(fv,'Figure2/source_data/Fig2C_composition_source.csv'),file.path(src,'development_state_composition.csv'),overwrite=TRUE)
file.copy(file.path(project,'analysis_5001000/08_pseudobulk/csv/pseudobulk_comparison_manifest.csv'),file.path(src,'comparison_manifest.csv'),overwrite=TRUE)
