read_input<-function(path,...){
 if(is.character(path)){
  if(!file.exists(path)&&file.exists(paste0(path,'.gz')))path<-paste0(path,'.gz')
  if(grepl('\\.gz$',path))path<-gzfile(path)
 }
 utils::read.csv(path,...)
}
suppressPackageStartupMessages(library(ggplot2))
sf<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]);root<-normalizePath(file.path(dirname(sf),'..'),winslash='/',mustWork=TRUE);src<-file.path(root,'source_data')
readtab<-function(n)read_input(file.path(src,n),check.names=FALSE)
dev<-read_input(gzfile(file.path(src,'development_primary_cells.csv.gz')),check.names=FALSE)
ko<-read_input(gzfile(file.path(src,'KO_hypothalamus_QCpass_cells.csv.gz')),check.names=FALSE)
sets<-readtab('program_gene_sets.csv');ref<-readtab('frozen_WT_gene_parameters.csv')
stages<-c('E8.5','E11.5','E12.5','E13.5','E14.5','E15.5','E16.5','E18.5','P4','P8')
programs<-c('Sensing_primary','Canonical_maturation','Lipid_uptake_synthesis','Cholesterol_efflux','Core_microglia_identity')
pt<-c('Sensing','Maturation','Lipid uptake / synthesis','Efflux-associated','Core identity');names(pt)<-programs
colreg<-c(Hypothalamus='#C56A36',Cortex='#725A9C');colko<-c(WT='#777777','Stat1-null'='#263F73','Irf1-null'='#A13F60')
subcols<-c('Original primary'='#777777','Exclude BAM / monocyte'='#377D92','Mature annotation'='#A13F60')
theme_set(theme_classic(base_size=8,base_family='sans')+theme(plot.title=element_text(size=9,face='bold'),plot.margin=margin(5,5,5,5),axis.line=element_line(linewidth=.3),axis.ticks=element_line(linewidth=.3),legend.title=element_blank(),legend.text=element_text(size=7),legend.position='bottom'))
index<-list()
savepanel<-function(p,folder,name,w=95,h=65){index[[paste(folder,name)]]<<-data.frame(supplement=folder,panel=name,width_mm=w,height_mm=h);if('--tables-only'%in%commandArgs())return(invisible(NULL));path<-file.path(root,'panels',folder);dir.create(path,recursive=TRUE,showWarnings=FALSE);ggsave(file.path(path,paste0(name,'.pdf')),p,width=w,height=h,units='mm',device=cairo_pdf,bg='white');ggsave(file.path(path,paste0(name,'.png')),p,width=w,height=h,units='mm',dpi=600,type='cairo',bg='white');cat('Saved',folder,name,'\n')}
# Adult checks already computed in discovery data. No new cell-level inference.
a<-readtab('10_CHECK1_sensing_leave_one_gene_out_sample_scores.csv');a$dropped_gene<-factor(a$dropped_gene,levels=c('NONE','Gpr65','Csf2ra','Lat2','Bcl2a1a','Tspo','Ctla2b'))
p<-ggplot(a,aes(dropped_gene,sensing_score,colour=region))+geom_point(position=position_dodge(width=.3),size=1.8)+scale_colour_manual(values=colreg)+scale_x_discrete(labels=c(NONE='Full set',Gpr65='-Gpr65',Csf2ra='-Csf2ra',Lat2='-Lat2',Bcl2a1a='-Bcl2a1a',Tspo='-Tspo',Ctla2b='-Ctla2b'))+labs(title='Sensing: leave-one-gene-out',x=NULL,y='Pseudobulk sensing score')+theme(axis.text.x=element_text(angle=35,hjust=1))
savepanel(p,'S1_adult_robustness','sensing_leave_one_gene_out',100,65)
a<-readtab('10_CHECK3_sensing_score_microglia_subsets_by_sample.csv');subnames<-c(all_QCpass_primary_microglia='All QC-pass',Sall1_positive='Sall1 positive',Sall1_high_top25pct_positive_within_sample='Sall1 high',BAM_low_bottom50pct_within_sample='BAM low',Sall1_high_AND_BAM_low='Sall1 high + BAM low');a$subset<-factor(a$subset,levels=names(subnames))
p<-ggplot(a,aes(subset,sensing_score_mean,colour=region))+geom_point(position=position_dodge(width=.35),size=1.8)+scale_colour_manual(values=colreg)+scale_x_discrete(labels=subnames)+labs(title='Sensing persists under identity filters',x=NULL,y='Sample mean sensing score')+theme(axis.text.x=element_text(angle=30,hjust=1))
savepanel(p,'S1_adult_robustness','sensing_identity_filter_sensitivity',105,65)
g<-readtab('10_CHECK1_program_gene_regional_effects.csv');g<-g[g$program%in%programs[1:4],];g$gene<-factor(g$gene,levels=rev(g$gene))
p<-ggplot(g,aes(delta_logCPM_hypothalamus_minus_cortex,gene,colour=program))+geom_vline(xintercept=0,colour='grey75',linewidth=.3)+geom_point(size=1.8)+scale_colour_manual(values=c(Sensing_primary='#A13F60',Canonical_maturation='#377D92',Lipid_uptake_synthesis='#C56A36',Cholesterol_efflux='#725A9C'),labels=pt)+labs(title='Regional direction of program genes',x='Mean logCPM: HY - cortex',y=NULL)+theme(legend.position='none',axis.text.y=element_text(face='italic'))
savepanel(p,'S1_adult_robustness','program_gene_directions',65,115)
# Development: preserve original identifiers instead of treating merged stage IDs as replicates.
dev$original_unit<-paste(dev$stage,dev$orig.ident,sep='::')
dev$state<-as.character(dev$span_cluster_05_annotation)
subsets<-list('Original primary'=rep(TRUE,nrow(dev)),'Exclude BAM / monocyte'=!dev$state%in%c('BAM_macrophage_like','Monocyte_intermediate_myeloid'),'Mature annotation'=dev$state=='Mature_homeostatic_microglia')
dgenes<-unique(c(sets$gene[sets$program%in%programs[1:4]],'Emp3','Raet1e','Apoe'));dgenes<-dgenes[paste0('log_',dgenes)%in%names(dev)]
unitstats<-list();geneprofiles<-list();counts<-list()
for(s in names(subsets))for(u in unique(dev$original_unit)){
 z<-dev[subsets[[s]]&dev$original_unit==u,];if(!nrow(z))next
 counts[[paste(s,u)]]<-data.frame(subset=s,stage=as.character(z$stage[1]),original_id=as.character(z$orig.ident[1]),original_unit=u,merged_sample_id=as.character(z$sample_id[1]),n_cells=nrow(z),plotted=nrow(z)>=5)
 if(nrow(z)<5)next
 for(pr in programs[1:4]){
  gs<-sets$gene[sets$program==pr];gs<-gs[paste0('log_',gs)%in%names(z)]
  pb<-log2(colSums(z[,paste0('count_',gs),drop=FALSE])/sum(z$library_size_full_RNA)*1e6+1)
  unitstats[[paste(s,u,pr)]]<-data.frame(subset=s,stage=as.character(z$stage[1]),original_id=as.character(z$orig.ident[1]),n_cells=nrow(z),program=pr,score=mean(pb))
 }
 for(g in dgenes)geneprofiles[[paste(s,u,g)]]<-data.frame(subset=s,stage=as.character(z$stage[1]),original_id=as.character(z$orig.ident[1]),n_cells=nrow(z),gene=g,mean_log_expression=log2(sum(z[[paste0('count_',g)]])/sum(z$library_size_full_RNA)*1e6+1),fraction_detected=mean(z[[paste0('count_',g)]]>0))
}
count<-do.call(rbind,counts);dp<-do.call(rbind,unitstats);dg<-do.call(rbind,geneprofiles)
write.csv(count,file.path(src,'development_original_unit_counts.csv'),row.names=FALSE);write.csv(dp,file.path(src,'development_subset_program_profiles.csv'),row.names=FALSE);write.csv(dg,file.path(src,'development_subset_gene_profiles.csv'),row.names=FALSE)
dp$stage<-factor(dp$stage,levels=stages);count$stage<-factor(count$stage,levels=stages)
for(pr in programs[1:4]){
 z<-dp[dp$program==pr,];z$subset<-factor(z$subset,levels=names(subsets));m<-aggregate(score~subset+stage,z,mean)
 p<-ggplot(z,aes(stage,score,colour=subset))+geom_line(data=m,aes(group=subset),linewidth=.45)+geom_point(size=1.5,position=position_dodge(width=.3))+scale_colour_manual(values=subcols)+scale_x_discrete(drop=FALSE)+labs(title=paste0(pt[pr],': composition sensitivity'),x=NULL,y='Mean gene log2(CPM + 1)')+theme(axis.text.x=element_text(angle=45,hjust=1))+guides(colour=guide_legend(nrow=2))
 savepanel(p,'S2_development_robustness',paste0('sample_resolved_',pr),115,75)
}
for(g in c('Gpr65','Csf2ra','Tspo','Ctla2b','Fabp5','Lpl')){
 z<-dg[dg$gene==g,];z$stage<-factor(z$stage,levels=stages);z$subset<-factor(z$subset,levels=names(subsets));m<-aggregate(mean_log_expression~subset+stage,z,mean)
 p<-ggplot(z,aes(stage,mean_log_expression,colour=subset))+geom_line(data=m,aes(group=subset),linewidth=.4)+geom_point(size=1.5,position=position_dodge(width=.3))+scale_colour_manual(values=subcols)+scale_x_discrete(drop=FALSE)+labs(title=g,x=NULL,y='Pseudobulk log2(CPM + 1)')+theme(axis.text.x=element_text(angle=45,hjust=1),plot.title=element_text(face='italic'))+guides(colour=guide_legend(nrow=2))
 savepanel(p,'S2_development_robustness',paste0('within_state_',g),110,75)
}
p<-ggplot(count,aes(stage,original_id,fill=n_cells))+geom_tile(colour='white',linewidth=.2)+facet_wrap(~subset,ncol=1)+scale_fill_gradient(low='#F3E6DB',high='#A95731',trans='log10',name='Cells')+labs(title='Recovered original units and state coverage',x=NULL,y='Original sample / library ID')+theme(axis.text.x=element_text(angle=45,hjust=1),axis.text.y=element_text(size=6),strip.background=element_blank(),strip.text=element_text(size=7),legend.position='right')
savepanel(p,'S2_development_robustness','original_unit_coverage',110,155)
# KO: exactly reproduce original full lipid program before sensitivity checks.
zscore<-function(d,genes){p<-ref[ref$gene%in%genes & ref$reference_sd>0,];stopifnot(nrow(p)==length(genes));m<-as.matrix(d[,paste0('log_',p$gene),drop=FALSE]);colnames(m)<-p$gene;rowMeans(sweep(sweep(m,2,p$reference_mean,'-'),2,p$reference_sd,'/'))}
lip<-sets$gene[sets$program=='Lipid_uptake_synthesis'];ko$lipid_full<-zscore(ko,lip)
ks<-aggregate(lipid_full~sample_id,ko,mean);old<-readtab('10_CHECK2_KO_hypothalamus_component_scores_by_sample.csv');chk<-merge(ks,old,by='sample_id');stopifnot(nrow(chk)==6,max(abs(chk$lipid_full-chk$check_lipid_uptake_synthesis))<1e-8)
ksub<-list('All QC-pass'=rep(TRUE,nrow(ko)),'Core states 0 + 1'=ko$final_celltype%in%c('Core_microglia_state_0','Core_microglia_state_1'))
kprofiles<-list();loo<-list();kcounts<-list()
for(s in names(ksub))for(id in unique(ko$sample_id)){
 z<-ko[ksub[[s]]&ko$sample_id==id,];if(!nrow(z))next
 kcounts[[paste(s,id)]]<-data.frame(subset=s,sample_id=id,genotype=z$genotype[1],n_cells=nrow(z),plotted=nrow(z)>=10)
 if(nrow(z)<10)next
 for(pr in programs){gs<-sets$gene[sets$program==pr];v<-zscore(z,gs);kprofiles[[paste(s,id,pr)]]<-data.frame(subset=s,sample_id=id,genotype=z$genotype[1],n_cells=nrow(z),program=pr,score=mean(v))}
 for(drop in c('NONE',lip)){gs<-setdiff(lip,drop);loo[[paste(s,id,drop)]]<-data.frame(subset=s,sample_id=id,genotype=z$genotype[1],n_cells=nrow(z),dropped_gene=drop,score=mean(zscore(z,gs)))}
}
kp<-do.call(rbind,kprofiles);kl<-do.call(rbind,loo);kc<-do.call(rbind,kcounts)
write.csv(kp,file.path(src,'KO_within_state_program_profiles.csv'),row.names=FALSE);write.csv(kl,file.path(src,'KO_lipid_leave_one_gene_out.csv'),row.names=FALSE);write.csv(kc,file.path(src,'KO_subset_cell_counts.csv'),row.names=FALSE)
contrasts<-list()
for(s in names(ksub))for(drop in unique(kl$dropped_gene)){
 z<-kl[kl$subset==s&kl$dropped_gene==drop,];wt<-mean(z$score[z$genotype=='WT']);for(geno in c('Stat1-null','Irf1-null'))contrasts[[paste(s,drop,geno)]]<-data.frame(subset=s,dropped_gene=drop,genotype=geno,n_WT=sum(z$genotype=='WT'),n_KO=sum(z$genotype==geno),delta_KO_minus_WT=mean(z$score[z$genotype==geno])-wt)
}
contrasts<-do.call(rbind,contrasts);write.csv(contrasts,file.path(src,'KO_lipid_sensitivity_contrasts.csv'),row.names=FALSE)
for(s in names(ksub)){
 z<-kl[kl$subset==s,];z$dropped_gene<-factor(z$dropped_gene,levels=c('NONE',lip));z$genotype<-factor(z$genotype,levels=names(colko))
 p<-ggplot(z,aes(dropped_gene,score,colour=genotype))+geom_point(size=1.8,position=position_dodge(width=.4))+scale_colour_manual(values=colko)+scale_x_discrete(labels=c(NONE='Full set',Lpl='-Lpl',Fabp5='-Fabp5',Srebf2='-Srebf2'))+labs(title=paste0('Lipid robustness: ',s),x=NULL,y='Mean frozen-reference program z')
 savepanel(p,'S3_KO_robustness',if(s=='All QC-pass')'lipid_leave_one_gene_out_all'else'lipid_leave_one_gene_out_core',95,65)
}
kp$genotype<-factor(kp$genotype,levels=names(colko))
for(pr in programs){z<-kp[kp$program==pr,];p<-ggplot(z,aes(genotype,score,colour=genotype))+geom_point(size=1.8,position=position_dodge(width=.25))+facet_wrap(~subset,nrow=1)+scale_colour_manual(values=colko)+labs(title=pt[pr],x=NULL,y='Mean frozen-reference program z')+theme(legend.position='none',strip.background=element_blank(),strip.text=element_text(size=7),axis.text.x=element_text(angle=30,hjust=1));savepanel(p,'S3_KO_robustness',paste0('within_core_',pr),105,65)}
de<-readtab('10_CHECK2_KO_program_genes_pseudobulk_DE.csv');de<-de[de$gene%in%lip,];de$gene<-factor(de$gene,levels=lip);de$sig<-ifelse(de$FDR<.05,'FDR < 0.05','FDR >= 0.05')
p<-ggplot(de,aes(gene,logFC,colour=KO,shape=sig))+geom_hline(yintercept=0,colour='grey75',linewidth=.3)+geom_point(size=2.2,position=position_dodge(width=.35))+scale_colour_manual(values=colko)+scale_shape_manual(values=c('FDR < 0.05'=16,'FDR >= 0.05'=1))+labs(title='Lipid genes: pseudobulk effects',x=NULL,y='KO versus WT log2 fold change')+theme(axis.text.x=element_text(face='italic'))
savepanel(p,'S3_KO_robustness','lipid_gene_effects_with_FDR',80,65)
# Cross-context replication information belongs in the supplement; no extra p values.
manifest<-readtab('comparison_replication_manifest.csv');manifest$comparison<-sub('adult_WT_','WT: ',manifest$comparison);manifest$comparison<-sub('adult_KO_','KO: ',manifest$comparison);manifest$comparison<-sub('aging_','Age: ',manifest$comparison);manifest$comparison<-sub('AD_hypothalamus_','AD: ',manifest$comparison);manifest$comparison<-gsub('Hypothalamus','HY',manifest$comparison);manifest$comparison<-gsub('Cortex','CTX',manifest$comparison);manifest$comparison<-gsub('_',' ',manifest$comparison);manifest$comparison<-factor(manifest$comparison,levels=rev(manifest$comparison))
long<-rbind(data.frame(comparison=manifest$comparison,group='Reference',n=manifest$n_reference_samples),data.frame(comparison=manifest$comparison,group='Test',n=manifest$n_test_samples))
p<-ggplot(long,aes(n,comparison,colour=group))+geom_point(position=position_dodge(width=.4),size=2)+scale_colour_manual(values=c(Reference='#777777',Test='#377D92'))+scale_x_continuous(breaks=1:3,limits=c(.6,3.4))+labs(title='Biological-sample counts by comparison',x='Samples per group',y=NULL)+theme(axis.text.y=element_text(size=6))
savepanel(p,'S4_context_design','comparison_replication',130,95)
write.csv(do.call(rbind,index),file.path(root,'panel_index.csv'),row.names=FALSE)
writeLines(c('KO full lipid score matches Step 10 to <1e-8.','Development uses recovered orig.ident IDs; these are not asserted to be independent animals.','Development sample/subset units with fewer than 5 cells and KO subsets with fewer than 10 cells are not plotted.','No cells were split into artificial replicates; no new significance tests were computed.'),file.path(src,'validation.txt'))
writeLines(capture.output(sessionInfo()),file.path(src,'R_session_info.txt'))
print(contrasts)
