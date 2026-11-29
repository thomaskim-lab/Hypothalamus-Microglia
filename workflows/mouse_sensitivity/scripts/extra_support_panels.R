read_input<-function(path,...){
 if(is.character(path)){
  if(!file.exists(path)&&file.exists(paste0(path,'.gz')))path<-paste0(path,'.gz')
  if(grepl('\\.gz$',path))path<-gzfile(path)
 }
 utils::read.csv(path,...)
}
suppressPackageStartupMessages(library(ggplot2))
sf<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]);root<-normalizePath(file.path(dirname(sf),'..'),winslash='/',mustWork=TRUE);src<-file.path(root,'source_data')
theme_set(theme_classic(base_size=8,base_family='sans')+theme(plot.title=element_text(size=9,face='bold'),plot.margin=margin(5,5,5,5),legend.position='bottom',legend.title=element_blank(),legend.text=element_text(size=7)))
index<-read_input(file.path(root,'panel_index.csv'))
savep<-function(p,folder,name,w=95,h=65){path<-file.path(root,'panels',folder);dir.create(path,recursive=TRUE,showWarnings=FALSE);ggsave(file.path(path,paste0(name,'.pdf')),p,width=w,height=h,units='mm',device=cairo_pdf,bg='white');ggsave(file.path(path,paste0(name,'.png')),p,width=w,height=h,units='mm',dpi=600,type='cairo',bg='white');index<<-rbind(index,data.frame(supplement=folder,panel=name,width_mm=w,height_mm=h));cat('Saved',name,'\n')}
a<-read_input(file.path(src,'adult_WT_scRNA_microglia_scored_metadata.csv'))
a$status<-ifelse(a$final_qc_flag=='pass','QC-pass','Flagged QC axes');z<-as.data.frame(table(a$sample_id,a$status));names(z)<-c('sample','status','n')
p<-ggplot(z,aes(sample,n,fill=status))+geom_col(width=.7)+scale_fill_manual(values=c('QC-pass'='#377D92','Flagged QC axes'='#BBBBBB'))+labs(title='Adult regional reference: cell retention',x=NULL,y='Microglial cells')
savep(p,'S1_adult_robustness','sample_cell_retention',80,65);write.csv(z,file.path(src,'adult_reference_cell_retention.csv'),row.names=FALSE)
k<-read_input(file.path(src,'KO_subset_cell_counts.csv'));k$sample_id<-factor(k$sample_id,levels=c('TKI1','TKI2','TKH2','TKH3','TKH6','TKH7'))
p<-ggplot(k,aes(sample_id,n_cells,colour=subset))+geom_point(size=2,position=position_dodge(width=.35))+scale_colour_manual(values=c('All QC-pass'='#777777','Core states 0 + 1'='#377D92'))+labs(title='KO sensitivity: cell coverage',x=NULL,y='Cells per biological sample')
savep(p,'S3_KO_robustness','sample_subset_cell_coverage',90,65)
g<-read_input(file.path(src,'development_subset_gene_profiles.csv'));stages<-c('E8.5','E11.5','E12.5','E13.5','E14.5','E15.5','E16.5','E18.5','P4','P8')
for(gene in c('Gpr65','Csf2ra','Tspo')){
 z<-g[g$subset=='Mature annotation'&g$gene==gene,];w<-rbind(transform(z,threshold='At least 5 cells'),transform(z[z$n_cells>=10,],threshold='At least 10 cells'));w$stage<-factor(w$stage,levels=stages);m<-aggregate(mean_log_expression~threshold+stage,w,mean)
 p<-ggplot(w,aes(stage,mean_log_expression,colour=threshold))+geom_line(data=m,aes(group=threshold),linewidth=.4)+geom_point(position=position_dodge(width=.3),size=1.5)+scale_colour_manual(values=c('At least 5 cells'='#A13F60','At least 10 cells'='#377D92'))+scale_x_discrete(drop=FALSE)+labs(title=paste0(gene,': mature-state coverage sensitivity'),x=NULL,y='Pseudobulk log2(CPM + 1)')+theme(axis.text.x=element_text(angle=45,hjust=1))
 savep(p,'S2_development_robustness',paste0('cell_threshold_',gene),110,70)
}
v<-read_input(file.path(src,'external_E15_marker_overlap.csv'));v$external_cluster<-factor(v$external_cluster,levels=sort(unique(v$external_cluster)));v$our_state_display<-gsub('\n',' ',v$our_state_display)
p<-ggplot(v,aes(external_cluster,our_state_display,fill=jaccard))+geom_tile(colour='white',linewidth=.3)+scale_fill_gradient(low='white',high='#725A9C',limits=c(0,max(v$jaccard)),name='Jaccard')+labs(title='External E15 marker-set correspondence',x='External cluster',y=NULL)+theme(axis.text.y=element_text(size=7),legend.title=element_text(size=7))
savep(p,'S2_development_robustness','external_E15_marker_correspondence',105,75)
write.csv(index,file.path(root,'panel_index.csv'),row.names=FALSE)
