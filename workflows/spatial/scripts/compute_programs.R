sf<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
root<-normalizePath(file.path(dirname(sf),'..'),winslash='/',mustWork=TRUE)
read_source<-function(name)read.csv(gzfile(file.path(root,'source_data',paste0(name,'.csv.gz'))),check.names=FALSE)
write_source<-function(d,name){con<-gzfile(file.path(root,'source_data',paste0(name,'.csv.gz')),'wt');on.exit(close(con));write.csv(d,con,row.names=FALSE)}
sets<-read_source('program_gene_sets');ref<-read_source('reference_program_means')
programs<-c('Sensing_primary','Canonical_maturation','Lipid_uptake_synthesis','Cholesterol_efflux')
means<-list();coverage<-list();limits<-list()
genes<-list(Adult=c('Gpr65','Csf2ra','Lpl','Abca1','Sall1','Mrc1','Fabp5','Abcg1','Agrp','Pomc','Nr5a1','Rax','Nkx2-1','Emx1','Foxg1','Tbr1'),embryo=c('Aif1','Cx3cr1','Csf1r','Hexb','P2ry12','Sall1','Tmem119','Fcrls','Tspo','Emp3','Ctla2b','Raet1e','Gpr65','Csf2ra','Mrc1','Lyve1','Fabp5','Lpl','Apoe','Abca1'))
for(n in c('Adult','E13','E16')){
 d<-read_source(paste0(n,'_spatial_source'));ix<-paste0('source_X_',c('Aif1','Cx3cr1','Csf1r','Hexb'))
 support<-rowSums(d[,ix]>0)>=2 & rowSums(d[,ix[1:3]]>0)>=1
 stopifnot(all(as.logical(d$myeloid_supported)==support));d$myeloid_supported<-support
 if(n=='Adult'){
  x<-(d$spatial_x-min(d$spatial_x))/diff(range(d$spatial_x));y<-(d$spatial_y-min(d$spatial_y))/diff(range(d$spatial_y))
  d$region_plot<-ifelse(x<=.28&y>=.72,'Hypothalamus',ifelse(y<=.22|(x>=.85&y<=.80),'Cortex','Other'))
 }else if(n=='E16')d$region_plot<-ifelse(d$region=='Hy','Hypothalamus',ifelse(d$region=='Die','Diencephalon',ifelse(d$region%in%c('Pall','Pall VZ'),'Cortex','Other')))
 for(pr in programs){
  defined<-sets$gene[sets$program==pr];used<-defined[paste0('source_X_',defined)%in%names(d)]
  stopifnot(length(used)>0);d[[pr]]<-rowMeans(d[,paste0('source_X_',used),drop=FALSE])
  coverage[[paste(n,pr)]]<-data.frame(dataset=n,program=pr,n_present=length(used),n_defined=length(defined),genes_used=paste(used,collapse=';'),missing=paste(setdiff(defined,used),collapse=';'))
  if(n!='E13')for(r in if(n=='Adult')c('Hypothalamus','Cortex')else c('Hypothalamus','Diencephalon','Cortex')){
   z<-d[support&d$region_plot==r,];means[[paste(n,pr,r)]]<-data.frame(dataset=n,program=pr,region=r,n=nrow(z),mean=mean(z[[pr]]),median=median(z[[pr]]))
  }
 }
 for(g in c(if(n=='Adult')genes$Adult else genes$embryo,if(n!='Adult')programs else character(0))){
  my<-g%in%programs;v<-d[[if(my)g else paste0('source_X_',g)]];v<-v[v>0&(!my|support)]
  limits[[paste(n,g,my)]]<-data.frame(dataset=n,feature=g,view=if(my)'myeloid_supported'else'all_tissue',positive_units=length(v),total_units=if(my)sum(support)else nrow(d),upper_color_limit=if(length(v))as.numeric(quantile(v,.99))else NA)
 }
 write_source(d,paste0(n,'_spatial_source'))
}
means<-do.call(rbind,means);chk<-merge(ref,means,by=c('dataset','program','region'))
stopifnot(nrow(chk)==nrow(ref),all(chk$n.x==chk$n.y),max(abs(chk$mean.x-chk$mean.y))<1e-10)
write_source(means,'regional_program_means');write_source(do.call(rbind,coverage),'program_coverage');write_source(do.call(rbind,limits),'panel_detection_and_scales')
dir.create(file.path(root,'analysis'),showWarnings=FALSE)
write.csv(means,file.path(root,'analysis/regional_program_means.csv'),row.names=FALSE)
write.csv(do.call(rbind,coverage),file.path(root,'analysis/program_coverage.csv'),row.names=FALSE)
write.csv(do.call(rbind,limits),file.path(root,'analysis/panel_detection_and_scales.csv'),row.names=FALSE)
writeLines(c('Program means agree with the archived analysis within 1e-10.','Region counts and marker-support masks agree.','No inferential tests were computed.'),file.path(root,'analysis/validation.txt'))
cat('Program analysis and figure metadata verified.\n')
