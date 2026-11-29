suppressPackageStartupMessages(library(ggplot2))
sf<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
root<-normalizePath(file.path(dirname(sf),'..'),winslash='/',mustWork=TRUE)
theme_set(theme_classic(base_size=8,base_family='sans'))
D<-setNames(lapply(c('Adult','E13','E16'),function(n)read.csv(gzfile(file.path(root,'source_data',paste0(n,'_spatial_source.csv.gz'))),check.names=FALSE)),c('Adult','E13','E16'))
stats<-read.csv(gzfile(file.path(root,'source_data/regional_program_means.csv.gz')))
programs<-c('Sensing_primary','Canonical_maturation','Lipid_uptake_synthesis','Cholesterol_efflux')
ptitles<-c('Sensing','Maturation','Lipid uptake / synthesis','Efflux-associated')
cols<-c(Hypothalamus='#C56A36',Diencephalon='#398694',Cortex='#725A9C',Other='#DFDFDF')
manifest<-list();metadata<-list()
export<-function(p,folder,name,w=65,h=65){
 force(p)
 path<-file.path(root,'figures',folder);dir.create(path,recursive=TRUE,showWarnings=FALSE)
 manifest[[paste(folder,name)]]<<-data.frame(folder=folder,panel=name,width_mm=w,height_mm=h,preview_dpi=600)
 if('--refine' %in% commandArgs() && !(name %in% c('anatomical_ROIs','anatomy_with_cortex') || grepl('^(program_|regional_)',name)))return(invisible(NULL))
 ggsave(file.path(path,paste0(name,'.pdf')),p,device=cairo_pdf,width=w,height=h,units='mm',bg='white')
 ggsave(file.path(path,paste0(name,'.png')),p,width=w,height=h,units='mm',dpi=600,bg='white',type='cairo')
 cat(folder,name,'\n')
}
mt<-theme_void(base_size=8,base_family='sans')+theme(plot.title=element_text(size=9,face='bold',hjust=.5,margin=margin(b=3)),plot.margin=margin(4,4,4,4),legend.position='bottom',legend.text=element_text(size=7),legend.title=element_text(size=7),legend.margin=margin(0,0,0,0))
bg<-function(d,title){ggplot(d,aes(spatial_x,spatial_y))+geom_point(colour='#DDDDDD',size=if(nrow(d)>10000).17 else .45,stroke=0)+scale_y_reverse()+coord_equal(expand=FALSE)+labs(title=title)+mt}
gene<-function(n,g,myeloid=FALSE){
 d<-D[[n]];key<-if(g%in%programs)g else paste0('source_X_',g);stopifnot(key%in%names(d))
 d$value<-d[[key]];z<-d[d$value>0 & (!myeloid|d$myeloid_supported),];cap<-if(nrow(z))as.numeric(quantile(z$value,.99)) else 1
 title<-if(g%in%programs)ptitles[match(g,programs)] else g
 p<-bg(d,title)
 if(myeloid)p<-p+geom_point(data=d[d$myeloid_supported,],colour='#858585',size=.75,stroke=0)
 if(nrow(z)){
  z$display<-pmin(z$value,cap)
  p<-p+geom_point(data=z[order(z$value),],aes(colour=display),size=if(myeloid)1.3 else if(nrow(d)>10000).42 else .8,stroke=0)+scale_colour_gradient(low='#DBA0AE',high='#800D32',limits=c(0,cap),breaks=c(0,cap),labels=c('0',formatC(cap,format='f',digits=2)),name=if(g%in%programs)'Mean log expression' else 'Log expression')+guides(colour=guide_colourbar(barwidth=grid::unit(22,'mm'),barheight=grid::unit(2,'mm'),title.position='top',title.hjust=.5))
 }else p<-p+labs(caption='No detected expression')+theme(plot.caption=element_text(size=7,hjust=.5))
 if(!g%in%programs)p<-p+theme(plot.title=element_text(face='italic'))
 metadata[[paste(n,g,myeloid)]]<<-data.frame(dataset=n,feature=g,view=if(myeloid)'myeloid_supported' else 'all_tissue',positive_units=nrow(z),total_units=if(myeloid)sum(d$myeloid_supported) else nrow(d),upper_color_limit=if(nrow(z))cap else NA)
 p
}
regions<-function(n){
 d<-D[[n]];p<-bg(d,if(n=='Adult')'Adult coronal section' else 'E16.5')
 p+geom_point(aes(colour=factor(region_plot,levels=names(cols))),size=if(n=='Adult').7 else .26,stroke=0)+scale_colour_manual(values=cols,labels=c(Hypothalamus=if(n=='Adult')'Hypothalamic ROI' else 'Hypothalamus',Diencephalon='Diencephalon',Cortex=if(n=='Adult')'Cortical ROI' else 'Developing cortex',Other='Other'),name=NULL)+guides(colour=guide_legend(ncol=2,override.aes=list(size=2)))+theme(legend.key.height=grid::unit(3,'mm'),legend.key.width=grid::unit(3,'mm'))
}
support<-function(n){d<-D[[n]];bg(d,'Myeloid-marker support')+geom_point(data=d[d$myeloid_supported,],colour='#254D5A',size=if(n=='Adult').8 else 1.1,stroke=0)}
# No error bars: each dot is a regional mean from one section, not an animal replicate.
score<-function(n,i){
 z<-stats[stats$dataset==n & stats$program==programs[i],];z$region<-factor(z$region,levels=c('Hypothalamus','Diencephalon','Cortex'))
 ggplot(z,aes(region,mean,colour=region))+geom_point(size=2.5)+scale_colour_manual(values=cols)+scale_x_discrete(labels=c(Hypothalamus='HY',Diencephalon='Die',Cortex=if(n=='E16')'Dev. cortex' else 'Cortex'))+scale_y_continuous(limits=c(0,max(z$mean)*1.2),expand=expansion(mult=0),breaks=pretty(c(0,max(z$mean)*1.2),n=4))+labs(title=ptitles[i],x=NULL,y='Mean program expression')+theme(legend.position='none',plot.title=element_text(size=9,face='bold',hjust=.5),axis.text=element_text(size=8,colour='#222222'),axis.title.y=element_text(size=8),axis.line=element_line(linewidth=.35),axis.ticks=element_line(linewidth=.35),plot.margin=margin(6,6,4,4))
}
export(regions('Adult'),'adult_visium','anatomical_ROIs',70,85)
export(support('Adult'),'adult_visium','myeloid_support')
for(i in 1:4)export(score('Adult',i),'adult_visium',paste0('program_',programs[i]),60,55)
for(g in c('Gpr65','Csf2ra','Lpl','Abca1','Sall1','Mrc1','Fabp5','Abcg1'))export(gene('Adult',g),'adult_visium',g)
for(g in c('Agrp','Pomc','Nr5a1','Rax','Nkx2-1','Emx1','Foxg1','Tbr1'))export(gene('Adult',g),'adult_landmarks',g)
emb<-c('Aif1','Cx3cr1','Csf1r','Hexb','P2ry12','Sall1','Tmem119','Fcrls','Tspo','Emp3','Ctla2b','Raet1e','Gpr65','Csf2ra','Mrc1','Lyve1','Fabp5','Lpl','Apoe','Abca1')
for(n in c('E13','E16')){
 folder<-paste0('development_',n)
 export(support(n),folder,'myeloid_support')
 for(g in emb)export(gene(n,g),folder,g)
 for(i in 1:4)export(gene(n,programs[i],TRUE),folder,paste0('myeloid_program_',programs[i]),70,65)
 if(n=='E16'){
  export(regions(n),folder,'anatomy_with_cortex',85,65)
  for(i in 1:4)export(score(n,i),folder,paste0('regional_',programs[i]),65,55)
 }
}
# Atlas maps use measured coordinates in mm; physical scale bars are valid here.
m<-read.csv(gzfile(file.path(root,'source_data/Allen_anatomy_background.csv.gz')),colClasses=c(cell_label='character'))
e<-read.csv(gzfile(file.path(root,'source_data/Allen_immune_cells.csv.gz')),colClasses=c(cell_label='character'))
sel<-read.csv(gzfile(file.path(root,'source_data/Allen_selected_sections.csv.gz')))
ac<-c(POA='#C3B7D9',PVH='#8CBFC5',ARH='#DDA184',VMH='#ACBE90',DMH='#C5B699',LHA='#ACC1DC',ME='#DCA8C0','Other HY'='#DADADA')
al<-c(POA='POA',PVH='PVN',ARH='ARC',VMH='VMH',DMH='DMH',LHA='LH',ME='ME')
for(j in 1:3){
 sec<-sel$brain_section_label[j];z<-m[m$brain_section_label==sec,];h<-z[!is.na(z$division)&z$division=='HY',]
 h$anatomy<-ifelse(h$structure%in%c('MPO','LPO','MPN','ADP','AVP','AVPV','MEPO','VLPO'),'POA',ifelse(h$structure%in%names(al),h$structure,'Other HY'))
 q<-e[e$brain_section_label==sec&!is.na(e$division)&e$division=='HY',];q$identity<-ifelse(q$subclass=='334 Microglia NN','Microglia','BAM')
 lab<-aggregate(cbind(x,y)~anatomy,h[h$anatomy!='Other HY',],median);lab$label<-al[lab$anatomy]
 keep<-list(c('POA','LHA'),c('PVH','LHA'),c('ARH','VMH','DMH','LHA','ME'))[[j]];lab<-lab[lab$anatomy%in%keep,]
 xb<-min(z$x)+.05*diff(range(z$x));yb<-max(z$y)-.02*diff(range(z$y))
 title<-c('Preoptic','Paraventricular','Tuberal')[j]
 base<-ggplot(z,aes(x,y))+geom_point(colour='#E7E7E7',size=.15,stroke=0)+scale_y_reverse()+coord_equal()+mt+labs(title=title)
 bar<-list(annotate('segment',x=xb,xend=xb+.5,y=yb,yend=yb,linewidth=.6),annotate('text',x=xb+.25,y=yb,label='0.5 mm',vjust=-.7,size=2.5))
 p<-base+geom_point(data=h,aes(colour=anatomy),size=.35,stroke=0)+scale_colour_manual(values=ac,guide='none')+geom_point(data=q,aes(shape=identity),size=1.25,stroke=.4,colour='#252525')+scale_shape_manual(values=c(Microglia=16,BAM=2),name=NULL)+geom_label(data=lab,aes(label=label),size=2.5,label.padding=grid::unit(.06,'lines'),fill='white',linewidth=0)+bar
 export(p,'adult_allen',paste0('anatomy_',title),75,80)
 for(g in c('Sall1','Lpl')){
  a<-q[q$identity=='Microglia',];a$value<-log1p(a[[g]]);a<-a[order(a$value),]
  p<-base+geom_point(data=a,aes(colour=value),size=1.6,stroke=0)+scale_colour_gradient(low='#AEAEAE',high='#800D32',limits=c(0,max(log1p(e[[g]]))),name='log1p(measured value)')+guides(colour=guide_colourbar(barwidth=grid::unit(25,'mm'),barheight=grid::unit(2,'mm'),title.position='top'))+bar+labs(title=paste0(g,' | ',title))
  export(p,'adult_allen',paste0(g,'_',title),75,80)
 }
}
write.csv(do.call(rbind,manifest),file.path(root,'figures/panel_index.csv'),row.names=FALSE)
write.csv(do.call(rbind,metadata),file.path(root,'figures/panel_detection_and_scales.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(root,'figures/R_session_info.txt'))
writeLines(capture.output(warnings()),file.path(root,'figures/render_warnings.txt'))
