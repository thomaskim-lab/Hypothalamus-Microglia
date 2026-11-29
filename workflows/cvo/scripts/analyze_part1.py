"""Part 1: descriptive comparison with Van Hove et al. 2026.

Run: python scripts/analyze_part1.py [--output-root PATH]
Dependencies: numpy, scipy, pandas, matplotlib. See README.md for provenance.
No cell-level hypothesis tests, reclustering or transferred reference parameters.
"""
import argparse, json, sys, os, tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR',str(Path(tempfile.gettempdir())/'vanhove_part1_matplotlib'))
import numpy as np
import pandas as pd
from scipy.sparse import load_npz,coo_matrix
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

PROGRAMS={
 'Sensing':['Gpr65','Csf2ra','Lat2','Bcl2a1a','Tspo','Ctla2b'],
 'Maturation':['P2ry12','P2ry13','Fcrls','Tmem119','Sall1','Siglech'],
 'Lipid uptake/synthesis':['Lpl','Fabp5','Srebf2'],
 'Efflux':['Abca1','Abcg1'],
 'BAM identity':['Mrc1','Lyve1','Pf4','Cd163','F13a1']}
CONTEXT=['Clec7a','Gpnmb','Spp1','Apoe','Lgals3','Axl','Csf1r','Hexb']
STATES=['WB-MGLIA','CVO-MGLIA (1)','CVO-MGLIA (2)','CVO-MGLIA (3)','CVO-MGLIA (4)','Hi-BAM','Lo-BAM']
TISSUES=['WB','AP','ME']
SAMPLE={'WB':'GSM9863661','AP':'GSM9863660','ME':'GSM9863659'}
MIN_CELLS=10
COLORS={'WB':'#545C68','AP':'#008A9A','ME':'#C66736'}

def savefig(fig,name,out):
    for ext in ['pdf','svg','png']:
        fig.savefig(out/'figures'/f'{name}.{ext}',dpi=600 if ext=='png' else 150,
                    facecolor='white')
    fig.savefig(out/'figures'/f'{name}_preview.png',dpi=140,facecolor='white')
    plt.close(fig)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output-root',type=Path,default=ROOT)
    out=ap.parse_args().output_root
    for sub in ['figures','tables','reports']: (out/sub).mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.titlesize':10,
       'axes.labelsize':8,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none',
       'axes.spines.top':False,'axes.spines.right':False})
    m=pd.read_csv(ROOT/'source_data/cell_metadata.csv')
    feat=pd.read_csv(ROOT/'source_data/features.csv')
    x=load_npz(ROOT/'source_data/retained_counts.npz').tocsc()
    assert x.shape==(len(feat),len(m)) and m.cell_id.is_unique
    assert np.all(np.isfinite(x.data)) and np.all(x.data>=0)
    expected=m.tissue.map({'ME':'GSM9863659','AP':'GSM9863660','WB':'GSM9863661'})
    assert all(f.startswith(e) for f,e in zip(m.best_library_file,expected))
    # Collapse duplicate symbols by summing raw UMIs before normalization.
    symbols=list(dict.fromkeys(feat.gene)); lookup={g:i for i,g in enumerate(symbols)}
    collapse=coo_matrix((np.ones(len(feat)),([lookup[g] for g in feat.gene],np.arange(len(feat)))),
                         shape=(len(symbols),len(feat))).tocsr()
    x=(collapse@x).tocsc(); total=np.asarray(x.sum(axis=0)).ravel()
    assert np.all(total>0)
    genes=list(dict.fromkeys(sum(PROGRAMS.values(),[])+CONTEXT+['Acsl1',
      'Ifit3','Irf7','Isg15','Ifi27l2a','Ifi204','Ifitm3','Ccl12','Cd72','Cybb','Cd74',
      'Itgax','Cst7','Lilrb4a','Cd9','Cd63','Lyz2','Khdrbs3','Csmd3','Upk1b','Sema4b']))
    available=[g for g in genes if g in lookup]
    raw=x[[lookup[g] for g in available]].toarray().T
    log=np.log1p(raw/total[:,None]*10000)
    exp=pd.DataFrame(log,columns=available); detected=pd.DataFrame(raw>0,columns=available)
    params=pd.DataFrame({'gene':available,'mean_log1p_10k':log.mean(0),
                         'sd_log1p_10k':log.std(0,ddof=1)})
    params.to_csv(out/'tables/within_dataset_standardization.csv',index=False)
    z=pd.DataFrame((log-log.mean(0))/np.where(log.std(0,ddof=1)>0,log.std(0,ddof=1),1),columns=available)
    audit=[]
    for prog,gs in PROGRAMS.items():
        assert all(g in available for g in gs),f'Missing fixed program gene: {prog}'
        m[prog]=z[gs].mean(axis=1)
        for g in gs: audit.append({'program':prog,'gene':g,'in_matrix':True,'detected_cells':int(detected[g].sum())})
    for g in CONTEXT+['Acsl1']:
        audit.append({'program':'Acsl1 (separate)' if g=='Acsl1' else 'Context',
                      'gene':g,'in_matrix':g in available,
                      'detected_cells':int(detected[g].sum()) if g in available else np.nan})
    pd.DataFrame(audit).to_csv(out/'tables/gene_availability.csv',index=False)
    m['sample_id']=m.tissue.map(SAMPLE)
    m['is_microglia']=m.cell_type.str.contains('MGLIA')
    m['sall1_high']=False;m['bam_low']=False
    thresholds=[]
    for tissue in TISSUES:
        idx=m.index[(m.tissue==tissue)&m.is_microglia]
        positive=exp.loc[idx,'Sall1']; positive=positive[positive>0]
        q=positive.quantile(.75); med=m.loc[idx,'BAM identity'].median()
        m.loc[idx,'sall1_high']=(exp.loc[idx,'Sall1']>=q)&(exp.loc[idx,'Sall1']>0)
        m.loc[idx,'bam_low']=m.loc[idx,'BAM identity']<=med
        thresholds.append({'tissue':tissue,'sample_id':SAMPLE[tissue],
          'positive_sall1_cells':len(positive),'sall1_q75_positive_log1p_10k':q,
          'bam_median_zscore':med,'microglia_cells':len(idx)})
    m['filtered']=m.is_microglia&m.sall1_high&m.bam_low
    common_q=thresholds[0]['sall1_q75_positive_log1p_10k']
    m['filtered_common_sall1_threshold']=m.is_microglia&m.bam_low&(exp.Sall1>=common_q)&(exp.Sall1>0)
    pd.DataFrame(thresholds).to_csv(out/'tables/filter_thresholds.csv',index=False)
    m.to_csv(out/'tables/cell_scores_and_filter_flags.csv.gz',index=False)
    score=[];expr=[]
    for (t,s),sub in m.groupby(['tissue','cell_type'],sort=False):
        idx=sub.index
        for p in PROGRAMS:
            score.append({'sample_id':SAMPLE[t],'tissue':t,'population':s,'n_cells':len(idx),
              'adequate_cells':len(idx)>=MIN_CELLS,'program':p,'mean_score':sub[p].mean(),
              'median_score':sub[p].median(),'n_independent_libraries':1})
        for g in genes:
            expr.append({'sample_id':SAMPLE[t],'tissue':t,'population':s,'n_cells':len(idx),
              'adequate_cells':len(idx)>=MIN_CELLS,'gene':g,'available':g in available,
              'mean_log1p_10k':exp.loc[idx,g].mean() if g in available else np.nan,
              'detection_percent':detected.loc[idx,g].mean()*100 if g in available else np.nan,
              'mean_gene_z':z.loc[idx,g].mean() if g in available else np.nan})
    scores=pd.DataFrame(score);expression=pd.DataFrame(expr)
    scores.to_csv(out/'tables/program_scores_by_sample_population.csv',index=False)
    expression.to_csv(out/'tables/gene_expression_by_sample_population.csv',index=False)
    m.groupby(['sample_id','tissue','cell_type'],sort=False).agg(n_cells=('cell_id','size'),
      sall1_positive=('cell_id',lambda ids:int((exp.loc[ids.index,'Sall1']>0).sum())),
      sall1_high_bam_low=('filtered','sum')).reset_index().to_csv(out/'tables/population_cell_counts.csv',index=False)
    rows=[];loo=[];corr=[]
    for t in TISSUES:
        tidx=m.tissue==t
        masks={'All annotated microglia':tidx&m.is_microglia,
          'SALL1-high/BAM-low microglia':tidx&m.filtered,
          'CVO microglia, all states':tidx&m.cell_type.str.startswith('CVO-'),
          'CVO microglia, SALL1-high/BAM-low':tidx&m.filtered&m.cell_type.str.startswith('CVO-'),
          'Microglia, common WB SALL1 threshold':tidx&m.filtered_common_sall1_threshold,
          'CVO microglia, common WB SALL1 threshold':tidx&m.filtered_common_sall1_threshold&m.cell_type.str.startswith('CVO-'),
          'Hi-BAM':tidx&(m.cell_type=='Hi-BAM'),'Lo-BAM':tidx&(m.cell_type=='Lo-BAM')}
        for s in STATES:
            masks[s]=tidx&(m.cell_type==s)
            if 'MGLIA' in s: masks[s+' | SALL1-high/BAM-low']=tidx&(m.cell_type==s)&m.filtered
        for label,mask in masks.items():
            idx=m.index[mask]; n=len(idx)
            for p in PROGRAMS:
                rows.append({'sample_id':SAMPLE[t],'tissue':t,'population_or_subset':label,'n_cells':n,
                   'adequate_cells':n>=MIN_CELLS,'program':p,
                   'mean_score':m.loc[idx,p].mean() if n else np.nan})
            for omit in [None]+PROGRAMS['Sensing']:
                gs=[g for g in PROGRAMS['Sensing'] if g!=omit]
                loo.append({'sample_id':SAMPLE[t],'tissue':t,'population_or_subset':label,
                    'n_cells':n,'adequate_cells':n>=MIN_CELLS,'omitted_gene':omit or 'None (full)',
                    'mean_score':z.loc[idx,gs].mean(axis=1).mean() if n else np.nan})
        idx=m.index[tidx&m.is_microglia]
        for p in ['Lipid uptake/synthesis','Maturation','BAM identity']:
            corr.append({'sample_id':SAMPLE[t],'tissue':t,'comparison':f'Sensing vs {p}',
              'n_cells':len(idx),'spearman_rho':spearmanr(m.loc[idx,'Sensing'],m.loc[idx,p]).statistic,
              'interpretation':'Within-library descriptive correlation; no biological-replicate inference'})
    subsets=pd.DataFrame(rows);lo=pd.DataFrame(loo)
    subsets.to_csv(out/'tables/subset_program_scores.csv',index=False)
    lo.to_csv(out/'tables/sensing_leave_one_gene_out.csv',index=False)
    contrasts=[]
    for omit in ['None (full)']+PROGRAMS['Sensing']:
        ref=lo[(lo.tissue=='WB')&(lo.population_or_subset=='WB-MGLIA | SALL1-high/BAM-low')&(lo.omitted_gene==omit)].iloc[0]
        for t in ['AP','ME']:
            r=lo[(lo.tissue==t)&(lo.population_or_subset=='CVO microglia, SALL1-high/BAM-low')&(lo.omitted_gene==omit)].iloc[0]
            contrasts.append({'test_tissue':t,'reference_tissue':'WB','test_population':'Filtered CVO microglia',
              'reference_population':'Filtered WB-MGLIA','omitted_gene':omit,
              'n_test_cells':int(r.n_cells),'n_reference_cells':int(ref.n_cells),
              'test_minus_reference_score':r.mean_score-ref.mean_score,
              'interpretation':'Descriptive comparison of two pooled libraries; no P value'})
    pd.DataFrame(contrasts).to_csv(out/'tables/filtered_sensing_contrasts_leave_one_out.csv',index=False)
    common=[]
    for t in TISSUES:
        for label,idx in [('All annotated microglia',m.index[(m.tissue==t)&m.filtered_common_sall1_threshold]),
                          ('CVO microglia',m.index[(m.tissue==t)&m.filtered_common_sall1_threshold&m.cell_type.str.startswith('CVO-')])]:
            common.append({'tissue':t,'population':label,'sall1_threshold_log1p_10k':common_q,
              'n_cells':len(idx),'adequate_cells':len(idx)>=MIN_CELLS,
              'sensing_score':m.loc[idx,'Sensing'].mean()})
    pd.DataFrame(common).to_csv(out/'tables/common_sall1_threshold_sensitivity.csv',index=False)
    filtered_expr=[]
    for t in TISSUES:
        for label,mask in [('Filtered annotated microglia',m.filtered),
                           ('Filtered CVO microglia',m.filtered&m.cell_type.str.startswith('CVO-'))]:
            idx=m.index[(m.tissue==t)&mask]
            for g in PROGRAMS['Sensing']+['Sall1','Csf1r','Hexb']:
                filtered_expr.append({'tissue':t,'sample_id':SAMPLE[t],'population':label,'gene':g,
                    'n_cells':len(idx),'mean_log1p_10k':exp.loc[idx,g].mean(),
                    'detection_percent':detected.loc[idx,g].mean()*100})
    pd.DataFrame(filtered_expr).to_csv(out/'tables/filtered_gene_expression.csv',index=False)
    pd.DataFrame(corr).to_csv(out/'tables/within_library_component_correlations.csv',index=False)
    # An equal-library reference sensitivity avoids weighting WB cells most heavily.
    mus=[];second=[]
    for t in TISSUES:
        v=log[m.tissue==t]; mus.append(v.mean(0));second.append((v*v).mean(0))
    mu=np.mean(mus,axis=0);sd=np.sqrt(np.maximum(np.mean(second,axis=0)-mu*mu,1e-12))
    zeq=pd.DataFrame((log-mu)/sd,columns=available)
    eq=[]
    for (t,s),sub in m.groupby(['tissue','cell_type'],sort=False):
        for p,gs in PROGRAMS.items():
            eq.append({'sample_id':SAMPLE[t],'tissue':t,'population':s,'n_cells':len(sub),
              'program':p,'mean_score':zeq.loc[sub.index,gs].mean(axis=1).mean()})
    pd.DataFrame(eq).to_csv(out/'tables/equal_library_reference_sensitivity.csv',index=False)
    # VH1: one row per library/population; no pooling across tissue libraries.
    displaygenes=sum(PROGRAMS.values(),[])+['Acsl1']+CONTEXT
    groups=[(t,s) for t in TISSUES for s in STATES if ((m.tissue==t)&(m.cell_type==s)).any()]
    labels=[]
    fig,ax=plt.subplots(figsize=(15,8.5));fig.subplots_adjust(left=.22,right=.89,bottom=.25,top=.85)
    for yi,(t,s) in enumerate(groups):
        n=int(((m.tissue==t)&(m.cell_type==s)).sum());labels.append(f'{t} | {s}  (n={n})'+(' *' if n<MIN_CELLS else ''))
        if yi%2==0: ax.axhspan(yi-.5,yi+.5,color='#F4F5F6',zorder=0)
        for xi,g in enumerate(displaygenes):
            r=expression[(expression.tissue==t)&(expression.population==s)&(expression.gene==g)].iloc[0]
            if not r.available:ax.scatter(xi,yi,marker='x',c='#999999',s=18,linewidth=.7)
            else:
                ax.scatter(xi,yi,s=max(0,float(r.detection_percent))*1.15,c=[r.mean_gene_z],
                   cmap='RdBu_r',vmin=-1.5,vmax=1.5,edgecolors='none',zorder=2)
    ax.set(xlim=(-.6,len(displaygenes)-.4),ylim=(len(groups)-.5,-.5))
    ax.set_xticks(range(len(displaygenes)),displaygenes,rotation=65,ha='right',fontstyle='italic')
    ax.set_yticks(range(len(groups)),labels);ax.tick_params(length=0)
    for p in ['top','bottom','left','right']:ax.spines[p].set_visible(False)
    start=0
    group_labels=[('Sensing',6),('Maturation',6),('Uptake/synthesis',3),('Efflux',2),('BAM',5),('Separate',1),('Context',8)]
    for label,n in group_labels:
        ax.text(start+(n-1)/2,-1.4,label,ha='center',va='bottom',fontsize=8,color='#343B44')
        if start:ax.axvline(start-.5,color='#BDC2C8',lw=.7)
        start+=n
    sm=plt.cm.ScalarMappable(norm=plt.Normalize(-1.5,1.5),cmap='RdBu_r')
    cax=fig.add_axes([.925,.50,.012,.20]);cb=fig.colorbar(sm,cax=cax)
    cb.set_label('Mean gene z score (capped at +/-1.5)',fontsize=8)
    handles=[ax.scatter([],[],s=p*1.15,c='#697889',label=f'{p}%') for p in [10,50,100]]
    ax.legend(handles=handles,title='Cells detected',loc='upper left',bbox_to_anchor=(1.035,.35),frameon=False,labelspacing=1.2)
    fig.text(.22,.95,'VH1  |  Fixed manuscript genes across published populations',fontsize=13,weight='bold')
    fig.text(.22,.91,'Baseline adult WT; one pooled library per tissue. Original annotations retained.',fontsize=9)
    fig.text(.22,.06,'Dot area: detection frequency. Color: mean standardized log expression. Clec7a counts are sparse; see Methods caveat.',fontsize=8)
    fig.text(.22,.035,'* Fewer than 10 cells; descriptive display only. Cell counts are not biological replicate counts.',fontsize=8)
    savefig(fig,'VH1_gene_dotplot',out)
    # VH2: each heatmap row is a library-state mean, not a replicate group.
    ps=list(PROGRAMS)
    mat=np.array([[scores.loc[(scores.tissue==t)&(scores.population==s)&(scores.program==p),'mean_score'].iloc[0]
                   for p in ps] for t,s in groups])
    ns=[int(((m.tissue==t)&(m.cell_type==s)).sum()) for t,s in groups]
    fig,ax=plt.subplots(figsize=(8.5,9));fig.subplots_adjust(left=.39,right=.82,bottom=.23,top=.86)
    im=ax.imshow(mat,aspect='auto',cmap='RdBu_r',vmin=-1.5,vmax=1.5)
    for i in range(len(groups)):
        for j in range(len(ps)):
            ax.text(j,i,f'{mat[i,j]:.2f}',ha='center',va='center',fontsize=7,
                    color='white' if abs(mat[i,j])>1 else '#222222')
        if ns[i]<MIN_CELLS:ax.add_patch(Rectangle((-.5,i-.5),len(ps),1,fill=False,hatch='////',edgecolor='#666666',linewidth=0))
    ax.set_yticks(range(len(groups)),labels)
    ax.set_xticks(range(len(ps)),['Sensing','Canonical\nmaturation','Lipid uptake/\nsynthesis','Cholesterol\nefflux','BAM identity'],rotation=40,ha='right')
    ax.tick_params(length=0);ax.spines[:].set_visible(False)
    cax=fig.add_axes([.88,.53,.02,.20]);fig.colorbar(im,cax=cax,label='Mean program score')
    fig.text(.08,.95,'VH2  |  Program scores by pooled library and state',fontsize=12,weight='bold')
    fig.text(.08,.91,'Means of fixed gene z scores; standardized within the Van Hove baseline dataset.',fontsize=8.5)
    fig.text(.08,.065,'Hatching marks populations with fewer than 10 cells. No inferential statistics or between-animal error bars.',fontsize=8)
    fig.text(.08,.04,'WB is a whole-brain reference, including interfaces in the dissection; it is not a cortex-specific control.',fontsize=8)
    savefig(fig,'VH2_program_heatmap',out)
    # VH3: filtered CVO microglia compared with their own unfiltered cells and BAMs.
    fig,(ax,bx)=plt.subplots(1,2,figsize=(12.3,7),gridspec_kw={'width_ratios':[1.2,1]})
    fig.subplots_adjust(left=.27,right=.98,bottom=.22,top=.82,wspace=.48)
    cats=['All annotated microglia','SALL1-high/BAM-low microglia',
          'CVO microglia, all states','CVO microglia, SALL1-high/BAM-low','Hi-BAM','Lo-BAM']
    for k,t in enumerate(TISSUES):
        for i,c in enumerate(cats):
            r=subsets[(subsets.tissue==t)&(subsets.population_or_subset==c)&(subsets.program=='Sensing')].iloc[0]
            if r.n_cells==0:continue
            y=i+(k-1)*.23
            ax.scatter(r.mean_score,y,s=38,color=COLORS[t],marker='o' if r.adequate_cells else 'x',zorder=3)
            ax.annotate(f'n={r.n_cells}',(r.mean_score,y),xytext=(5,0),textcoords='offset points',fontsize=6.5,va='center',color=COLORS[t])
    ax.set_yticks(range(len(cats)),['All annotated microglia','SALL1-high/BAM-low microglia',
       'CVO microglia, all states','CVO microglia, SALL1-high/BAM-low','Hi-BAM','Lo-BAM'])
    ax.invert_yaxis();ax.axvline(0,color='#B4BAC1',lw=.8);ax.set_xlabel('Mean sensing-associated score')
    ax.set_title('A  Identity-filter sensitivity',loc='left',pad=14,weight='bold')
    ax.margins(x=.28)
    for k,t in enumerate(TISSUES):
        vals=[]
        for omit in ['None (full)']+PROGRAMS['Sensing']:
            r=lo[(lo.tissue==t)&(lo.population_or_subset=='CVO microglia, SALL1-high/BAM-low')&(lo.omitted_gene==omit)].iloc[0]
            ref=lo[(lo.tissue=='WB')&(lo.population_or_subset=='WB-MGLIA | SALL1-high/BAM-low')&(lo.omitted_gene==omit)].iloc[0]
            vals.append(r.mean_score-ref.mean_score if r.adequate_cells else np.nan)
        if np.isfinite(vals).any(): bx.plot(range(7),vals,'o-',color=COLORS[t],lw=1,ms=4,label=t)
    bx.axhline(0,color='#B4BAC1',lw=.8);bx.set_xticks(range(7),['Full']+['Minus '+g for g in PROGRAMS['Sensing']],rotation=60,ha='right')
    bx.set_ylabel('Filtered CVO minus filtered WB-MGLIA score')
    bx.set_title('B  Leave-one-gene-out sensitivity',loc='left',pad=14,weight='bold')
    handles=[Line2D([0],[0],marker='o',color=COLORS[t],lw=0,label=t) for t in TISSUES]
    fig.legend(handles=handles,loc='upper right',bbox_to_anchor=(.97,.91),ncol=3,frameon=False)
    fig.text(.05,.96,'VH3  |  Sensing expression after SALL1/BAM filtering',fontsize=13,weight='bold')
    fig.text(.05,.90,'Within each library: upper quartile of detectable Sall1 in annotated microglia; BAM score at or below their median.',fontsize=8)
    fig.text(.05,.065,'Each point is one pooled-library subset mean, not an independent animal. x: fewer than 10 cells.',fontsize=8)
    fig.text(.05,.035,'Filtered CVO means exclude WB-MGLIA cells. Filtering supports molecular identity; it does not establish parenchymal location.',fontsize=8)
    savefig(fig,'VH3_identity_filter_sensitivity',out)
    summary={'cells':len(m),'gene_features_after_symbol_collapse':len(symbols),
      'missing_context_genes':[g for g in CONTEXT if g not in available],
      'libraries':{t:int((m.tissue==t).sum()) for t in TISSUES},
      'independent_libraries_per_region':1,'minimum_cells_for_subset_comparison':MIN_CELLS,
      'filters':thresholds,'descriptive_only':True}
    (out/'reports/analysis_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    print(json.dumps(summary,indent=2))
    print('\nSensing by population:')
    print(scores[scores.program=='Sensing'][['tissue','population','n_cells','mean_score']].to_string(index=False))
    print('\nSubset scores:')
    print(subsets[(subsets.program=='Sensing')&subsets.population_or_subset.isin(cats)].to_string(index=False))

if __name__=='__main__':main()
