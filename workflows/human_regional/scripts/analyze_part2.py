"""Targeted human hypothalamus/cortex comparison with paired donor inference units.
Run from any directory: python scripts/analyze_part2.py
"""
from pathlib import Path
import argparse,json,sys,os,tempfile
ROOT=Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR',str(Path(tempfile.gettempdir())/'human_part2_matplotlib'))
import numpy as np,pandas as pd
from scipy.sparse import load_npz,coo_matrix
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

PRIMARY=['Sensing','Maturation','Lipid uptake/synthesis','Efflux']
REGIONS=['Cerebral cortex','Hypothalamus']
REGION_SHORT={'Cerebral cortex':'Cortex','Hypothalamus':'Hypothalamus'}
MIN_CELLS=20
LOW_DETECTION=1.0

def save(fig,stem,out):
    for ext in ['pdf','svg','png']:
        fig.savefig(out/'figures'/f'{stem}.{ext}',dpi=600 if ext=='png' else 150,facecolor='white')
    fig.savefig(out/'figures'/f'{stem}_preview.png',dpi=140,facecolor='white');plt.close(fig)

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--output-root',type=Path,default=ROOT)
    out=parser.parse_args().output_root
    for sub in ['tables','figures','reports']:(out/sub).mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':9,
      'axes.titlesize':10,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none',
      'axes.spines.top':False,'axes.spines.right':False})
    m=pd.read_csv(ROOT/'source_data/cell_metadata.csv.gz');feat=pd.read_csv(ROOT/'source_data/gene_features.csv')
    x=load_npz(ROOT/'source_data/target_myeloid_counts.npz').tocsr()
    assert x.shape==(len(m),len(feat)) and m.cell_label.is_unique
    assert (m.supercluster=='Microglia').all()
    assert m.anatomical_division_label.isin(REGIONS).all()
    programs=json.loads((ROOT/'source_data/fixed_programs.json').read_text())
    symbols=list(dict.fromkeys(feat.gene_symbol));lookup={s:i for i,s in enumerate(symbols)}
    collapse=coo_matrix((np.ones(len(feat)),(np.arange(len(feat)),[lookup[g] for g in feat.gene_symbol])),shape=(len(feat),len(symbols))).tocsr()
    x=(x@collapse).tocsr();totals=np.asarray(x.sum(1)).ravel()
    allgenes=list(dict.fromkeys(sum(programs.values(),[])+['ACSL1','CD33','SIGLEC6','FCRL2','SLC7A8']))
    available=[g for g in allgenes if g in lookup]
    raw=x[:,[lookup[g] for g in available]].toarray()
    log=np.log1p(raw/totals[:,None]*10000)
    expression=pd.DataFrame(log,columns=available);detect=pd.DataFrame(raw>0,columns=available)
    n=m.groupby(['donor_label','anatomical_division_label']).size().unstack(fill_value=0)
    paired=sorted(n.index[(n.reindex(columns=REGIONS,fill_value=0)>=MIN_CELLS).all(axis=1)])
    m['paired_donor']=m.donor_label.isin(paired);eligible=m.paired_donor
    assert len(paired)>=2
    m['region']=m.anatomical_division_label
    # Frozen within-human standardization: equal weight to each matched donor-region.
    mus=[];second=[];rates=[]
    for donor in paired:
        for reg in REGIONS:
            ix=(m.donor_label==donor)&(m.region==reg)
            v=log[ix];mus.append(v.mean(0));second.append((v*v).mean(0));rates.append((v>0).mean(0)*100)
    mu=np.mean(mus,axis=0);sd=np.sqrt(np.maximum(np.mean(second,axis=0)-mu*mu,0))
    balanced_detection=np.mean(rates,axis=0)
    z=pd.DataFrame((log-mu)/np.where(sd>0,sd,1),columns=available)
    params=pd.DataFrame({'gene':available,'mean_log1p_10k':mu,'sd_log1p_10k':sd,
       'donor_region_balanced_detection_percent':balanced_detection,
       'retained_in_low_detection_sensitivity':balanced_detection>=LOW_DETECTION})
    params.to_csv(out/'tables/human_gene_standardization_and_detection.csv',index=False)
    observed=[g for g,s in zip(available,sd) if s>0]
    membership=[]
    for p,gs in programs.items():
        kept=[g for g in gs if g in observed]
        m[p]=z[kept].mean(axis=1) if kept else np.nan
        for g in gs:membership.append({'program':p,'gene':g,'in_matrix':g in available,
           'variable_in_matched_donors':g in observed,'contributes_to_score':g in kept,
           'n_fixed_genes':len(gs),'n_contributing_genes':len(kept)})
    pd.DataFrame(membership).to_csv(out/'tables/program_membership_and_contribution.csv',index=False)
    # An expression-based sensitivity, preserving original labels and avoiding new clustering.
    bam=[g for g in programs['BAM/PVM'] if g in available]
    m['n_detected_BAM_genes']=detect[bam].sum(axis=1)
    m['BAM_PVM_candidate']=m.n_detected_BAM_genes>=2
    m['BAM_zero']=m.n_detected_BAM_genes==0
    identitygenes=[g for g in ['P2RY12','TMEM119','CX3CR1'] if g in available]
    m['identity_supported']=detect[identitygenes].any(axis=1)
    m['BAM_excluded']=~m.BAM_PVM_candidate
    m['strict_identity_BAM_zero']=m.BAM_zero&m.identity_supported
    m.to_csv(out/'tables/nucleus_scores_and_identity_flags.csv.gz',index=False)
    counts=m.groupby(['donor_label','region'],sort=False).agg(n_nuclei=('cell_label','size'),
      n_libraries=('library_label','nunique'),n_brain_sections=('brain_section_label','nunique'),
      n_ROIs=('region_of_interest_label','nunique'),BAM_PVM_candidates=('BAM_PVM_candidate','sum'),
      BAM_excluded_nuclei=('BAM_excluded','sum'),strict_identity_BAM_zero_nuclei=('strict_identity_BAM_zero','sum'),
      median_total_counts=('raw_library_size','median'),median_detected_genes=('n_detected_genes','median'),
      included_in_paired_comparison=('paired_donor','first')).reset_index()
    counts.to_csv(out/'tables/donor_region_nucleus_counts_and_provenance.csv',index=False)
    m.groupby(['donor_label','region','region_of_interest_label','brain_section_label','library_label','barcoded_cell_sample_label','library_method']).size().reset_index(name='n_nuclei').to_csv(out/'tables/library_and_anatomical_sampling_provenance.csv',index=False)
    expr=[];scores=[]
    masks={'Original taxonomy':np.ones(len(m),bool),'BAM/PVM candidates':m.BAM_PVM_candidate.to_numpy(),
      'BAM/PVM excluded':m.BAM_excluded.to_numpy(),'Strict identity/BAM-zero':m.strict_identity_BAM_zero.to_numpy()}
    for subset,mask in masks.items():
        for (donor,reg),sub in m[mask].groupby(['donor_label','region'],sort=False):
            idx=sub.index
            for p in programs:
                scores.append({'donor':donor,'region':reg,'subset':subset,'n_nuclei':len(idx),
                   'paired_donor':donor in paired,'adequate_nuclei':len(idx)>=MIN_CELLS,
                   'program':p,'mean_score':sub[p].mean()})
            total=totals[idx].sum()
            pseudobulk=np.asarray(x[idx].sum(0)).ravel()
            for g in allgenes:
                expr.append({'donor':donor,'region':reg,'subset':subset,'gene':g,'n_nuclei':len(idx),
                  'paired_donor':donor in paired,'gene_in_matrix':g in available,
                  'mean_log1p_10k':expression.loc[idx,g].mean() if g in available else np.nan,
                  'detection_percent':detect.loc[idx,g].mean()*100 if g in available else np.nan,
                  'mean_gene_z':z.loc[idx,g].mean() if g in available else np.nan,
                  'pseudobulk_count':float(pseudobulk[lookup[g]]) if g in lookup else np.nan,
                  'pseudobulk_total_counts':total,
                  'pseudobulk_log2_CPM_plus_1':np.log2(pseudobulk[lookup[g]]/total*1e6+1) if g in lookup else np.nan})
    scores=pd.DataFrame(scores);expr=pd.DataFrame(expr)
    scores.to_csv(out/'tables/donor_region_program_scores.csv',index=False)
    expr.to_csv(out/'tables/donor_region_gene_expression_and_detection.csv',index=False)
    diffs=[]
    for (subset,p),sub in scores[scores.paired_donor].groupby(['subset','program'],sort=False):
        for donor in paired:
            r=sub[sub.donor==donor].set_index('region')
            if set(REGIONS).issubset(r.index):
                ok=bool((r.loc[REGIONS,'n_nuclei']>=MIN_CELLS).all())
                diffs.append({'donor':donor,'subset':subset,'program':p,
                    'hypothalamus_minus_cortex':r.loc['Hypothalamus','mean_score']-r.loc['Cerebral cortex','mean_score'],
                    'n_hypothalamus':int(r.loc['Hypothalamus','n_nuclei']),'n_cortex':int(r.loc['Cerebral cortex','n_nuclei']),
                    'adequate_both_regions':ok})
    diff=pd.DataFrame(diffs);diff.to_csv(out/'tables/paired_donor_program_differences.csv',index=False)
    sens=[];sensitivity_members=[]
    rate=dict(zip(available,balanced_detection))
    for p,gs in programs.items():
        variants={'Full fixed panel':[g for g in gs if g in observed],
                  'Detection >=1%':[g for g in gs if g in observed and rate[g]>=LOW_DETECTION]}
        if p=='Sensing':variants['Exclude TSPO']=[g for g in gs if g in observed and g!='TSPO']
        for variant,kept in variants.items():
            sensitivity_members.append({'program':p,'variant':variant,'n_genes':len(kept),'genes':';'.join(kept)})
            for subset,mask in [('Original taxonomy',m.paired_donor),('BAM/PVM excluded',m.paired_donor&m.BAM_excluded),('Strict identity/BAM-zero',m.paired_donor&m.strict_identity_BAM_zero)]:
                for donor in paired:
                    vals={};ns={}
                    for reg in REGIONS:
                        ix=m.index[mask&(m.donor_label==donor)&(m.region==reg)]
                        vals[reg]=z.loc[ix,kept].mean(axis=1).mean() if len(kept) and len(ix) else np.nan;ns[reg]=len(ix)
                    sens.append({'donor':donor,'subset':subset,'program':p,'variant':variant,'n_genes':len(kept),
                        'genes':';'.join(kept),'hypothalamus_minus_cortex':vals['Hypothalamus']-vals['Cerebral cortex'],
                        'n_hypothalamus':ns['Hypothalamus'],'n_cortex':ns['Cerebral cortex']})
    pd.DataFrame(sens).to_csv(out/'tables/paired_score_sensitivity.csv',index=False)
    pd.DataFrame(sensitivity_members).to_csv(out/'tables/sensitivity_gene_contributions.csv',index=False)
    # Equal-ROI summaries address differences in dissection sampling within broad regions.
    rois=m[m.paired_donor].groupby(['donor_label','region','region_of_interest_label']).agg(
      n_nuclei=('cell_label','size'),**{p:(p,'mean') for p in programs}).reset_index()
    rois.to_csv(out/'tables/donor_ROI_program_scores.csv',index=False)
    balanced=rois[rois.n_nuclei>=MIN_CELLS].groupby(['donor_label','region'])[list(programs)].mean().reset_index()
    balanced.to_csv(out/'tables/equal_ROI_donor_region_scores.csv',index=False)
    # Original-state identity audit; candidates are not relabelled as proven PVMs.
    audit=[]
    for state,sub in m[m.paired_donor].groupby('cluster',sort=False):
        idx=sub.index
        for g in bam+['P2RY12','TMEM119','CX3CR1','SALL1']:
            audit.append({'original_cluster':state,'n_nuclei':len(sub),'gene':g,
              'mean_log1p_10k':expression.loc[idx,g].mean(),'detection_percent':detect.loc[idx,g].mean()*100,
              'fraction_BAM_PVM_candidate':sub.BAM_PVM_candidate.mean()})
    pd.DataFrame(audit).to_csv(out/'tables/original_cluster_identity_audit.csv',index=False)
    # Human gene effects use matched donor pseudobulk log2(CPM+1) differences.
    gd=[]
    for subset in masks:
        for donor in paired:
            for g in allgenes:
                t=expr[(expr.subset==subset)&(expr.donor==donor)&(expr.gene==g)].set_index('region')
                if set(REGIONS).issubset(t.index):
                    gd.append({'donor':donor,'subset':subset,'human_gene':g,
                        'hypothalamus_minus_cortex_log2_CPM_plus_1':t.loc['Hypothalamus','pseudobulk_log2_CPM_plus_1']-t.loc['Cerebral cortex','pseudobulk_log2_CPM_plus_1'],
                        'hypothalamus_detection_percent':t.loc['Hypothalamus','detection_percent'],
                        'cortex_detection_percent':t.loc['Cerebral cortex','detection_percent']})
    gd=pd.DataFrame(gd);gd.to_csv(out/'tables/paired_donor_gene_effects.csv',index=False)
    orth=pd.read_csv(ROOT/'tables/mouse_to_human_ortholog_mapping.csv').set_index('mouse_gene')
    mouse=pd.read_csv(ROOT/'source_data/manuscript_adult_regional_DE.csv').set_index('gene')
    mousegroups={'Sensing':['Gpr65','Csf2ra','Lat2','Bcl2a1a','Tspo','Ctla2b'],
       'Maturation':['P2ry12','P2ry13','Fcrls','Tmem119','Sall1','Siglech'],
       'Lipid uptake/synthesis':['Lpl','Fabp5','Srebf2'],'Efflux':['Abca1','Abcg1']}
    cross=[]
    for p,gs in mousegroups.items():
        for mg in gs:
            hg=orth.loc[mg,'human_gene'] if bool(orth.loc[mg,'included_in_fixed_human_panel']) else None
            me=mouse.loc[mg,'logFC'];mf=mouse.loc[mg,'FDR']
            for donor in paired:
                q=gd[(gd.subset=='Original taxonomy')&(gd.donor==donor)&(gd.human_gene==hg)]
                he=q.hypothalamus_minus_cortex_log2_CPM_plus_1.iloc[0] if len(q) else np.nan
                cross.append({'program':p,'mouse_gene':mg,'human_gene':hg,'donor':donor,
                   'mouse_pseudobulk_log2FC':me,'mouse_FDR':mf,'human_paired_log2_CPM_plus_1_difference':he,
                   'direction_concordant':bool(np.sign(me)==np.sign(he)) if np.isfinite(he) and he!=0 else np.nan,
                   'human_balanced_detection_percent':rate.get(hg,np.nan),
                   'human_gene_low_detection':rate.get(hg,0)<LOW_DETECTION if hg else True,
                   'ortholog_included':hg is not None})
    cross=pd.DataFrame(cross);cross.to_csv(out/'tables/mouse_human_directional_concordance.csv',index=False)
    # HU1: individual donor-region summaries; areas show measured nuclear detection.
    display=sum([programs[p] for p in PRIMARY],[])
    pairs=[(d,r) for d in paired for r in REGIONS]
    fig,ax=plt.subplots(figsize=(10.5,5.4));fig.subplots_adjust(left=.29,right=.85,bottom=.27,top=.78)
    for yi,(donor,reg) in enumerate(pairs):
        if yi%2==0:ax.axhspan(yi-.5,yi+.5,color='#F3F5F6',zorder=0)
        for xi,g in enumerate(display):
            q=expr[(expr.subset=='Original taxonomy')&(expr.donor==donor)&(expr.region==reg)&(expr.gene==g)].iloc[0]
            ax.scatter(xi,yi,s=float(q.detection_percent)*2.2,c=[q.mean_gene_z],cmap='RdBu_r',vmin=-1,vmax=1,edgecolors='none')
    ax.set(xlim=(-.6,len(display)-.4),ylim=(len(pairs)-.5,-.5))
    ax.set_xticks(range(len(display)),display,rotation=60,ha='right',fontstyle='italic')
    ax.set_yticks(range(len(pairs)),[d+' | '+REGION_SHORT[r] for d,r in pairs]);ax.tick_params(length=0);ax.spines[:].set_visible(False)
    start=0
    for p in PRIMARY:
        ng=len(programs[p]);ax.text(start+(ng-1)/2,-1.15,{'Lipid uptake/synthesis':'Uptake/synthesis'}.get(p,p),ha='center',va='bottom',fontsize=8)
        if start:ax.axvline(start-.5,color='#BDC3CA',lw=.7)
        start+=ng
    sm=plt.cm.ScalarMappable(norm=plt.Normalize(-1,1),cmap='RdBu_r');ca=fig.add_axes([.89,.47,.015,.20]);fig.colorbar(sm,cax=ca,label='Mean gene z score')
    handles=[ax.scatter([],[],s=n*2.2,c='#63778A',label=f'{n}%') for n in [1,10,50]]
    ax.legend(handles=handles,title='Nuclei detected',loc='upper left',bbox_to_anchor=(1.05,.25),frameon=False)
    fig.text(.06,.94,'HU1  |  Human regional gene expression by donor',fontsize=13,weight='bold')
    fig.text(.06,.88,'Original Microglia taxonomy; paired hypothalamic and cerebral cortical samples.',fontsize=9)
    fig.text(.06,.08,'Dot area: nuclear detection frequency. Color: mean within-human gene z score, capped at +/-1.',fontsize=8)
    fig.text(.06,.04,'Maturation uses four verified orthologs; Fcrls and Siglech are excluded. Ctla2b has no direct human ortholog.',fontsize=8)
    save(fig,'HU1_individual_genes',out)
    # HU2: paired independent donors, with separate axes and no cell-level P values.
    colors=['#4477AA','#D68A30','#5A9B78','#AA4499'];donorcolors=dict(zip(paired,colors))
    fig,axs=plt.subplots(1,4,figsize=(12,4.9));fig.subplots_adjust(left=.07,right=.98,bottom=.24,top=.72,wspace=.50)
    limits=scores[(scores.subset=='Original taxonomy')&scores.paired_donor&scores.program.isin(PRIMARY)].mean_score
    yrange=(limits.min()-.04,limits.max()+.04)
    for ax,p in zip(axs,PRIMARY):
        for donor in paired:
            r=scores[(scores.subset=='Original taxonomy')&(scores.donor==donor)&(scores.program==p)].set_index('region')
            ax.plot([0,1],[r.loc[reg,'mean_score'] for reg in REGIONS],'o-',lw=1.3,ms=5,color=donorcolors[donor])
        ax.axhline(0,color='#CED3D8',lw=.7,zorder=0)
        ax.set_xticks([0,1],['Cortex','Hypothalamus'],rotation=25,ha='right');ax.set_xlim(-.2,1.2)
        ax.set_title({'Sensing':'Sensing (5 genes)','Maturation':'Maturation (4 genes)',
           'Lipid uptake/synthesis':'Uptake/synthesis (3 genes)','Efflux':'Efflux (2 genes)'}[p],pad=14,fontsize=9)
        ax.set_ylabel('Mean program score' if p=='Sensing' else '')
        ax.set_ylim(*yrange)
    fig.legend(handles=[Line2D([0],[0],color=donorcolors[d],marker='o',label=d) for d in paired],
       loc='upper center',bbox_to_anchor=(.56,.89),ncol=len(paired),frameon=False)
    fig.text(.06,.96,'HU2  |  Paired donor-level regional program scores',fontsize=13,weight='bold')
    fig.text(.06,.08,'Each line is one donor. Scores use human gene scaling and a common vertical scale. No cell-level significance tests.',fontsize=8)
    fig.text(.06,.04,'BAM/PVM exclusion, strict identity filtering, detection and TSPO sensitivities are supplied in the source tables.',fontsize=8)
    save(fig,'HU2_paired_donor_programs',out)
    # HU3: color encodes direction only; numeric scales are not asserted equivalent.
    geneorder=[g for gs in mousegroups.values() for g in gs];labels=[];values=[];notations=[];low=[]
    for mg in geneorder:
        sub=cross[cross.mouse_gene==mg];hg=sub.human_gene.iloc[0];orthok=bool(sub.ortholog_included.iloc[0])
        labels.append(mg+' / '+str(hg) if orthok else mg+' / no direct ortholog')
        hs=sub.set_index('donor').loc[paired,'human_paired_log2_CPM_plus_1_difference'].to_numpy()
        row=[sub.mouse_pseudobulk_log2FC.iloc[0]]+list(hs)+[np.nanmean(hs) if orthok else np.nan]
        values.append(row);low.append(bool(sub.human_gene_low_detection.iloc[0]))
        notations.append([f'{v:+.2f}' if np.isfinite(v) else 'NA' for v in row])
    v=np.array(values,dtype=float);sign=np.sign(v);sign=np.ma.masked_invalid(sign)
    cmap=ListedColormap(['#4B86B4','#F4F4F4','#CB695A']);cmap.set_bad('#DADDE1')
    fig,ax=plt.subplots(figsize=(10.8,8.5));fig.subplots_adjust(left=.35,right=.92,bottom=.20,top=.83)
    ax.imshow(sign,aspect='auto',cmap=cmap,norm=BoundaryNorm([-1.5,-.5,.5,1.5],3))
    for i in range(len(geneorder)):
        for j in range(len(paired)+2):
            ax.text(j,i,notations[i][j],ha='center',va='center',fontsize=8,color='#17232D')
        if low[i] and np.isfinite(v[i,1]):ax.add_patch(Rectangle((.5,i-.5),len(paired)+1,1,fill=False,hatch='////',edgecolor='#879099',linewidth=0))
    ax.set_yticks(range(len(labels)),labels);ax.set_xticks(range(len(paired)+2),['Mouse\nedgeR log2FC']+[d+'\nHuman' for d in paired]+['Human\npaired mean'],rotation=35,ha='right');ax.tick_params(length=0);ax.spines[:].set_visible(False)
    offset=0
    for p,gs in mousegroups.items():
        if offset:ax.axhline(offset-.5,color='white',lw=2)
        offset+=len(gs)
    fig.text(.05,.95,'HU3  |  Mouse-human regional effect directions',fontsize=13,weight='bold')
    fig.text(.05,.90,'Blue: lower in hypothalamus. Red: higher. Color represents direction only; numerical effect scales differ.',fontsize=9)
    fig.text(.05,.09,'Human values: paired differences in pseudobulk log2(CPM+1). Mouse values: existing regional edgeR log2 fold changes.',fontsize=8)
    fig.text(.05,.06,'Hatching: human donor-region balanced detection below 1%. NA: no included direct ortholog. No human significance symbols.',fontsize=8)
    fig.text(.05,.03,'Nuclear and cellular transcript detection differ; sparse nuclear detection is not evidence of biological absence.',fontsize=8)
    save(fig,'HU3_mouse_human_directions',out)
    summary={'paired_donors':paired,'n_paired_donors':len(paired),'total_extracted_nuclei':len(m),
      'paired_nuclei':int(m.paired_donor.sum()),'unpaired_donors':sorted(set(m.donor_label)-set(paired)),
      'primary_programs':{p:programs[p] for p in PRIMARY},'primary_score_effects':[],
      'low_detection_threshold_percent':LOW_DETECTION,'cell_level_inferential_tests':False}
    for p in PRIMARY:
        sub=diff[(diff.subset=='Original taxonomy')&(diff.program==p)]
        summary['primary_score_effects'].append({'program':p,'mean_difference':sub.hypothalamus_minus_cortex.mean(),
          'donor_differences':dict(zip(sub.donor,sub.hypothalamus_minus_cortex)),
          'positive_donors':int((sub.hypothalamus_minus_cortex>0).sum()),'negative_donors':int((sub.hypothalamus_minus_cortex<0).sum())})
    (out/'reports/analysis_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    print(json.dumps(summary,indent=2))
    print('\nDetection:');print(params[params.gene.isin(display)][['gene','donor_region_balanced_detection_percent']].round(3).to_string(index=False))

if __name__=='__main__':main()
