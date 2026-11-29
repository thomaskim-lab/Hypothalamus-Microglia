from pathlib import Path
import sys,json
ROOT=Path(__file__).resolve().parents[1]
import numpy as np,pandas as pd
TAB=ROOT/'tables';SRC=ROOT/'source_data'
g=pd.read_csv(TAB/'donor_individual_gene_expression.csv')
gene_effects=[]
for gene,sub in g.groupby('gene'):
    c=sub[sub.condition=='CTL'];a=sub[sub.condition=='AD']
    gene_effects.append(dict(gene=gene,n_CTL=len(c),n_AD=len(a),CTL_mean_log2_CPM1=c.pseudobulk_log2_CPM1.mean(),AD_mean_log2_CPM1=a.pseudobulk_log2_CPM1.mean(),AD_minus_CTL_log2_CPM1=a.pseudobulk_log2_CPM1.mean()-c.pseudobulk_log2_CPM1.mean(),CTL_mean_detection_percent=c.detection_percent.mean(),AD_mean_detection_percent=a.detection_percent.mean(),n_AD_above_CTL_mean=int((a.pseudobulk_log2_CPM1>c.pseudobulk_log2_CPM1.mean()).sum())))
ge=pd.DataFrame(gene_effects);ge.to_csv(TAB/'individual_gene_condition_effects_descriptive.csv',index=False)
mouse=pd.read_csv(SRC/'mouse_context_gene_effects.csv')
orth={'Gpr65':'GPR65','Csf2ra':'CSF2RA','Lat2':'LAT2','Bcl2a1a':'BCL2A1','Tspo':'TSPO','P2ry12':'P2RY12','P2ry13':'P2RY13','Tmem119':'TMEM119','Sall1':'SALL1','Lpl':'LPL','Fabp5':'FABP5','Srebf2':'SREBF2','Abca1':'ABCA1','Abcg1':'ABCG1','Acsl1':'ACSL1','Ldlr':'LDLR','Apoe':'APOE','Trem2':'TREM2','Gpnmb':'GPNMB','Spp1':'SPP1','Ifit3':'IFIT3','Stat1':'STAT1','Cd74':'CD74'}
rows=[]
for r in mouse.itertuples():
    human=orth.get(r.gene)
    if human not in set(ge.gene):continue
    h=ge[ge.gene==human].iloc[0]
    rows.append(dict(mouse_context=r.comparison,mouse_gene=r.gene,human_gene=human,mouse_logFC=r.logFC,mouse_FDR=r.FDR,mouse_status=r.inferential_status,human_AD_minus_CTL_log2_CPM1=h.AD_minus_CTL_log2_CPM1,direction_agrees=np.sign(r.logFC)==np.sign(h.AD_minus_CTL_log2_CPM1),caveat='Direction-only cross-context comparison; no equivalence or shared effect magnitude inferred.'))
pd.DataFrame(rows).to_csv(TAB/'mouse_human_context_gene_directions.csv',index=False)
d=pd.read_csv(TAB/'donor_program_scores.csv');d=d[d.subset=='Main BAM-low microglia']
e=pd.read_csv(TAB/'program_condition_effects.csv');e=e[e.subset=='Main BAM-low microglia'].set_index('program')
s=pd.read_csv(TAB/'donor_robustness_checks.csv')
t=pd.read_csv(TAB/'depth_matched_condition_effects.csv')
rows=[]
for p,sub in d.groupby('program'):
    c=sub[sub.condition=='CTL'].mean_score.mean();a=sub[sub.condition=='AD'].mean_score
    loo=s[(s.program==p)&s.analysis.str.startswith('Omit ')]
    age=s[(s.program==p)&(s.analysis=='Age-adjusted donor OLS')].AD_minus_CTL.iloc[0]
    batch=s[(s.program==p)&s.analysis.str.startswith('Matched processing batches')].AD_minus_CTL.iloc[0]
    thin=t[t.program==p].AD_minus_CTL
    rows.append(dict(program=p,original_AD_minus_CTL=e.loc[p,'AD_minus_CTL'],n_AD_above_CTL_mean=int((a>c).sum()),n_AD_below_CTL_mean=int((a<c).sum()),leave_one_donor_out_min=loo.AD_minus_CTL.min(),leave_one_donor_out_max=loo.AD_minus_CTL.max(),age_adjusted_effect=age,matched_batch_effect=batch,depth_matched_min=thin.min(),depth_matched_max=thin.max()))
pd.DataFrame(rows).to_csv(TAB/'program_direction_robustness_summary.csv',index=False)
print('Derived gene effects, cross-context directions and robustness summary saved.')
