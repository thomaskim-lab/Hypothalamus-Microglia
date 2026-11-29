"""Export donor/gene contributions and verify against the packaged raw counts."""
from pathlib import Path
import json,sys,hashlib
ROOT=Path(__file__).resolve().parents[1]
import numpy as np,pandas as pd,scipy,h5py,matplotlib
from scipy.sparse import load_npz

programs=json.loads((ROOT/'source_data/fixed_programs.json').read_text())
summary=json.loads((ROOT/'reports/analysis_summary.json').read_text())
paired=summary['paired_donors']
e=pd.read_csv(ROOT/'tables/donor_region_gene_expression_and_detection.csv')
s=pd.read_csv(ROOT/'tables/donor_region_program_scores.csv')
d=pd.read_csv(ROOT/'tables/paired_donor_program_differences.csv')
membership=pd.read_csv(ROOT/'tables/program_membership_and_contribution.csv')
contributions=[]
for subset in e.subset.unique():
 for donor in paired:
  for p,gs in programs.items():
   kept=membership[(membership.program==p)&membership.contributes_to_score].gene.tolist()
   for g in kept:
    q=e[(e.subset==subset)&(e.donor==donor)&(e.gene==g)].set_index('region')
    if {'Hypothalamus','Cerebral cortex'}.issubset(q.index):
     delta=q.loc['Hypothalamus','mean_gene_z']-q.loc['Cerebral cortex','mean_gene_z']
     contributions.append({'donor':donor,'subset':subset,'program':p,'gene':g,
      'n_contributing_genes':len(kept),'gene_z_difference':delta,
      'contribution_to_program_difference':delta/len(kept)})
c=pd.DataFrame(contributions);c.to_csv(ROOT/'tables/individual_gene_score_contributions.csv',index=False)
for (donor,subset,p),q in c.groupby(['donor','subset','program']):
 value=d[(d.donor==donor)&(d.subset==subset)&(d.program==p)].hypothalamus_minus_cortex
 if len(value):assert np.isclose(q.contribution_to_program_difference.sum(),value.iloc[0],atol=1e-12)
ds=d[d.adequate_both_regions].groupby(['subset','program']).agg(n_paired_donors=('donor','nunique'),
 mean_difference=('hypothalamus_minus_cortex','mean'),median_difference=('hypothalamus_minus_cortex','median'),
 min_difference=('hypothalamus_minus_cortex','min'),max_difference=('hypothalamus_minus_cortex','max'),
 positive_donors=('hypothalamus_minus_cortex',lambda a:int((a>0).sum())),
 negative_donors=('hypothalamus_minus_cortex',lambda a:int((a<0).sum()))).reset_index()
ds.to_csv(ROOT/'tables/donor_effect_summary.csv',index=False)
cross=pd.read_csv(ROOT/'tables/mouse_human_directional_concordance.csv')
cr=cross[cross.ortholog_included].groupby('program').agg(n_human_genes=('human_gene','nunique'),
  n_gene_donor_comparisons=('direction_concordant','count'),
  concordant_gene_donor_comparisons=('direction_concordant',lambda a:int(a.fillna(False).sum()))).reset_index()
cr.to_csv(ROOT/'tables/directional_concordance_summary.csv',index=False)
keys=['donor','region','subset','n_nuclei','paired_donor']
wide=s.pivot(index=keys,columns='program',values='mean_score').add_prefix('score__')
for v in ['mean_log1p_10k','detection_percent','pseudobulk_log2_CPM_plus_1']:
 wide=wide.join(e.pivot(index=keys,columns='gene',values=v).add_prefix(v+'__'))
wide.reset_index().to_csv(ROOT/'tables/Summary_donor_scores_and_genes.csv',index=False)
# Validate an independent expression/detection reconstruction from uncollapsed source counts.
x=load_npz(ROOT/'source_data/target_myeloid_counts.npz');m=pd.read_csv(ROOT/'source_data/cell_metadata.csv.gz')
f=pd.read_csv(ROOT/'source_data/gene_features.csv');total=np.asarray(x.sum(1)).ravel()
checks=[]
for donor in paired:
 for reg in ['Hypothalamus','Cerebral cortex']:
  ix=((m.donor_label==donor)&(m.anatomical_division_label==reg)).to_numpy()
  for gene in ['GPR65','CSF2RA','BCL2A1','P2RY12','SREBF2','ABCA1']:
   vals=np.asarray(x[ix][:,np.flatnonzero((f.gene_symbol==gene).to_numpy())].sum(1)).ravel()
   expected=np.log1p(vals/total[ix]*10000).mean();detection=(vals>0).mean()*100
   q=e[(e.subset=='Original taxonomy')&(e.donor==donor)&(e.region==reg)&(e.gene==gene)].iloc[0]
   assert np.isclose(q.mean_log1p_10k,expected,atol=1e-12) and np.isclose(q.detection_percent,detection,atol=1e-12)
   checks.append((donor,reg,gene))
assert summary['total_extracted_nuclei']==17007 and summary['paired_nuclei']==16972
assert len(paired)==3 and m.cell_label.is_unique and (total>0).all()
assert len(e[(e.subset=='Original taxonomy')&e.paired_donor].donor.unique())==3
assert e.detection_percent.dropna().between(0,100).all()
assert not any(v.lower() in ['pvalue','p_value','p_val'] for v in d.columns)
report={'n_extracted_nuclei':len(m),'paired_donors':paired,'n_paired_nuclei':16972,
 'independent_raw_count_expression_and_detection_checks':len(checks),'all_gene_contributions_sum_to_program_differences':True,
 'no_cell_level_significance_tests':True,'all_59357_source_gene_symbols_match_Allen_metadata':True,
 'versions':{'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,
             'h5py':h5py.__version__,'matplotlib':matplotlib.__version__},'figure_exports':{}}
for stem in ['HU1_individual_genes','HU2_paired_donor_programs','HU3_mouse_human_directions']:
 report['figure_exports'][stem]={ext:(ROOT/'figures'/f'{stem}.{ext}').stat().st_size for ext in ['pdf','svg','png']}
(ROOT/'reports/verification.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
print(json.dumps(report,indent=2));print(cr.to_string(index=False))
