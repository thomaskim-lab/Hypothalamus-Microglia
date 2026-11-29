"""Depth sensitivity triggered by observed regional UMI-depth imbalance.

For nuclei with >=1,000 UMIs, multivariate-hypergeometric thinning samples exactly
1,000 UMIs without replacement. The selected gene bins plus one 'other genes' bin
are sufficient to reproduce the marginal distribution of full-transcriptome
thinning. Three fixed seeds assess Monte Carlo stability, not biological replication.
No P values or nucleus-level inferential tests are computed.
"""
from pathlib import Path
import json,sys
ROOT=Path(__file__).resolve().parents[1]
import numpy as np,pandas as pd
from scipy.sparse import load_npz

programs=json.loads((ROOT/'source_data/fixed_programs.json').read_text())
m=pd.read_csv(ROOT/'tables/nucleus_scores_and_identity_flags.csv.gz')
f=pd.read_csv(ROOT/'source_data/gene_features.csv')
x=load_npz(ROOT/'source_data/target_myeloid_counts.npz')
allgenes=list(dict.fromkeys(sum(programs.values(),[])))
genes=[g for g in allgenes if g in set(f.gene_symbol)]
raw=np.column_stack([np.asarray(x[:,np.flatnonzero((f.gene_symbol==g).to_numpy())].sum(1)).ravel() for g in genes]).astype(np.int64)
total=np.asarray(x.sum(1)).ravel().astype(np.int64)
keep=(m.paired_donor&(total>=1000)).to_numpy();m=m[keep].reset_index(drop=True)
raw=raw[keep];total=total[keep];n=1000
bins=np.c_[raw,total-raw.sum(1)];assert (bins>=0).all()
donors=sorted(m.donor_label.unique());regions=['Cerebral cortex','Hypothalamus']
rows=[]
for seed in [1701,1702,1703]:
 rng=np.random.default_rng(seed)
 thin=np.array([rng.multivariate_hypergeometric(b,n)[:-1] for b in bins])
 log=np.log1p(thin/n*10000);means=[];second=[]
 for donor in donors:
  for reg in regions:
   idx=(m.donor_label==donor)&(m.region==reg);v=log[idx];means.append(v.mean(0));second.append((v*v).mean(0))
 mu=np.mean(means,0);sd=np.sqrt(np.maximum(np.mean(second,0)-mu*mu,0));z=(log-mu)/np.where(sd>0,sd,1)
 for subset,mask in [('Original taxonomy',np.ones(len(m),bool)),('BAM/PVM excluded',m.BAM_excluded.to_numpy())]:
  for p,gs in programs.items():
   ix=[genes.index(g) for g in gs if g in genes and sd[genes.index(g)]>0]
   score=z[:,ix].mean(1)
   for donor in donors:
    vals={};ns={}
    for reg in regions:
     select=mask&(m.donor_label==donor).to_numpy()&(m.region==reg).to_numpy()
     vals[reg]=score[select].mean();ns[reg]=int(select.sum())
    rows.append({'donor':donor,'subset':subset,'program':p,'seed':seed,
      'target_UMIs_per_nucleus':n,'n_hypothalamus':ns['Hypothalamus'],'n_cortex':ns['Cerebral cortex'],
      'hypothalamus_minus_cortex':vals['Hypothalamus']-vals['Cerebral cortex'],
      'BAM_filter_basis':'Frozen original-depth candidate flags, not reclassified after thinning'})
d=pd.DataFrame(rows);d.to_csv(ROOT/'tables/depth_thinning_sensitivity_all_seeds.csv',index=False)
s=d.groupby(['donor','subset','program']).agg(n_seeds=('seed','size'),
 mean_difference=('hypothalamus_minus_cortex','mean'),
 min_seed_difference=('hypothalamus_minus_cortex','min'),
 max_seed_difference=('hypothalamus_minus_cortex','max'),
 n_hypothalamus=('n_hypothalamus','first'),n_cortex=('n_cortex','first')).reset_index()
s.to_csv(ROOT/'tables/depth_thinning_sensitivity_summary.csv',index=False)
print(s[(s.subset=='Original taxonomy')&s.program.isin(['Sensing','Maturation','Lipid uptake/synthesis','Efflux'])].to_string(index=False))
