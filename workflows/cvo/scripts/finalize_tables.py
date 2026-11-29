"""Assemble a wide sample/population summary and validate deliverable consistency."""
from pathlib import Path
import hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
import numpy as np,pandas as pd
import scipy,h5py,matplotlib
from scipy.sparse import load_npz

s=pd.read_csv(ROOT/'tables/program_scores_by_sample_population.csv')
g=pd.read_csv(ROOT/'tables/gene_expression_by_sample_population.csv')
keys=['sample_id','tissue','population','n_cells','adequate_cells']
w=s.pivot(index=keys,columns='program',values='mean_score').add_prefix('score__')
for val in ['mean_log1p_10k','detection_percent']:
    p=g.pivot(index=keys,columns='gene',values=val).add_prefix(val+'__')
    w=w.join(p)
w.reset_index().to_csv(ROOT/'tables/Summary_scores_and_genes_by_sample_population.csv',index=False)
m=pd.read_csv(ROOT/'tables/cell_scores_and_filter_flags.csv.gz')
counts=pd.read_csv(ROOT/'source_data/cell_metadata.csv')
assert len(m)==2176 and m.cell_id.is_unique
assert len(w)==21 and sum(w.reset_index().n_cells)==2176
assert (m.groupby('tissue').size()==pd.Series({'AP':366,'ME':650,'WB':1160})).all()
assert all(np.isfinite(s.mean_score))
assert g.detection_percent.dropna().between(0,100).all()
assert (s.n_independent_libraries==1).all()
assert not any(c.lower() in ['pvalue','p_value','p_val'] for c in s)
lo=pd.read_csv(ROOT/'tables/filtered_sensing_contrasts_leave_one_out.csv')
assert (lo.test_minus_reference_score>0).all()
# Independent reconstruction of one retained cell and gene directly from packaged counts.
x=load_npz(ROOT/'source_data/retained_counts.npz'); f=pd.read_csv(ROOT/'source_data/features.csv')
i=100;gene='Gpr65'; val=np.log1p(float(x[np.flatnonzero((f.gene==gene).to_numpy()),i].sum())/float(x[:,i].sum())*10000)
pop=counts.iloc[i]; raw=np.asarray(x[np.flatnonzero((f.gene==gene).to_numpy())].sum(0)).ravel()
den=np.asarray(x.sum(0)).ravel(); ix=(counts.tissue==pop.tissue)&(counts.cell_type==pop.cell_type)
manual=np.log1p(raw[ix]/den[ix]*10000).mean()
reported=g[(g.tissue==pop.tissue)&(g.population==pop.cell_type)&(g.gene==gene)].mean_log1p_10k.iloc[0]
assert np.isclose(manual,reported,rtol=0,atol=1e-12)
common=pd.read_csv(ROOT/'tables/common_sall1_threshold_sensitivity.csv')
insufficient=bool((common[(common.tissue.isin(['AP','ME']))&(common.population=='CVO microglia')].n_cells<10).all())
checks={'retained_cells':len(m),'sample_population_rows':len(w),'sample_library_counts':m.groupby('tissue').size().to_dict(),
 'no_pseudoreplication_tests':True,'all_program_scores_finite':True,
 'independent_raw_count_expression_check_passed':True,
 'all_filtered_leave_one_gene_out_differences_positive':True,
 'common_WB_Sall1_threshold_has_insufficient_CVO_cells':insufficient,
 'min_primary_filter_CVO_cells':35,'figure_exports':{}}
for stem in ['VH1_gene_dotplot','VH2_program_heatmap','VH3_identity_filter_sensitivity']:
    checks['figure_exports'][stem]={ext:(ROOT/'figures'/f'{stem}.{ext}').stat().st_size for ext in ['pdf','svg','png']}
checks['versions']={'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'h5py':h5py.__version__,'matplotlib':matplotlib.__version__}
(ROOT/'reports/verification.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')
print(json.dumps(checks,indent=2))
