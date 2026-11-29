from pathlib import Path
import sys,json,hashlib,zipfile
ROOT=Path(__file__).resolve().parents[1]
import numpy as np,pandas as pd
src=ROOT/'source_data';tab=ROOT/'tables'
n=np.load(src/'fixed_panel_raw_counts.npz');x=n['counts'];tot=n['library_size'];genes=n['genes'].astype(str).tolist()
m=pd.read_csv(tab/'cell_inclusion_flags.csv.gz',low_memory=False)
programs=json.loads((src/'fixed_programs.json').read_text())
par=pd.read_csv(tab/'within_HypoAD_standardization.csv').set_index('gene')
assert len(m)==len(x)==len(tot)
assert (x>=0).all() and np.equal(x,np.floor(x)).all() and (x.sum(1)<=tot).all()
assert np.array_equal(m.source_row,n['source_rows'])
assert m.loc[m.main_analysis,'donor_id'].nunique()==13
assert not m.loc[m.main_analysis,'donor_id'].eq('AD7').any()
assert m.loc[m.main_analysis,'scDblFinder_class'].eq(1).all()
assert m.loc[m.main_analysis,'is_primary_data'].eq(True).all()
assert m.loc[m.main_analysis,'BAM_markers_detected'].lt(2).all()
assert set(programs['Efflux'])=={'ABCA1','ABCG1'} and 'ACSL1' not in sum(programs.values(),[])
assert set(programs['Maturation'])=={'P2RY12','P2RY13','TMEM119','SALL1'}
assert len(programs['mTORC1-associated (Hallmark)'])==200
u=pd.read_csv(tab/'donor_region_program_scores.csv');u=u[u.subset=='Main BAM-low microglia']
d=pd.read_csv(tab/'donor_program_scores.csv');d=d[d.subset=='Main BAM-low microglia']
assert d.n_regions.eq(3).all()
assert len(u)==39*len(programs)
recomputed=u.groupby(['donor_id','program']).mean_score.mean()
reported=d.set_index(['donor_id','program']).mean_score
assert np.allclose(recomputed.sort_index(),reported.sort_index(),atol=1e-12)
# Independent expression and gene-score calculation at donor-region level.
gd=pd.read_csv(tab/'donor_region_individual_genes.csv')
checks=0;maxerr=0
for donor,region in [('CTL1','ARC'),('CTL7','MM'),('AD3','SCN'),('AD6','ARC')]:
    idx=np.flatnonzero(m.main_analysis&m.donor_id.eq(donor)&m.dissection.eq(region))
    for gene in ['GPR65','TSPO','SALL1','LPL','ABCA1','ABCG1']:
        j=genes.index(gene);v=np.log1p(x[idx,j]/tot[idx]*10000)
        r=gd[(gd.donor_id==donor)&(gd.region==region)&(gd.gene==gene)].iloc[0]
        assert np.isclose((x[idx,j]>0).mean()*100,r.detection_percent)
        assert np.isclose(v.mean(),r.mean_log1p_10k)
        zz=(v-par.loc[gene,'reference_mean'])/par.loc[gene,'reference_sd']
        maxerr=max(maxerr,abs(zz.mean()-r.mean_gene_z));checks+=3
assert maxerr<1e-6
bal=u.groupby('program').mean_score.mean()
assert abs(bal).max()<1e-10
effects=pd.read_csv(tab/'program_condition_effects.csv');e=effects[effects.subset=='Main BAM-low microglia']
if (tab/'figure_AD1_equal_donor_group_averages.csv').exists():
    avg=pd.read_csv(tab/'figure_AD1_equal_donor_group_averages.csv',index_col=0)
    for program in avg.columns:
        expected=d[d.program==program].groupby('condition').mean_score.mean()
        assert np.allclose(avg.loc[expected.index,program],expected,atol=1e-12)
if (tab/'figure_AD2_group_means_and_donor_SD.csv').exists():
    summary=pd.read_csv(tab/'figure_AD2_group_means_and_donor_SD.csv')
    for r in summary.itertuples():
        values=d[(d.program==r.program)&(d.condition==r.condition)].mean_score
        assert np.isclose(r.mean,values.mean()) and np.isclose(r.donor_SD,values.std(ddof=1))
        assert r.n_donors==len(values)
assert e.BH_q_main_family.notna().sum()==11
assert (e.exact_permutation_p.between(0,1)).all()
depth=pd.read_csv(tab/'depth_matched_donor_scores.csv')
assert depth.seed.nunique()==3 and depth.donor_id.nunique()==13
high=pd.read_csv(tab/'depth_250_coverage.csv')
assert len(high)==39 and high.fraction_eligible.min()>.97
high_effects=pd.read_csv(tab/'depth_250_condition_effects.csv')
for program,sign in [('Sensing',1),('Lipid uptake/synthesis',1),('Maturation',-1),('Efflux',-1)]:
    assert (high_effects.loc[high_effects.program==program,'AD_minus_CTL']*sign>0).all()
# Audit the release library-total agreement instead of silently assuming it.
agreement=pd.DataFrame({'source_row':m.source_row,'calculated_total':tot,'released_nCount_RNA':m.nCount_RNA,'difference':tot-m.nCount_RNA})
agreement.to_csv(tab/'full_library_total_validation.csv.gz',index=False)
report={'independent_expression_checks':checks,'max_gene_z_error':maxerr,'equal_weight_reference_program_mean_abs_max':abs(bal).max(),'library_total_exact_agreement_fraction':float(np.mean(tot==m.nCount_RNA)),'high_retention_depth_min_coverage':float(high.fraction_eligible.min()),'all_tests_passed':True}
(ROOT/'reports/verification.json').write_text(json.dumps(report,indent=2))
print(json.dumps(report,indent=2))
