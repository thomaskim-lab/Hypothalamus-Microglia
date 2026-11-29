"""Focused donor-level fixed-program analysis; no atlas reconstruction."""
from pathlib import Path
import sys,json,itertools
ROOT=Path(__file__).resolve().parents[1]
import numpy as np,pandas as pd
from scipy.stats import spearmanr
SRC=ROOT/'source_data';TAB=ROOT/'tables'
TAB.mkdir(exist_ok=True)
(ROOT/'reports').mkdir(exist_ok=True)
programs=json.loads((SRC/'fixed_programs.json').read_text())
npz=np.load(SRC/'fixed_panel_raw_counts.npz')
counts=npz['counts'].astype(float);tot=npz['library_size'];genes=npz['genes'].astype(str).tolist()
meta=pd.read_csv(SRC/'extracted_myeloid_metadata.csv.gz',low_memory=False)
assert np.array_equal(meta.source_row,npz['source_rows'])
assert len(genes)==len(set(genes))
geneidx={g:i for i,g in enumerate(genes)}
missing={p:[g for g in gs if g not in geneidx] for p,gs in programs.items()}
assert not any(missing.values()),missing
meta['BAM_markers_detected']=(counts[:,[geneidx[g] for g in programs['BAM/PVM']]]>0).sum(1)
meta['BAM_candidate']=meta.BAM_markers_detected>=2
meta['main_donor']=meta.condition.isin(['CTL','AD'])&meta.donor_id.ne('AD7')
meta['microglial_singlet']=meta.celltype.eq('Microglia')&meta.scDblFinder_class.eq(1)
meta['main_analysis']=meta.main_donor&meta.microglial_singlet&~meta.BAM_candidate
meta['strict_identity']=meta.microglial_singlet&meta.BAM_markers_detected.eq(0)&((counts[:,geneidx['P2RY12']]>0)|(counts[:,geneidx['TMEM119']]>0))
meta['full_library_counts']=tot
meta.to_csv(TAB/'cell_inclusion_flags.csv.gz',index=False)
meta.groupby(['donor_id','condition','celltype','dissection','scDblFinder_class'],dropna=False).agg(n_cells=('source_row','size'),BAM_candidates=('BAM_candidate','sum'),main_cells=('main_analysis','sum'),median_counts=('full_library_counts','median')).reset_index().to_csv(TAB/'coverage_and_identity_audit.csv',index=False)
main=meta.main_analysis.to_numpy()
donors=sorted(meta.loc[main,'donor_id'].unique(),key=lambda d:(not d.startswith('CTL'),d))
regions=['ARC','SCN','MM']
dm=meta[main].groupby('donor_id').agg(condition=('condition','first'),age=('age','first'),batch=('batch','first'),n_cells=('source_row','size'),median_counts=('full_library_counts','median')).reindex(donors)
dm.to_csv(TAB/'donor_manifest.csv')
assert len(donors)==13 and dm.condition.value_counts().to_dict()=={'CTL':7,'AD':6}
unitindices={(d,r):np.flatnonzero(main&meta.donor_id.eq(d).to_numpy()&meta.dissection.eq(r).to_numpy()) for d in donors for r in regions}
assert min(map(len,unitindices.values()))>=20
program_names=list(programs)
members=[np.array([geneidx[g] for g in programs[p]]) for p in program_names]

def scaling(log,mask):
    units=[idx[mask[idx]] for idx in unitindices.values()]
    assert min(map(len,units))>=20
    mu=np.mean([log[idx].mean(0) for idx in units],0)
    second=np.mean([(log[idx]**2).mean(0) for idx in units],0)
    sd=np.sqrt(np.maximum(second-mu**2,1e-12))
    return mu,sd

log=np.log1p(counts/tot[:,None]*10000)
mu,sd=scaling(log,np.ones(len(meta),bool))
z=(log-mu)/sd
scores=np.stack([z[:,ix].mean(1) for ix in members],1)
pd.DataFrame({'gene':genes,'reference_mean':mu,'reference_sd':sd}).to_csv(TAB/'within_HypoAD_standardization.csv',index=False)
pd.DataFrame(scores,columns=program_names).assign(source_row=meta.source_row).to_csv(TAB/'cell_program_scores.csv.gz',index=False)
subsets={
 'Main BAM-low microglia':meta.microglial_singlet.to_numpy()&~meta.BAM_candidate.to_numpy(),
 'Original microglial annotation':meta.microglial_singlet.to_numpy(),
 'Strict identity sensitivity':meta.strict_identity.to_numpy(),
 'All annotated microglia incl predicted doublets':meta.celltype.eq('Microglia').to_numpy(),
 'BAM-marker candidates in microglia':meta.microglial_singlet.to_numpy()&meta.BAM_candidate.to_numpy(),
 'Author Leukocyte singlets':meta.celltype.eq('Leukocyte').to_numpy()&meta.scDblFinder_class.eq(1).to_numpy()
}
unitrows=[];generows=[]
for subset,flag in subsets.items():
    for (d,r),_ in unitindices.items():
        idx=np.flatnonzero(flag&meta.donor_id.eq(d).to_numpy()&meta.dissection.eq(r).to_numpy())
        if not len(idx):continue
        for pi,p in enumerate(program_names):
            unitrows.append(dict(subset=subset,donor_id=d,condition=dm.loc[d,'condition'],region=r,n_cells=len(idx),adequate_cells=len(idx)>=20,program=p,mean_score=scores[idx,pi].mean()))
        if subset=='Main BAM-low microglia':
            pseudo=counts[idx].sum(0)/tot[idx].sum()*1e6
            for gi,g in enumerate(genes):
                generows.append(dict(donor_id=d,condition=dm.loc[d,'condition'],region=r,n_cells=len(idx),gene=g,detection_percent=(counts[idx,gi]>0).mean()*100,mean_log1p_10k=log[idx,gi].mean(),pseudobulk_log2_CPM1=np.log2(pseudo[gi]+1),mean_gene_z=z[idx,gi].mean()))
unit=pd.DataFrame(unitrows);unit.to_csv(TAB/'donor_region_program_scores.csv',index=False)
dg=pd.DataFrame(generows);dg.to_csv(TAB/'donor_region_individual_genes.csv',index=False)
donor=unit[unit.adequate_cells].groupby(['subset','donor_id','condition','program'],sort=False).agg(mean_score=('mean_score','mean'),n_regions=('region','nunique')).reset_index()
donor.to_csv(TAB/'donor_program_scores.csv',index=False)
gd=dg.groupby(['donor_id','condition','gene'],sort=False)[['detection_percent','mean_log1p_10k','pseudobulk_log2_CPM1','mean_gene_z']].mean().reset_index()
gd.to_csv(TAB/'donor_individual_gene_expression.csv',index=False)
gs=gd.groupby(['condition','gene']).agg(mean_detection_percent=('detection_percent','mean'),min_donor_detection=('detection_percent','min'),max_donor_detection=('detection_percent','max'),mean_log1p_10k=('mean_log1p_10k','mean'),mean_pseudobulk_log2_CPM1=('pseudobulk_log2_CPM1','mean')).reset_index()
gs.to_csv(TAB/'condition_gene_detection_summary.csv',index=False)

def effect(x,y,seed=2317):
    # x=control, y=AD. All resampling units are donors.
    x=np.asarray(x);y=np.asarray(y);delta=y.mean()-x.mean()
    rng=np.random.default_rng(seed)
    boot=y[rng.integers(len(y),size=(5000,len(y)))].mean(1)-x[rng.integers(len(x),size=(5000,len(x)))].mean(1)
    pool=np.r_[x,y];diff=[]
    for ids in itertools.combinations(range(len(pool)),len(y)):
        mask=np.zeros(len(pool),bool);mask[list(ids)]=True
        diff.append(pool[mask].mean()-pool[~mask].mean())
    perm=np.mean(np.abs(diff)>=abs(delta)-1e-12)
    pooled_sd=np.sqrt(((len(x)-1)*x.var(ddof=1)+(len(y)-1)*y.var(ddof=1))/(len(x)+len(y)-2))
    g=(1-3/(4*(len(x)+len(y))-9))*delta/pooled_sd if pooled_sd else np.nan
    return dict(n_CTL=len(x),n_AD=len(y),mean_CTL=x.mean(),mean_AD=y.mean(),AD_minus_CTL=delta,bootstrap_CI_low=np.quantile(boot,.025),bootstrap_CI_high=np.quantile(boot,.975),hedges_g=g,exact_permutation_p=perm)

effects=[]
for subset in subsets:
    for p in program_names:
        dd=donor[(donor.subset==subset)&(donor.program==p)&donor.n_regions.eq(3)]
        if (dd.condition=='CTL').sum()<3 or (dd.condition=='AD').sum()<3:continue
        effects.append(dict(subset=subset,program=p,**effect(dd[dd.condition=='CTL'].mean_score,dd[dd.condition=='AD'].mean_score)))
effects=pd.DataFrame(effects)
effects['BH_q_main_family']=np.nan
primary=(effects.subset=='Main BAM-low microglia')&effects.program.ne('DAM without shared LPL')
pv=effects.loc[primary,'exact_permutation_p'].to_numpy();order=np.argsort(pv);q=np.empty(len(pv));q[order]=np.minimum.accumulate((pv[order]*len(pv)/np.arange(1,len(pv)+1))[::-1])[::-1].clip(0,1)
effects.loc[primary,'BH_q_main_family']=q
effects.to_csv(TAB/'program_condition_effects.csv',index=False)
dp=donor[donor.subset=='Main BAM-low microglia'].pivot(index='donor_id',columns='program',values='mean_score').reindex(donors)
# Leave-one-donor-out effects, age adjustment and matched processing-batch pairs.
sens=[]
for p in program_names:
    v=dp[p].to_numpy();ad=dm.condition.eq('AD').to_numpy();age=dm.age.to_numpy().astype(float)
    design=np.c_[np.ones(13),ad.astype(float),age-age.mean()]
    coef=np.linalg.lstsq(design,v,rcond=None)[0]
    for d in donors:
        keep=np.array(donors)!=d
        sens.append(dict(program=p,analysis='Omit '+d,AD_minus_CTL=v[keep&ad].mean()-v[keep&~ad].mean()))
    sens.append(dict(program=p,analysis='Age-adjusted donor OLS',AD_minus_CTL=coef[1]))
    # batch labels, rather than donor suffixes, define shared processing groups.
    diffs=[]
    for b in sorted(dm.batch.unique()):
        ids=dm.index[dm.batch==b];a=ids[dm.loc[ids,'condition']=='AD'];c=ids[dm.loc[ids,'condition']=='CTL']
        if len(a)==1 and len(c)==1:diffs.append(dp.loc[a[0],p]-dp.loc[c[0],p])
    if diffs:sens.append(dict(program=p,analysis=f'Matched processing batches ({len(diffs)} pairs)',AD_minus_CTL=np.mean(diffs)))
pd.DataFrame(sens).to_csv(TAB/'donor_robustness_checks.csv',index=False)
# Donor-level correlations are descriptive; shared genes are documented.
cr=[]
for group in ['All','CTL','AD']:
    ix=np.ones(13,bool) if group=='All' else dm.condition.eq(group).to_numpy()
    for a,b in itertools.combinations(program_names,2):
        cr.append(dict(condition=group,program_A=a,program_B=b,n_donors=int(ix.sum()),spearman_rho=spearmanr(dp.loc[ix,a],dp.loc[ix,b]).statistic,shared_genes=';'.join(sorted(set(programs[a])&set(programs[b])))))
pd.DataFrame(cr).to_csv(TAB/'donor_program_correlations_descriptive.csv',index=False)
within=[]
for d in donors:
    ix=np.flatnonzero(main&meta.donor_id.eq(d).to_numpy())
    for a,b in itertools.combinations(['Sensing','Lipid uptake/synthesis','Efflux','DAM-associated','Interferon'],2):
        within.append(dict(donor_id=d,n_cells=len(ix),program_A=a,program_B=b,spearman_rho=spearmanr(scores[ix,program_names.index(a)],scores[ix,program_names.index(b)]).statistic))
pd.DataFrame(within).to_csv(TAB/'within_donor_cell_correlations_descriptive.csv',index=False)
regional=[];interactions=[]
for p in program_names:
    for r in regions:
        sub=unit[(unit.subset=='Main BAM-low microglia')&(unit.region==r)&(unit.program==p)]
        regional.append(dict(program=p,region=r,**effect(sub[sub.condition=='CTL'].mean_score,sub[sub.condition=='AD'].mean_score)))
    wide=unit[(unit.subset=='Main BAM-low microglia')&(unit.program==p)].pivot(index='donor_id',columns='region',values='mean_score').reindex(donors)
    for r in ['SCN','MM']:
        dif=wide[r]-wide.ARC
        interactions.append(dict(program=p,within_donor_contrast=r+' minus ARC',**effect(dif[dm.condition=='CTL'],dif[dm.condition=='AD'])))
pd.DataFrame(regional).to_csv(TAB/'regional_condition_effects.csv',index=False)
pd.DataFrame(interactions).to_csv(TAB/'condition_by_region_donor_contrasts.csv',index=False)
# AD7 is kept separate, never silently folded into the AD cohort or scaling.
ad7=[]
for r in regions:
    idx=np.flatnonzero(meta.donor_id.eq('AD7').to_numpy()&meta.dissection.eq(r).to_numpy()&meta.microglial_singlet.to_numpy()&~meta.BAM_candidate.to_numpy())
    for j,p in enumerate(program_names):ad7.append(dict(donor_id='AD7',condition='AD_44',region=r,n_cells=len(idx),program=p,mean_score=scores[idx,j].mean()))
pd.DataFrame(ad7).to_csv(TAB/'excluded_AD7_descriptive_scores.csv',index=False)
# Sensing leave-one-gene-out: fixed cell flags and unchanged gene scaling.
loo=[]
for omitted in programs['Sensing']:
    ix=[geneidx[g] for g in programs['Sensing'] if g!=omitted]
    ds=[]
    for d in donors:
        ds.append(np.mean([z[unitindices[d,r]][:,ix].mean() for r in regions]))
    loo.append(dict(omitted_gene=omitted,**effect(np.array(ds)[dm.condition.eq('CTL')],np.array(ds)[dm.condition.eq('AD')])))
pd.DataFrame(loo).to_csv(TAB/'sensing_leave_one_gene_out.csv',index=False)
# Baseline detection sensitivity retains genes detected in >=1% of control nuclei
# under the same equal-donor/equal-region weighting; the fixed primary sets stay intact.
control_detection=gd[gd.condition=='CTL'].groupby('gene').detection_percent.mean()
low=[]
for p in program_names:
    kept=[g for g in programs[p] if control_detection[g]>=1]
    if len(kept)<2:continue
    ix=[geneidx[g] for g in kept]
    ds=np.array([np.mean([z[unitindices[d,r]][:,ix].mean() for r in regions]) for d in donors])
    low.append(dict(program=p,retained_genes=';'.join(kept),n_genes=len(kept),**effect(ds[dm.condition.eq('CTL')],ds[dm.condition.eq('AD')])))
pd.DataFrame(low).to_csv(TAB/'control_detection_threshold_sensitivity.csv',index=False)
# Fixed 1000-UMI exact target+other hypergeometric thinning, three technical seeds.
thinrows=[];elig=tot>=1000
coverage=[]
for (d,r),idx in unitindices.items():coverage.append(dict(donor_id=d,region=r,n_main=len(idx),n_eligible=int(elig[idx].sum()),fraction_eligible=elig[idx].mean()))
pd.DataFrame(coverage).to_csv(TAB/'depth_matching_coverage.csv',index=False)
assert min(c['n_eligible'] for c in coverage)>=20
for seed in [2701,2702,2703]:
    rng=np.random.default_rng(seed);th=np.zeros_like(counts)
    for i in np.flatnonzero(elig&meta.microglial_singlet.to_numpy()):
        bins=np.r_[counts[i],tot[i]-counts[i].sum()].astype(np.int64)
        th[i]=rng.multivariate_hypergeometric(bins,1000)[:-1]
    tl=np.log1p(th/1000*10000)
    tm,ts=scaling(tl,elig);tz=(tl-tm)/ts
    for (d,r),idx in unitindices.items():
        ix=idx[elig[idx]]
        for j,p in enumerate(program_names):thinrows.append(dict(seed=seed,donor_id=d,condition=dm.loc[d,'condition'],region=r,n_cells=len(ix),program=p,mean_score=tz[ix][:,members[j]].mean()))
    print('depth seed complete',seed,flush=True)
td=pd.DataFrame(thinrows);td.to_csv(TAB/'depth_matched_donor_region_scores.csv',index=False)
td=td.groupby(['seed','donor_id','condition','program']).mean_score.mean().reset_index()
td.to_csv(TAB/'depth_matched_donor_scores.csv',index=False)
thineffects=[]
for (seed,p),sub in td.groupby(['seed','program']):thineffects.append(dict(seed=seed,program=p,**effect(sub[sub.condition=='CTL'].mean_score,sub[sub.condition=='AD'].mean_score)))
pd.DataFrame(thineffects).to_csv(TAB/'depth_matched_condition_effects.csv',index=False)
summary={'main_donors':13,'controls':7,'AD':6,'main_cells':int(main.sum()),'original_microglial_singlets_main_donors':int((meta.microglial_singlet&meta.main_donor).sum()),'minimum_main_cells_donor_region':min(map(len,unitindices.values())),'fixed_programs':programs,'scaling':'Equal-weight 39 main donor-region units; mean and second moment of log1p(10k).','AD7_excluded':True,'primary_data_singlets_total_release':425950,'primary_singlets_excluding_AD7_total_release':398570,'release_total_nuclei':614403,'depth_target':1000,'depth_seeds':[2701,2702,2703]}
(ROOT/'reports/analysis_summary.json').write_text(json.dumps(summary,indent=2))
print(effects[primary].to_string(index=False),flush=True)
print('ANALYSIS COMPLETE',flush=True)
