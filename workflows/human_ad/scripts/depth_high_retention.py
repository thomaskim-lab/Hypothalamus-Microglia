"""Additional depth sensitivity retaining >=97% in every donor/dissection."""
from pathlib import Path
import sys,json
ROOT=Path(__file__).resolve().parents[1]
import numpy as np,pandas as pd
tab=ROOT/'tables';src=ROOT/'source_data'
n=np.load(src/'fixed_panel_raw_counts.npz');x=n['counts'];total=n['library_size'];genes=n['genes'].astype(str).tolist()
m=pd.read_csv(tab/'cell_inclusion_flags.csv.gz',low_memory=False)
programs=json.loads((src/'fixed_programs.json').read_text())
members={p:[genes.index(g) for g in gs] for p,gs in programs.items()}
target=250;eligible=total>=target
main=m.main_analysis.to_numpy();units={key:np.asarray(idx) for key,idx in m[main].groupby(['donor_id','dissection']).groups.items()}
coverage=[]
for (d,r),idx in units.items():coverage.append(dict(donor_id=d,region=r,target_UMIs=target,n_main=len(idx),n_eligible=int(eligible[idx].sum()),fraction_eligible=eligible[idx].mean()))
pd.DataFrame(coverage).to_csv(tab/'depth_250_coverage.csv',index=False)
assert min(v['fraction_eligible'] for v in coverage)>.97
rows=[]
for seed in [2801,2802,2803]:
    rng=np.random.default_rng(seed);thin=np.zeros_like(x,dtype=float)
    for i in np.flatnonzero(main&eligible):
        bins=np.r_[x[i],total[i]-x[i].sum()].astype(np.int64)
        thin[i]=rng.multivariate_hypergeometric(bins,target)[:-1]
    log=np.log1p(thin/target*10000)
    indices=[idx[eligible[idx]] for idx in units.values()]
    mu=np.mean([log[ix].mean(0) for ix in indices],0)
    second=np.mean([(log[ix]**2).mean(0) for ix in indices],0)
    sd=np.sqrt(np.maximum(second-mu**2,1e-12));z=(log-mu)/sd
    for (d,r),idx in units.items():
        ix=idx[eligible[idx]]
        for p,gi in members.items():rows.append(dict(seed=seed,donor_id=d,condition=m.loc[idx[0],'condition'],region=r,n_cells=len(ix),program=p,mean_score=z[ix][:,gi].mean()))
    print('250 UMI seed',seed,flush=True)
u=pd.DataFrame(rows);u.to_csv(tab/'depth_250_donor_region_scores.csv',index=False)
d=u.groupby(['seed','donor_id','condition','program']).mean_score.mean().reset_index()
d.to_csv(tab/'depth_250_donor_scores.csv',index=False)
effects=[]
for (seed,p),sub in d.groupby(['seed','program']):
    effects.append(dict(seed=seed,program=p,AD_minus_CTL=sub[sub.condition=='AD'].mean_score.mean()-sub[sub.condition=='CTL'].mean_score.mean()))
pd.DataFrame(effects).to_csv(tab/'depth_250_condition_effects.csv',index=False)
print(pd.DataFrame(effects).groupby('program').AD_minus_CTL.agg(['min','max']).to_string(),flush=True)
