from pathlib import Path
import os,sys,json
ROOT=Path(__file__).resolve().parents[1]
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
TAB=ROOT/'tables';FIG=ROOT/'figures';FIG.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
colors={'CTL':'#25838E','AD':'#D43D4F'}
programs=json.loads((ROOT/'source_data/fixed_programs.json').read_text())
names=[p for p in programs if p!='DAM without shared LPL']
labels={'Sensing':'Sensing','Maturation':'Canonical maturation','Lipid uptake/synthesis':'Lipid uptake / synthesis','Efflux':'Efflux-associated','Core microglial identity':'Core microglial identity','BAM/PVM':'BAM / PVM','DAM-associated':'DAM-associated','Interferon':'Interferon response','MHC-II':'MHC-II','Homeostatic microglia':'Homeostatic microglia','mTORC1-associated (Hallmark)':'mTORC1-associated*'}
d=pd.read_csv(TAB/'donor_program_scores.csv');d=d[d.subset=='Main BAM-low microglia']
dm=pd.read_csv(TAB/'donor_manifest.csv',index_col=0)
donors=dm.index.tolist()
ef=pd.read_csv(TAB/'program_condition_effects.csv');ef=ef[ef.subset=='Main BAM-low microglia'].set_index('program')
d.groupby(['condition','program']).mean_score.agg(['mean','std','count']).rename(columns={'std':'donor_SD','count':'n_donors'}).to_csv(TAB/'figure_AD2_group_means_and_donor_SD.csv')
def save(fig,stem):
    for ext in ['pdf','svg','png']:fig.savefig(FIG/f'{stem}.{ext}',dpi=600 if ext=='png' else 150,facecolor='white')
    fig.savefig(FIG/f'{stem}_preview.png',dpi=140,facecolor='white');plt.close(fig)

wide=d.pivot(index='donor_id',columns='program',values='mean_score').reindex(index=donors,columns=names)
group=d.groupby(['condition','program']).mean_score.mean().unstack('program').reindex(index=['CTL','AD'],columns=names)
group.to_csv(TAB/'figure_AD1_equal_donor_group_averages.csv')
fig=plt.figure(figsize=(11.6,10.5))
gx=fig.add_axes([.27,.755,.62,.12])
ax=fig.add_axes([.27,.27,.62,.40])
vmax=max(.3,np.ceil(np.abs(wide.to_numpy()).max()*10)/10)
gx.imshow(group,aspect='auto',cmap='RdBu_r',vmin=-vmax,vmax=vmax)
for i in range(2):
    for j in range(len(names)):
        gx.text(j,i,f'{group.iloc[i,j]:+.2f}',ha='center',va='center',fontsize=8,color='white' if abs(group.iloc[i,j])>vmax*.65 else '#20252B')
gx.set_yticks([0,1],['CTL | 7 donors','AD | 6 donors'],fontsize=9)
for tick,c in zip(gx.get_yticklabels(),['CTL','AD']):tick.set_color(colors[c])
gx.set_xticks([]);gx.tick_params(length=0);gx.spines[:].set_visible(False)
gx.set_title('A  Equal-weight donor averages',loc='left',fontsize=10,weight='bold',pad=12)
im=ax.imshow(wide,aspect='auto',cmap='RdBu_r',vmin=-vmax,vmax=vmax)
for i,donor in enumerate(donors):
    condition=dm.loc[donor,'condition']
    for j in range(len(names)):
        val=wide.iloc[i,j]
        ax.text(j,i,f'{val:.2f}',ha='center',va='center',fontsize=7.5,color='white' if abs(val)>vmax*.65 else '#20252B')
ax.axhline(6.5,color='white',lw=3)
ax.set_yticks(range(13),[f'{x} | {dm.loc[x,"age"]:g} y | n={int(dm.loc[x,"n_cells"]):,}' for x in donors],fontsize=8)
for tick,donor in zip(ax.get_yticklabels(),donors):tick.set_color(colors[dm.loc[donor,'condition']])
ax.set_xticks(range(len(names)),[labels[p]+f' ({len(programs[p])})' for p in names],rotation=55,ha='right',fontsize=8)
ax.tick_params(length=0);ax.spines[:].set_visible(False)
ax.set_title('B  Individual donors underlying the averages',loc='left',fontsize=10,weight='bold',pad=12)
cax=fig.add_axes([.92,.43,.014,.27]);fig.colorbar(im,cax=cax,label='Mean fixed-program score (A and B)')
fig.text(.04,.965,'AD1 | Group averages show a nonuniform AD-associated profile',fontsize=14,weight='bold')
fig.text(.04,.93,'Each donor averages ARC, SCN and mammillary dissections equally; each group averages independent donors equally.',fontsize=9)
fig.text(.04,.905,'Main analysis: author-annotated microglial singlets after BAM-marker filtering. Column labels give gene counts.',fontsize=9)
fig.text(.04,.105,'Both panels share the same within-HypoAD gene z-score reference and color scale. n denotes nuclei, not donor replicates.',fontsize=8)
fig.text(.04,.075,'Descriptive patterns in seven CTL and six AD donors; donor-level statistical results and sensitivity checks accompany the legend.',fontsize=8)
fig.text(.04,.045,'* Exploratory Hallmark mTORC1-associated expression. Transcriptomic scores do not measure mTORC1 activity or lipid transport.',fontsize=8)
fig.text(.04,.022,'AD7 (AD_44) and reference nuclei excluded. Donor means, rather than pooled nuclei, determine the group averages.',fontsize=8)
save(fig,'AD1_donor_program_heatmap')

selected=['Sensing','Maturation','Lipid uptake/synthesis','Efflux','Homeostatic microglia','DAM-associated','Interferon','MHC-II','mTORC1-associated (Hallmark)']
fig,axs=plt.subplots(3,3,figsize=(11.6,10.5),sharey=True)
fig.subplots_adjust(left=.09,right=.98,top=.87,bottom=.17,hspace=.56,wspace=.25)
rng=np.random.default_rng(2700)
for ax,p in zip(axs.flat,selected):
    for k,c in enumerate(['CTL','AD']):
        sub=d[(d.program==p)&(d.condition==c)]
        y=sub.mean_score.to_numpy();jitter=np.linspace(-.13,.13,len(y));rng.shuffle(jitter)
        ax.scatter(k+jitter,y,color=colors[c],s=21,alpha=.40,zorder=2,edgecolor='none')
        ax.errorbar(k,y.mean(),yerr=y.std(ddof=1),fmt='o',color=colors[c],ms=8,capsize=5,elinewidth=1.5,capthick=1.5,zorder=4,markeredgecolor='white',markeredgewidth=.7)
    ax.axhline(0,color='#D8DDE1',lw=.7,zorder=0)
    ax.set_xticks([0,1],['CTL (7 donors)','AD (6 donors)'],fontsize=8)
    ax.set_xlim(-.5,1.5);ax.set_title(labels[p],fontsize=10,loc='left',weight='bold')
    r=ef.loc[p]
    ax.text(.5,-.22,f'Mean difference (AD - CTL): {r.AD_minus_CTL:+.3f}',ha='center',va='top',transform=ax.transAxes,fontsize=8)
for ax in axs[:,0]:ax.set_ylabel('Mean fixed-program score')
fig.text(.04,.96,'AD2 | AD-associated shifts across regional and immune components',fontsize=14,weight='bold')
fig.text(.04,.925,'Large points: equal-weight group means +/- donor SD. Small points: individual donors. Seven CTL and six AD donors.',fontsize=9)
fig.text(.04,.898,'Each donor averages three dissections equally. Panels share a y-axis; numbers summarize descriptive group differences.',fontsize=9)
fig.text(.04,.065,'SD shows between-donor variation, not confidence limits. Bootstrap intervals and multiplicity-adjusted tests are supplied in tables.',fontsize=8)
fig.text(.04,.04,'Sensing and DAM are correlated; differing group profiles do not establish biological independence. See legend for limitations.',fontsize=8)
fig.text(.04,.018,'* mTORC1-associated expression is contextual. DAM includes LPL; an additional sensitivity omits LPL.',fontsize=8)
save(fig,'AD2_donor_condition_comparisons')

u=pd.read_csv(TAB/'donor_region_program_scores.csv');u=u[u.subset=='Main BAM-low microglia']
reg=pd.read_csv(TAB/'regional_condition_effects.csv')
selected=['Sensing','Maturation','Lipid uptake/synthesis','Efflux','DAM-associated','Interferon']
fig,axs=plt.subplots(2,3,figsize=(12,8.7),sharey=True)
fig.subplots_adjust(left=.08,right=.98,top=.84,bottom=.16,hspace=.43,wspace=.27)
for ax,p in zip(axs.flat,selected):
    for donor in donors:
        sub=u[(u.program==p)&(u.donor_id==donor)].set_index('region').reindex(['ARC','SCN','MM'])
        offset=-.06 if dm.loc[donor,'condition']=='CTL' else .06
        ax.plot(np.arange(3)+offset,sub.mean_score,color=colors[dm.loc[donor,'condition']],lw=.6,alpha=.30,marker='o',ms=2.5)
    for c,offset in [('CTL',-.06),('AD',.06)]:
        sub=u[(u.program==p)&(u.condition==c)].groupby('region').mean_score.mean().reindex(['ARC','SCN','MM'])
        ax.plot(np.arange(3)+offset,sub,color=colors[c],lw=2.2,marker='o',ms=5)
    ax.axhline(0,color='#D8DDE1',lw=.7,zorder=0)
    ax.set_xticks(range(3),['ARC','SCN','Mammillary'])
    ax.set_title(labels[p],fontsize=10,loc='left',weight='bold')
for ax in axs[:,0]:ax.set_ylabel('Mean fixed-program score')
fig.text(.04,.96,'AD3 | Regional-component shifts recur across hypothalamic dissections',fontsize=13,weight='bold')
fig.text(.04,.918,'Thin lines: repeated dissections from the same donor. Thick lines: equal-weight means of seven CTL or six AD donors.',fontsize=9)
fig.text(.04,.89,'Original dissection labels: ARC, SCN and MM (mammillary); these are tissue samples, not spatially resolved cell locations.',fontsize=9)
fig.legend(handles=[Line2D([0],[0],color=colors[c],lw=2,marker='o',label=c) for c in colors],loc='lower left',bbox_to_anchor=(.035,.075),ncol=2,frameon=False)
fig.text(.04,.045,'All 39 donor-region units meet the >=20-cell display threshold. No region is counted as an independent additional donor.',fontsize=8)
fig.text(.04,.022,'Condition-by-region tables compare within-donor SCN-minus-ARC and MM-minus-ARC contrasts between disease groups.',fontsize=8)
save(fig,'AD3_repeated_subregional_profiles')
print('Three figures saved',flush=True)
