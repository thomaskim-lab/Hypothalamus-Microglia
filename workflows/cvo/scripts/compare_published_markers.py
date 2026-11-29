"""Compare a documented, curated published marker list with manuscript regional DE.
This is not an exhaustive Van Hove marker discovery or an enrichment P-value test.
"""
from pathlib import Path
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
groups={
 'CVO vs WB, increased':('Clec7a Apoe Axl Ifi27l2a Ifi204 Ifitm3 Cybb Ccl12 Cd72 Tspo Cd74','Main Results; Figure 2C-D'),
 'WAM/DAM-like':('Lgals3 Fabp5 Itgax Lpl Spp1 Cd9 Cd63 Cst7 Lilrb4a','Figure 2F-G; archived code CVO-MGLIA (4) contrast'),
 'IFN-like':('Ifit3 Irf7 Cxcl10 Oas3 Ifit2 Stat1 Stat2','Figure 2H-I'),
 'WB microglial identity':('Sall1 P2ry12 Tmem119 Csmd3 Khdrbs3 Upk1b Sema4b','Main Results; Figure 2C-D'),
 'BAM':('Mrc1 Ms4a7 Lyz2 Lyve1 Cd163 Siglec1','Main Introduction/Results; Figure 1G-H')}
programs={
 'Sensing':'Gpr65 Csf2ra Lat2 Bcl2a1a Tspo Ctla2b',
 'Canonical maturation':'P2ry12 P2ry13 Fcrls Tmem119 Sall1 Siglech',
 'Lipid uptake/synthesis':'Lpl Fabp5 Srebf2','Cholesterol efflux':'Abca1 Abcg1',
 'Acsl1 (separate)':'Acsl1',
 'BAM identity':'Mrc1 Lyve1 Pf4 Cd163 F13a1',
 'Context/DAM-WAM':'Clec7a Gpnmb Spp1 Apoe Lgals3 Axl',
 'Core microglial context':'Csf1r Hexb'}
de=pd.read_csv(ROOT/'source_data/manuscript_adult_regional_DE.csv')
rows=[]
for group,(genes,evidence) in groups.items():
    for g in genes.split():
        r=de[de.gene==g]
        category='Other immune/IFN' if group=='IFN-like' or g in 'Ifi27l2a Ifi204 Ifitm3 Cybb Ccl12 Cd72 Cd74'.split() else 'Other published marker'
        for p,gs in programs.items():
            if g in gs.split():category=p;break
        rows.append({'published_marker_group':group,'gene':g,'evidence':evidence,
          'marker_list_scope':'Curated named/figure-labeled markers, not exhaustive state-defining DE',
          'manuscript_component':category,'tested_in_manuscript':len(r)>0,
          'hypothalamus_vs_cortex_log2FC':r.logFC.iloc[0] if len(r) else float('nan'),
          'manuscript_FDR':r.FDR.iloc[0] if len(r) else float('nan'),
          'hypothalamus_enriched_FDR_lt_0_05':bool(len(r) and r.logFC.iloc[0]>0 and r.FDR.iloc[0]<.05)})
a=pd.DataFrame(rows);a.to_csv(ROOT/'tables/published_marker_overlap_with_manuscript.csv',index=False)
summary=a.groupby('manuscript_component').agg(published_gene_entries=('gene','size'),
   hypothalamus_enriched_entries=('hypothalamus_enriched_FDR_lt_0_05','sum')).reset_index()
summary.to_csv(ROOT/'tables/published_marker_overlap_summary.csv',index=False)
print(a[a.hypothalamus_enriched_FDR_lt_0_05][['published_marker_group','gene','manuscript_component','hypothalamus_vs_cortex_log2FC','manuscript_FDR']].to_string(index=False))
