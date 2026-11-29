from pathlib import Path
import csv,gzip,json,collections,shutil,math
base=Path(__file__).resolve().parents[1];root=base/'supplemental_tables';root.mkdir(exist_ok=True);src=base/'source_data';pd=base/'panel_data';sup=src/'supplementary_support';out=root/'csv';out.mkdir(exist_ok=True)
def read(p):
 with (gzip.open(p,'rt',newline='') if str(p).endswith('.gz') else p.open(newline='',encoding='utf-8-sig')) as h:return list(csv.DictReader(h))
def write(name,rows):
 assert rows,name
 headers=list(dict.fromkeys(k for r in rows for k in r))
 for r in rows:
  for k in headers:r.setdefault(k,'')
 with (out/name).open('w',newline='',encoding='utf-8') as h:
  w=csv.DictWriter(h,fieldnames=headers);w.writeheader();w.writerows(rows)
 return rows
parts=[]
def part(sheet,file,rows,table,note):
 write(file,rows);parts.append(dict(sheet=sheet,file=file,table=table,note=note,rows=rows))
samples=[]
for fn,ct in [('adult_WT_cells.csv.gz','Adult regional'),('KO_hypothalamus_QCpass_cells.csv.gz','Knockout'),('aging_cells.csv.gz','Aging (aged only)'),('AD_hypothalamus_cells.csv.gz','AD')]:
 rows=read(src/fn);groups=collections.defaultdict(list)
 for r in rows:groups[r['sample_id']].append(r)
 for sid,rr in groups.items():
  obj={'Adult regional':'adult_WT_scRNA_microglia_scored.rds','Knockout':'adult_KO_scRNA_microglia_scored.rds','Aging (aged only)':'aging_scRNA_microglia_scored.rds','AD':'AD_hypothalamus_scRNA_microglia_scored.rds'}
  r=rr[0];samples.append(dict(analysis=ct,sample_id=sid,region=r['region'],genotype=r['genotype'],age=r.get('age','Not supplied'),sex=r.get('sex','Not supplied'),retained_QCpass_cells=len(rr),source_object=obj[ct],replication='One biological sample; repeated WT IDs across adult/KO are shared animals',design_note='Age/dataset confounded' if ct.startswith('Aging') else ('One sample per genotype; descriptive only' if ct=='AD' else 'Two biological samples per group')))
part('S1 Samples','Table_S1A_sample_design.csv',samples,'S1','Analysis-specific retained counts. TKI1/TKI2 occur in adult regional and KO contexts and must not be double-counted as independent animals. Young aging references are adult hypothalamic TKI1/TKI2.')
units=read(sup/'development_original_unit_counts.csv')
part('S1 Development units','Table_S1B_developmental_units.csv',units,'S1','Original library identifiers are not verified independent animals; plotted indicates at least five retained cells in that subset.')
resources=[dict(resource='Allen Brain Cell Atlas',accession='Zhuang-ABCA-2; release 20260711',assay='MERFISH',material='One adult male mouse; sections .028, .034, .039',analysis='Atlas-annotated microglia and BAMs; measured Sall1/Lpl',source='https://alleninstitute.github.io/abc_atlas_access/descriptions/Zhuang-ABCA-2.html'),dict(resource='10x adult mouse brain example',accession='V1_Adult_Mouse_Brain; release 1.1.0',assay='Visium',material='One adult coronal section; 2,702 tissue spots',analysis='Hypothalamic landmark ROI vs cortex; mixed-cell spatial support',source='https://s3-us-west-2.amazonaws.com/10x.files/samples/spatial-exp/1.1.0/V1_Adult_Mouse_Brain/'),dict(resource='STOmicsDB lifespan hypothalamus',accession='STDS0000382',assay='Stereo-seq',material='DevHypo_Mouse.spatial.E13.h5ad; batch E13_8; 3,266 bins',analysis='Early embryonic spatial support; E13 filename vs E13.5 provider stage discrepancy',source='https://db.cngb.org/stomics/datasets/STDS0000382/summary'),dict(resource='MOSTA',accession='STDS0000058; CNP0001543',assay='Stereo-seq',material='E16.5_E1S3_cell_bin_whole_brain.h5ad; 65,303 source-segmented cells',analysis='Source-labeled hypothalamus, diencephalon and developing cortex',source='https://db.cngb.org/stomics/datasets/STDS0000058/summary')]
part('S1 Spatial datasets','Table_S1C_spatial_resources.csv',resources,'S1','Provenance reproduced from existing Dataset_sources.md; single-cell accessions remain to be supplied from the upstream manuscript, and are not invented here.')
sets=read(src/'sets.csv');mods=read(src/'mods.csv');defs=[]
primary={'Sensing_primary','Canonical_maturation','Lipid_uptake_synthesis','Cholesterol_efflux','Core_microglia_identity'}
controls={'DAM_activation','ISG_interferon','MHCII_antigen_presentation','Inflammatory_NFkB'}
for r in sets:defs.append(dict(program=r['program'],gene=r['gene'],role='Primary' if r['program'] in primary else 'Identity filter / sensitivity',reference='Frozen adult WT custom-program gene parameters',definition_note='Efflux-associated, not a direct cholesterol flux assay' if r['program']=='Cholesterol_efflux' else ''))
for r in mods:
 if r['module'] in controls:defs.append(dict(program=r['module'],gene=r['gene'],role='Immune control',reference='Frozen module-specific gene parameters',definition_note=''))
part('S2 Gene definitions','Table_S2A_program_membership.csv',defs,'S2','All fixed memberships, including sensitivity sets. Main efflux-associated definition is Abca1/Abcg1/Acsl1; older Figure 4 used two genes.')
refs=[]
for r in read(src/'params.csv'):refs.append(dict(reference_kind='Custom program',module='Gene reference shared across custom programs',gene=r['gene'],reference_mean=r['reference_mean'],reference_sd=r['reference_sd']))
for r in read(src/'mp.csv'):
 if r['module'] in controls:refs.append(dict(reference_kind='Immune control',module=r['module'],gene=r['gene'],reference_mean=r['reference_mean'],reference_sd=r['reference_sd']))
part('S2 Scoring reference','Table_S2B_frozen_reference_parameters.csv',refs,'S2','Gene reference parameters for log-normalized expression; preserved at source precision.')
write('Table_S2C_gene_availability.csv',read(src/'gene_coverage.csv'))
targets=set(r['gene'] for r in read(pd/'prespecified_gene_groups.csv'))
def de_file(original,new):
 rr=read(src/original);write(new,rr);return [r for r in rr if r['gene'] in targets]
reg=de_file('adult_WT_Hypothalamus_vs_Cortex_pseudobulk_DE.csv','Table_S3_adult_regional_DE_ALL_GENES.csv')
part('S3 Selected regional genes','Table_S3_selected_figure_genes.csv',reg,'S3','Workbook shows prespecified figure genes; complete tested-gene results are in Table_S3_adult_regional_DE_ALL_GENES.csv. FDR from the existing sample-aware pseudobulk analysis; two samples per region.')
dev=read(src/'development_subset_gene_profiles.csv')
for r in dev:r['pseudobulk_log2_CPM_plus_1']=r.pop('mean_log_expression')
part('S4 Development genes','Table_S4A_developmental_gene_profiles.csv',dev,'S4','Original-library-by-stage-by-subset pseudobulk expression, not mean cell log-expression. Fraction detected is descriptive; original units are not verified independent animals.')
write('Table_S4B_developmental_component_profiles.csv',read(src/'development_subset_program_profiles.csv'))
write('Table_S4C_stage_gene_standardized_profiles.csv',read(pd/'F2_01_developmental_gene_atlas.csv'))
ko=[]
for gene in ['Stat1','Irf1']:ko+=de_file(f'adult_KO_Hypothalamus_{gene}-null_vs_WT_pseudobulk_DE.csv',f'Table_S5_{gene}_KO_DE_ALL_GENES.csv')
part('S5 Selected KO genes','Table_S5_selected_figure_genes.csv',ko,'S5','Complete tested-gene results accompany this workbook in two CSV files. Shared downward Lpl/Fabp5/Srebf2 directions do not individually meet FDR < 0.05.')
ks=[r for r in read(pd/'all_sample_program_scores.csv') if r['context']=='Knockout'];kw=collections.defaultdict(list)
for r in ks:
 if r['genotype']=='WT':kw[r['program']].append(float(r['score']))
for r in ks:
 r['wt']=sum(kw[r['program']])/len(kw[r['program']]);r['delta']=float(r['score'])-r['wt']
part('S5 KO component samples','Table_S5_component_scores_by_sample.csv',ks,'S5','Two samples per genotype; delta is each sample score minus the mean WT score. No cell-level inferential test.')
write('Table_S5_lipid_within_core_states.csv',[r for r in read(src/'KO_within_state_program_profiles.csv') if r['program']=='Lipid_uptake_synthesis'])
ctx=[]
for old,new in [('aging_Hypothalamus_18M_vs_8WK_pseudobulk_DE_EXPLORATORY.csv','Table_S6A_aging_DE_ALL_GENES.csv'),('AD_hypothalamus_App_vs_WT_DESCRIPTIVE.csv','Table_S6B_App_DE_ALL_GENES.csv'),('AD_hypothalamus_Tau_vs_WT_DESCRIPTIVE.csv','Table_S6C_Tau_DE_ALL_GENES.csv'),('AD_hypothalamus_Tau_App_vs_WT_DESCRIPTIVE.csv','Table_S6D_Tau_App_DE_ALL_GENES.csv')]:ctx+=de_file(old,new)
part('S6 Selected context genes','Table_S6_selected_figure_genes.csv',ctx,'S6','Four complete tested-gene CSVs accompany this workbook. Aging is confounded with dataset. AD has one sample per genotype; PValue/FDR unavailable, never zero.')
part('S6 Component responses','Table_S6E_context_scores_by_sample.csv',read(pd/'context_scores_and_differences.csv'),'S6','Context-specific WT baselines; descriptive score differences. No claim of replicated AD inference.')
part('S7 Identity-filter scores','Table_S7A_sensing_identity_filters.csv',read(sup/'10_CHECK3_sensing_score_microglia_subsets_by_sample.csv'),'S7','Within-discovery sensing profiles under Sall1/BAM filters; not independent replication or definitive anatomical BAM exclusion.')
part('S7 Leave-one-gene-out','Table_S7B_sensing_leave_one_gene_out.csv',read(sup/'10_CHECK1_sensing_leave_one_gene_out_sample_scores.csv'),'S7','Sample summaries under sensing-gene omission, using the original saved scoring convention. Do not combine directly with differently normalized component score scales.')
write('Table_S7C_KO_lipid_sensitivity.csv',read(sup/'KO_lipid_sensitivity_contrasts.csv'))
index=[dict(table='S1',title='Samples and dataset provenance',content='Sample design, developmental units, spatial resources',files='Table_S1A-C',scope='Single-cell accessions need upstream author metadata'),dict(table='S2',title='Program definitions and scoring references',content='Membership, frozen means/SDs, available genes',files='Table_S2A-C',scope='Fixed definitions; main efflux-associated set includes Acsl1'),dict(table='S3',title='Adult regional differential expression',content='All tested genes, effect sizes and FDR; selected figure genes in workbook',files='Table_S3_adult_regional_DE_ALL_GENES.csv',scope='Formal pseudobulk; n=2 per region'),dict(table='S4',title='Developmental expression profiles',content='Library/subset profiles and stage-standardized figure values',files='Table_S4A-C',scope='Cross-sectional; original units not verified animals'),dict(table='S5',title='STAT1 and IRF1 knockout responses',content='All tested genes in each KO, sample component scores, core-state lipid scores',files='Table_S5*',scope='Formal pseudobulk; n=2 per genotype'),dict(table='S6',title='Aging and AD context responses',content='All tested genes in four contrasts and sample program scores',files='Table_S6A-E',scope='Age/dataset confounded; AD n=1/genotype descriptive'),dict(table='S7',title='Program sensitivity and identity filters',content='Sall1/BAM filtering, sensing omission, KO lipid sensitivity',files='Table_S7A-C',scope='Supplemental support within the existing discovery datasets')]
write('TABLE_INDEX.csv',index)
def typed(r,headers=None):
 out=[]
 for k in (headers or list(r)):
  v=r.get(k,'')
  if v in ['','NA','NaN','nan']:out.append(None);continue
  if k in ['gene','program','module','sample_id','original_id','stage','original_unit','merged_sample_id']:out.append(v);continue
  if v in ['TRUE','FALSE']:out.append(v=='TRUE');continue
  try:
   f=float(v);out.append(int(f) if f.is_integer() else f)
  except (ValueError,TypeError):out.append(v)
 return out
sheets=[dict(sheet='Index',table='Index',note='Workbook: definitions and selected-gene summaries. Accompanying CSVs: complete tested-gene DE results. Blank numeric cells represent unavailable values, including AD PValue/FDR.',headers=list(index[0]),values=[typed(r) for r in index])]
for p in parts:
 headers=list(p['rows'][0])
 if 'logFC' in headers:
  priority=['gene','comparison','logFC','FDR','PValue','n_reference_samples','n_test_samples','reference_group','test_group','logCPM','reference_logCPM','test_logCPM','F','inferential_status','caveat']
  headers=[h for h in priority if h in headers]+[h for h in headers if h not in priority]
 if 'pseudobulk_log2_CPM_plus_1' in headers:
  headers=['subset','stage','original_id','n_cells','gene','pseudobulk_log2_CPM_plus_1','fraction_detected']
 sheets.append(dict(sheet=p['sheet'],table=p['table'],file=p['file'],note=p['note'],headers=headers,values=[typed(r,headers) for r in p['rows']]))
(root/'workbook_input.json').write_text(json.dumps(sheets,allow_nan=False),encoding='utf-8')
checks={}
for f in out.glob('*ALL_GENES.csv'):
 rr=read(f);assert len({r['gene'] for r in rr})==len(rr),f
 if '_App_' in f.name or '_Tau_' in f.name:
  assert all(r['FDR'] in ['NA',''] for r in rr),f
 checks[f.name]=len(rr)
(root/'verification.json').write_text(json.dumps(checks,indent=2))
print(f'{len(sheets)} workbook sheets; {len(list(out.glob("*.csv")))} CSV files; genome-wide row counts: {checks}')
