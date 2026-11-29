"""Build the fixed-panel ortholog table from frozen Ensembl Compara responses."""
from pathlib import Path
import json,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
P=ROOT/'source_data/orthology'
targets={'Gpr65':'GPR65','Csf2ra':'CSF2RA','Lat2':'LAT2','Bcl2a1a':'BCL2A1',
 'Bcl2a1b':'BCL2A1','Bcl2a1d':'BCL2A1','Tspo':'TSPO','Ctla2b':None,
 'P2ry12':'P2RY12','P2ry13':'P2RY13','Fcrls':None,'Tmem119':'TMEM119',
 'Sall1':'SALL1','Siglech':None,'Lpl':'LPL','Fabp5':'FABP5','Srebf2':'SREBF2',
 'Abca1':'ABCA1','Abcg1':'ABCG1'}
genes=pd.read_csv(ROOT/'source_data/gene_features.csv')
id_to_symbol=genes.set_index('gene_identifier').gene_symbol.to_dict()
rows=[]
for mouse,human in targets.items():
    a=json.loads((P/f'orthology_{mouse}.json').read_text())
    hits=[(d['id'],h) for d in a.get('data',[]) for h in d.get('homologies',[])]
    if mouse=='Lat2':hits=[(i,h) for i,h in hits if i=='ENSMUSG00000040751']
    source=';'.join(d['id'] for d in a.get('data',[]))
    if mouse=='Lat2':source='ENSMUSG00000040751'
    candidates=';'.join(h['target']['id']+':'+str(id_to_symbol.get(h['target']['id'],'not_in_atlas')) for _,h in hits)
    types=';'.join(sorted(set(h['type'] for _,h in hits)))
    include=human is not None
    matching=[h for _,h in hits if id_to_symbol.get(h['target']['id'])==human] if include else []
    if include:assert matching,f'Ortholog not verified in atlas gene identifiers: {mouse} -> {human}'
    note='Verified target; retained once per human program.'
    if mouse.startswith('Bcl2a1'):note='Mouse Bcl2a1a/Bcl2a1b/Bcl2a1d converge on human BCL2A1; one human score term, not three.'
    if mouse=='Lat2':note='Exact immune-adaptor Lat2 source selected; SLC7A8/Lat2 alias hit excluded.'
    if mouse=='Ctla2b':note='No human orthologue returned; excluded, no replacement.'
    if mouse=='Fcrls':note='No human orthologue returned; requested FCRLS excluded; FCRL2 is not substituted.'
    if mouse=='Siglech':note='Many-to-many CD33/SIGLEC6 candidates; no direct SIGLECH equivalent, excluded from fixed maturation panel.'
    rows.append({'mouse_gene':mouse,'mouse_ensembl_id':source,'human_gene':human or '',
      'human_ensembl_id':';'.join(h['target']['id'] for h in matching),
      'all_returned_human_candidates':candidates,'ensembl_homology_type':types or 'No human orthologue returned',
      'included_in_fixed_human_panel':include,'atlas_gene_available':bool(human in set(genes.gene_symbol)) if include else False,
      'note':note,'source_url':f'https://rest.ensembl.org/homology/symbol/mus_musculus/{mouse}?target_species=homo_sapiens;type=orthologues;content-type=application/json'})
out=ROOT/'tables';out.mkdir(exist_ok=True)
pd.DataFrame(rows).to_csv(out/'mouse_to_human_ortholog_mapping.csv',index=False)
print(pd.DataFrame(rows)[['mouse_gene','human_gene','included_in_fixed_human_panel','note']].to_string(index=False))
