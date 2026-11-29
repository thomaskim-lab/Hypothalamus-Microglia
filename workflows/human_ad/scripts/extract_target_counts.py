"""Extract fixed-panel counts from cached/public release without loading the atlas.

Writes target counts plus full-library totals, sufficient for all analyses.
"""
from pathlib import Path
import json
from remote_hypoad import HTTPFile
import h5py,numpy as np,pandas as pd
from scipy import sparse
OUT=Path(__file__).resolve().parents[1];SRC=OUT/'source_data'
programs=json.loads((SRC/'fixed_programs.json').read_text())
genes=list(dict.fromkeys(sum(programs.values(),[])+['ACSL1','LDLR','CD68','AIF1','PTPRC']))
feature_file=SRC/'release_gene_features.csv'
var=pd.read_csv(feature_file).iloc[:,0].astype(str).to_numpy()
assert len(set(var))==len(var)
aliases={'EPRS1':'EPRS','NHERF1':'SLC9A3R1','WARS1':'WARS'}
pd.DataFrame({'gene':genes,'release_symbol':[aliases.get(g,g) for g in genes],'available':[aliases.get(g,g) in set(var) for g in genes]}).to_csv(OUT/'tables/gene_availability.csv',index=False)
genes=[g for g in genes if aliases.get(g,g) in set(var)]
gi=np.array([np.flatnonzero(var==aliases.get(g,g))[0] for g in genes])
meta=pd.read_csv(SRC/'author_annotated_myeloid_metadata.csv.gz',low_memory=False)
meta=meta[meta.is_primary_data.eq(True)].sort_values('source_row').reset_index(drop=True)
meta.to_csv(SRC/'extracted_myeloid_metadata.csv.gz',index=False)
indices=meta.source_row.to_numpy()
url='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE342nnn/GSE342635/suppl/GSE342635_HypoAD.h5ad'
r=HTTPFile(url,51107823722)
target=np.zeros((len(meta),len(genes)),dtype=np.float32)
totals=np.zeros(len(meta),dtype=np.float64)
with h5py.File(r,'r') as f:
    ptr=f['X/indptr'][:]
    assert np.array_equal(ptr,f['layers/counts/indptr'][:])
    for first in range(0,480524,5000):
        end=min(first+5000,480524)
        ix=np.flatnonzero((indices>=first)&(indices<end))
        if not len(ix):continue
        a,b=int(ptr[first]),int(ptr[end])
        values=f['X/data'][a:b];cols=f['X/indices'][a:b]
        assert np.isfinite(values).all() and (values>=0).all() and np.equal(values,np.floor(values)).all()
        block=sparse.csr_matrix((values,cols,ptr[first:end+1]-a),shape=(end-first,len(var)))
        selected=block[indices[ix]-first]
        target[ix]=selected[:,gi].toarray()
        totals[ix]=np.asarray(selected.sum(1)).ravel()
        if first%25000==0:print('extracted source rows',first,'selected',len(ix),flush=True)
assert (totals>0).all() and (target.sum(1)<=totals).all()
np.savez_compressed(SRC/'fixed_panel_raw_counts.npz',counts=target,library_size=totals,genes=np.array(genes),source_rows=indices)
pd.DataFrame({'gene':var}).to_csv(SRC/'release_gene_features.csv',index=False)
print('COMPLETE',target.shape,'total counts',int(totals.sum()),flush=True)
