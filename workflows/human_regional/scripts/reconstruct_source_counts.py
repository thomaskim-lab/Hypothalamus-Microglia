"""Reconstruct the packaged 17,007 selected count rows using validated HTTP ranges.
Set HU2_CACHE_DIR to choose a persistent download cache. No complete neuronal
or non-neuronal expression matrix is downloaded. Frozen selected metadata is
the input; the authors' preprocessing and taxonomy are not recomputed.
"""
from pathlib import Path
import sys,json,time,concurrent.futures as cf
from remote_h5 import ROOT as CACHE_ROOT
from remote_h5 import HTTPFile,h5py
import numpy as np,pandas as pd
from scipy.sparse import csr_matrix,save_npz
ROOT=CACHE_ROOT
OUT=Path(__file__).resolve().parents[1]/'source_data'
URL='https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com/expression_matrices/WHB-10Xv3/20240330/WHB-10Xv3-Nonneurons-raw.h5ad'
SIZE=4750864855

def run():
    r=HTTPFile(URL,SIZE,block=65536)
    bulk=HTTPFile(URL,SIZE,block=1048576)
    with h5py.File(r,'r') as f:
        cfg=f.id.get_mdc_config();cfg.max_size=128*1024**2;cfg.min_size=16*1024**2;cfg.initial_size=64*1024**2;cfg.set_initial_size=True;f.id.set_mdc_config(cfg)
        if not (ROOT/'matrix_obs.npy').exists():
            print('Reading matrix cell identifiers',flush=True)
            labels=f['obs/cell_label'].asstr()[:].astype(str)
            np.save(ROOT/'matrix_obs.npy',labels)
        else:labels=np.load(ROOT/'matrix_obs.npy')
        ids=f['var/gene_identifier'].asstr()[:]
        sg=f['var/gene_symbol']
        symbols=sg.asstr()[:] if isinstance(sg,h5py.Dataset) else sg['categories'].asstr()[:][sg['codes'][:]]
        genes=pd.DataFrame({'gene_identifier':ids,'gene_symbol':symbols})
        genes.to_csv(OUT/'gene_features.csv',index=False)
        print('Header read',len(labels),'cells',len(ids),'genes',flush=True)
        meta=pd.read_csv(OUT/'cell_metadata.csv.gz')
        index=pd.Index(labels);rows=index.get_indexer(meta.cell_label)
        assert np.all(rows>=0) and len(set(rows))==len(meta)
        order=np.argsort(rows);rows=rows[order];meta=meta.iloc[order].reset_index(drop=True)
        ptr=f['X/indptr'][:];chunk=f['X/data'].chunks[0]
        np.save(ROOT/'matrix_indptr.npy',ptr)
        print('Sparse pointers read; target row range',rows.min(),rows.max(),flush=True)
        assert f['X'].attrs['encoding-type']=='csr_matrix'
        needed=set()
        physical_spans=[]
        for ds in [f['X/data'],f['X/indices']]:
            # Legacy HDF5 get_chunk_info_by_coord scans the entire chunk tree remotely.
            # Direct reads use indexed lookup. Trace first/last payload ranges, prefetch
            # their physical span (the terminal microglial block), then subset rows.
            payload=[]
            for row in [rows[0],rows[-1]]:
                before=len(r.read_trace);a,b=map(int,(ptr[row],ptr[row+1]));ds[a:b]
                payload.extend((a,n) for a,n in r.read_trace[before:] if n>4096)
            assert payload,'No compressed payload ranges identified'
            lo=min(a for a,n in payload);hi=max(a+n for a,n in payload)
            physical_spans.append({'dataset':ds.name,'start_byte':lo,'end_byte_exclusive':hi})
            needed.update(range(lo//bulk.block*bulk.block,(hi-1)//bulk.block*bulk.block+1,bulk.block))
            print('Planned',ds.name,'physical MB',(hi-lo)/1e6,flush=True)
        missing=[b for b in sorted(needed) if not (bulk.cache/f'{b}.bin').exists()]
        print('Extracting',len(rows),'nuclei; range blocks',len(missing),'MB',len(missing)*bulk.block/1e6,flush=True)
        start=time.monotonic();last=start
        with cf.ThreadPoolExecutor(max_workers=12) as pool:
            for i,_ in enumerate(pool.map(bulk.fetch,missing)):
                if time.monotonic()-last>15:print('Downloaded blocks',i+1,'/',len(missing),flush=True);last=time.monotonic()
        lengths=ptr[rows+1].astype(np.int64)-ptr[rows];localptr=np.r_[0,np.cumsum(lengths)]
        values=np.empty(localptr[-1],dtype=np.float32);indices=np.empty(localptr[-1],dtype=np.int32)
        for i,row in enumerate(rows):
            a,b=map(int,(ptr[row],ptr[row+1]));la,lb=localptr[i:i+2]
            v=f['X/data'][a:b];ix=f['X/indices'][a:b]
            assert np.isfinite(v).all() and np.all(v>=0) and np.allclose(v,np.rint(v))
            values[la:lb]=v;indices[la:lb]=ix
            if i and i%5000==0:print('Extracted rows',i,'/',len(rows),flush=True)
        x=csr_matrix((values,indices,localptr),shape=(len(rows),len(ids)))
        meta['raw_library_size']=np.asarray(x.sum(1)).ravel();meta['n_detected_genes']=np.diff(x.indptr)
        assert (meta.raw_library_size>0).all()
        save_npz(OUT/'target_myeloid_counts.npz',x);meta.to_csv(OUT/'cell_metadata.csv.gz',index=False)
        report={'source_url':URL,'source_file_bytes':SIZE,'n_nuclei':len(meta),'n_genes':len(ids),
          'n_nonzero':x.nnz,'selected_gene_counts_are_integer':True,'complete_expression_file_downloaded':False,
          'http_range_bytes_cached':sum(p.stat().st_size for p in (ROOT/'range_cache').rglob('*.bin')),
          'full_source_checksum_verified':False,'source_release':'20240330','metadata_release':'20241115'}
        report['prefetched_microglial_physical_spans']=physical_spans
        (OUT/'extraction_provenance.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
        print(json.dumps(report,indent=2),flush=True)

if __name__=='__main__':run()
