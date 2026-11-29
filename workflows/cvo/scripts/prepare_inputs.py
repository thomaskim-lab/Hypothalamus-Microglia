"""Download deposited baseline matrices and reconstruct the authors' retained cells.

python scripts/prepare_inputs.py --downloads path/to/downloads
Default: reuse packaged source_data; run this only to reconstruct inputs from GEO.
Dependencies: numpy, scipy, pandas, h5py. Internet access required for missing files.
"""
import argparse,hashlib,json,sys,urllib.request
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
import h5py,numpy as np,pandas as pd
from scipy.sparse import csc_matrix,hstack,save_npz

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--downloads',type=Path,required=True)
    args=ap.parse_args();d=args.downloads;d.mkdir(parents=True,exist_ok=True)
    dest=ROOT/'source_data';dest.mkdir(exist_ok=True)
    base='https://ftp.ncbi.nlm.nih.gov/geo/'
    urls={'GSE337965_ME_AP_WB_Macrophage.subset_final.csv.gz':base+'series/GSE337nnn/GSE337965/suppl/GSE337965_ME_AP_WB_Macrophage.subset_final.csv.gz'}
    libs={'ME':('GSM9863659','ME_CD45_cells'),'AP':('GSM9863660','AP_CD45_cells'),'WB':('GSM9863661','WB_CD45_cells')}
    for tissue,(gsm,stem) in libs.items():
        name=f'{gsm}_{stem}_raw_feature_bc_matrix.h5'
        urls[name]=base+f'samples/GSM9863nnn/{gsm}/suppl/{name}'
    records=[]
    for name,url in urls.items():
        p=d/name
        if not p.exists() or not p.stat().st_size:urllib.request.urlretrieve(url,p)
        records.append({'file':name,'url':url,'bytes':p.stat().st_size,'sha256':hashlib.file_digest(p.open('rb'),'sha256').hexdigest()})
    m=pd.read_csv(d/'GSE337965_ME_AP_WB_Macrophage.subset_final.csv.gz')
    assert m.cell_id.is_unique
    m['raw_barcode']=m.cell_id.str.replace(r'-\d+$','-1',regex=True)
    matrices=[];audit=[];files=[]
    for tissue,(gsm,stem) in libs.items():
        name=f'{gsm}_{stem}_raw_feature_bc_matrix.h5';files.append(name)
        with h5py.File(d/name) as f:
            g=f['matrix'];bar=g['barcodes'][:];ptr=g['indptr'][:]
            assert np.all(bar[:-1]<=bar[1:])
            target=np.array(m.raw_barcode.tolist(),dtype=bar.dtype)
            col=np.searchsorted(bar,target)
            assert np.all(col<len(bar)) and np.all(bar[col]==target)
            symbols=np.array([v.decode() for v in g['features']['name'][:]])
            ids=np.array([v.decode() for v in g['features']['id'][:]])
            rr=[];vv=[];pp=[0]
            for c in col:
                lo,hi=map(int,(ptr[c],ptr[c+1]));rr.extend(g['indices'][lo:hi]);vv.extend(g['data'][lo:hi]);pp.append(len(rr))
            x=csc_matrix((np.array(vv),np.array(rr),np.array(pp)),shape=(len(symbols),len(m)))
            matrices.append(x);umi=np.asarray(x.sum(0)).ravel()
            mito=np.asarray(x[np.char.startswith(symbols,'mt-')].sum(0)).ravel()/np.maximum(umi,1)*100
            for i in range(len(m)):
                audit.append({'cell_id':m.cell_id[i],'annotation_tissue':m.tissue[i],'file':name,
                  'library_umi':int(umi[i]),'raw_mito_percent':float(mito[i]),'annotation_mito_percent':float(m['perc.mito'][i])})
            if len(matrices)==1: refsymbols=symbols;refids=ids
            else: assert np.array_equal(symbols,refsymbols) and np.array_equal(ids,refids)
    u=np.vstack([np.asarray(x.sum(0)).ravel() for x in matrices]);best=u.argmax(0)
    expected=[list(libs).index(t) for t in m.tissue]
    assert np.array_equal(best,expected),'Tissue/library mismatch; stop and inspect before analysis'
    assert np.all(u.max(0)>0)
    m['best_library_file']=[files[j] for j in best]
    m['best_umi']=u.max(0);m['second_library_umi']=np.sort(u,axis=0)[-2]
    x=hstack([matrices[expected[i]][:,i] for i in range(len(m))],format='csc')
    save_npz(dest/'retained_counts.npz',x)
    m.to_csv(dest/'cell_metadata.csv',index=False)
    pd.DataFrame({'feature_id':refids,'gene':refsymbols}).to_csv(dest/'features.csv',index=False)
    pd.DataFrame(audit).to_csv(dest/'barcode_matrix_audit.csv',index=False)
    (dest/'download_manifest.json').write_text(json.dumps(records,indent=2),encoding='utf-8')
    print(f'Validated {len(m)} retained cells; no reclustering or new cell calling.')

if __name__=='__main__':main()
