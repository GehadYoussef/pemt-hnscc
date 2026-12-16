"""Descriptive gene-source panels. Uses the same TISCH2 inputs and the GSE181919 UMI count matrix from GEO."""
import argparse,gzip,sys
from pathlib import Path
import numpy as np
import pandas as pd
import h5py
from scipy import sparse

def report(ds,expr,genes,typ,groups,mode,patient='all'):
    m=typ=='malignant';f=typ=='fibroblast_stromal'
    sums=expr.sum(axis=0);mg=expr[m].mean(axis=0);fg=expr[f].mean(axis=0)
    with np.errstate(invalid='ignore',divide='ignore'):
        df=pd.DataFrame({'cohort':ds,'patient':patient,'gene':genes,'malignant_total_share':expr[m].sum(axis=0)/sums,'fibroblast_total_share':expr[f].sum(axis=0)/sums,'malignant_equal_cell_share':mg/(mg+fg),'n_malignant':m.sum(),'n_fibroblast':f.sum()})
    df['core']=df.gene.isin(groups[0]);df['TBS']=df.gene.isin(groups[1]);return df

def main():
    p=argparse.ArgumentParser()
    for key in ['held','tbs','cells','choi','out']:p.add_argument('--'+key,type=Path,required=True)
    a=p.parse_args();sys.path.insert(0,str(a.held));from heldout_malignant_cells import h5column
    sets=pd.read_csv(a.held/'reference_sets.tsv',sep='\t').set_index('set').genes
    core=sets['malignant_core'].split(', ');tbs=a.tbs.read_text(encoding='utf-8-sig').split()
    wanted=sorted(set(core+tbs));records=[];fold=[]
    for ds in ('GSE103322','GSE150321'):
        d=next(a.cells.glob('*'+ds+'*'))
        for label,path in [('all',d/(d.name+'.h5ad')),('groups',d/(d.name+'_labelled.h5ad'))]:
            with h5py.File(path) as w:
                x=w['X'];mat=sparse.csr_matrix((x['data'][:],x['indices'][:],x['indptr'][:]),shape=tuple(x.attrs['shape']))
                names=pd.Index(h5column(w['var/_index']));genes=[g for g in wanted if g in names]
                expr=np.expm1(mat[:,names.get_indexer(genes)].toarray().astype(float))
                if label=='all':
                    records.append(report(ds,expr,genes,h5column(w['obs/standard_cell_type']),[core,tbs],label))
                else:
                    labs=h5column(w['obs/training_label']);hi=expr[labs=='pEMT_high'].mean(axis=0);low=expr[labs=='epithelial_like'].mean(axis=0)
                    fold.extend([dict(cohort=ds,gene=g,core=g in core,TBS=g in tbs,pEMT_high_mean=hi[i],epithelial_like_mean=low[i],higher_in_pEMT_high=hi[i]>low[i]) for i,g in enumerate(genes)])
    meta=pd.read_csv(a.choi/'GSE181919_Barcode_metadata.txt.gz',sep='\t',index_col=0)
    with gzip.open(a.choi/'GSE181919_UMI_counts.txt.gz','rb') as stream:
        cells=[v.decode().replace('.','-') for v in stream.readline().strip().split(b'\t')]
        meta=meta.loc[cells];ix=np.flatnonzero(meta['tissue.type'].eq('CA'));meta=meta.iloc[ix]
        total=np.zeros(len(ix),dtype=float);retain={}
        for line in stream:
            symbol,values=line.split(b'\t',1);counts=np.fromstring(values,sep='\t',dtype='int32')[ix];total+=counts
            symbol=symbol.decode()
            if symbol in wanted:retain[symbol]=counts
    assert total.min()>0
    genes=sorted(retain);expr=np.stack([retain[g]/total*1e4 for g in genes],axis=1)
    ct=meta['cell.type'].map({'Malignant.cells':'malignant','Fibroblasts':'fibroblast_stromal'}).fillna('other').to_numpy()
    records.append(report('GSE181919',expr,genes,ct,[core,tbs],'all'))
    for patient,m in meta.groupby('patient.id'):
        k=meta.index.isin(m.index)
        if sum(ct[k]=='malignant')>=20 and sum(ct[k]=='fibroblast_stromal')>=20:records.append(report('GSE181919',expr[k],genes,ct[k],[core,tbs],'patient',patient))
    df=pd.concat(records)
    with pd.ExcelWriter(a.out,engine='openpyxl') as w:
        df.to_excel(w,sheet_name='Gene_source',index=False)
        pd.DataFrame(fold).to_excel(w,sheet_name='Discovery_state',index=False)
if __name__=='__main__':main()

