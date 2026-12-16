"""Independent check of GSE268014. Usage: python spatial_check.py VISIUM_FOLDER ANNOTATION_TSV_FOLDER
Export the RDS files first with the supplied export_annotations.R. Requires numpy, pandas.
Use the folder structure in Additional file 3.
"""
from pathlib import Path
import gzip,sys
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parent
src=out.parent
vis,ann=map(Path,sys.argv[1:])
meta=pd.read_csv(ann/'spots.tsv',sep='\t')
hpv=pd.read_csv(ann/'samples.tsv',sep='\t').set_index('Sample').HPV
gene=pd.read_csv(src/'Held_out_malignant_cells/reference_sets.tsv',sep='\t').set_index('set').genes.str.split(', ')
full,core,stroma,orig,fib=gene.iloc[:5]
tbs=(src/'Budding_head_to_head/TBS28.txt').read_text(encoding='utf-8-sig').split()
common=[g for g in orig if g not in tbs and g!='P3H2']
assert len(common)==24 and len(tbs)==28
def std(x):return (x-x.mean(0))/x.std(0)
def section(sample,d):
    matrix=next(vis.glob('GSM*_'+sample+'_*matrix.mtx.gz'))
    prefix=str(matrix)[:-13]
    def features(s):return gzip.open(prefix+s+'.tsv.gz','rt')
    idx=pd.Index([s.strip() for s in features('barcodes')])
    ii=idx.get_indexer(d.SpotID)
    assert min(ii)>=0 and len(set(ii))==len(ii)
    genes=[s.split('\t')[1].removeprefix('GRCh38_') for s in features('features')]
    wanted=sorted(set(full+orig+fib+tbs).intersection(genes))
    ix=np.zeros(len(genes)+1,dtype=int)
    for j,g in enumerate(wanted):ix[genes.index(g)+1]=j+1
    a=np.zeros((len(idx),len(wanted)+1))
    with gzip.open(matrix,'rb') as f:
        line=f.readline()
        while line.startswith(b'%'):line=f.readline()
        assert list(map(int,line.split()))[:2]==[len(genes),len(idx)]
        for chunk in pd.read_csv(f,sep=r'\s+',header=None,dtype=np.int32,chunksize=500000):
            g,b,v=chunk.to_numpy().T
            np.add.at(a,(b-1,ix[g]),v)
    a=a[ii];total=a.sum(1);keep=total>=500
    x=pd.DataFrame(np.log1p(a[keep,1:]*1e4/total[keep,None]),columns=wanted)
    z=(x-x.mean())/x.std(ddof=0)
    mask=d.binCNAstatus.eq('Malignant') & d.EpiStroma.ne('Filtered_Out') & d.CNAsignal.notna()
    m=mask.to_numpy()[keep]
    if m.sum()<200:return []
    def score(s,raw=False):
        return (x if raw else z).filter(items=s).mean(axis=1).to_numpy()[m]
    scores={'full':score(full),'core':score(core),'TBS':score(tbs,True),
            'full_without_stromal14':score([g for g in full if g not in stroma])}
    Y=std(np.column_stack(list(scores.values())))
    rows=[]
    for label,target in [('original',orig),('common',common)]:
        X=std(np.column_stack([score(fib),score(target),d.CNAsignal.to_numpy()[keep][m]]))
        B=np.linalg.solve(X.T@X,X.T@Y)
        for k,key in enumerate(scores):
            if label=='original' and key=='TBS':continue
            rows.append([sample,hpv[sample],m.sum(),label,key,B[0,k],B[1,k]])
    print(sample,m.sum(),flush=True)
    return rows
rows=[]
for name,d in meta.groupby('Sample'):rows.extend(section(name,d))
df=pd.DataFrame(rows,columns=['sample','HPV','spots','reference','score','fib','pemt'])
df.to_csv(out/'spatial_coefficients.csv',index=False)
from paired_summary import make
make(out/'spatial_coefficients.csv',out/'spatial_summary.csv')
