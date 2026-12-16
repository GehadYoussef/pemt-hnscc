"""Recalculate paired statistics from unlinked coefficients or a local fit.
The public sequence numbers preserve resampling order. They are not repository IDs.
"""
from pathlib import Path
import csv,sys
import numpy as np
ROOT=Path(__file__).resolve().parent
def boot_original(n,h,endpoint):
    # Primary script visits 15 quantities in HPV-negative then HPV-positive cases.
    # The fibroblast and pEMT paired differences occupy positions 4 and 7.
    rng=np.random.default_rng(20261203)
    if h=='HPVpos':
        for _ in range(15):
            rng.choice(15,(10000,15))
    for _ in range({'fib':4, 'pemt':7}[endpoint]):
        ix=rng.choice(n,(10000,n))
    return ix
def make(src,dest):
    with open(src,encoding="utf-8-sig",newline="") as stream:
        rows=list(csv.DictReader(stream))
    res=[]
    for h,n in [('HPVneg',15),('HPVpos',8)]:
        for r in ['common','original']:
            pick=[z for z in rows if z['HPV']==h and z['reference']==r]
            ids=sorted({z['sample'] for z in pick})
            assert len(ids)==n
            scores=sorted({z['score'] for z in pick})
            lookup={(z['sample'],z['score']):z for z in pick}
            assert len(lookup)==len(pick)==len(scores)*n
            for end in ['fib','pemt','absolute_fib']:
                def v(score):
                    x=np.array([float(lookup[id_,score][end.split('_')[-1]]) for id_ in ids])
                    return abs(x) if end.startswith('absolute') else x
                for comp in scores:
                    if comp=='core':continue
                    delta=v(comp)-v('core')
                    if r=='original' and comp=='full' and end in ('fib','pemt'):
                        indices=boot_original(n,h,end)
                    else:
                        indices=np.random.default_rng(20261212).choice(n,(10000,n))
                    lo,hi=np.quantile(np.median(delta[indices],axis=1),[.025,.975])
                    res.append([h,r,end,comp,n,int(sum(delta>0)),np.median(v(comp)),np.median(v('core')),np.median(delta),lo,hi])
    with open(dest,'w',encoding='utf-8',newline='') as stream:
        w=csv.writer(stream)
        w.writerow('HPV reference endpoint comparator n comparator_higher median_comparator median_core paired_comparator_minus_core low high'.split())
        w.writerows(res)
    return res
if __name__=='__main__':
    for row in make(ROOT/'spatial_coefficients.csv',Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'recomputed_spatial_summary.csv'):
        if row[1]=='original' and row[3]=='full' and row[2] in ('fib','pemt'):
            print(*row[:5],*(f"{x:.4f}" for x in row[-3:]))
