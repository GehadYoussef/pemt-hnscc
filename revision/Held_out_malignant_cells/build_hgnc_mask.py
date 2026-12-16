"""Rebuild the distributed exclusion mask from the HGNC complete set.
Usage: python build_hgnc_mask.py PATH_TO_hgnc_complete_set.txt
Source: https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt
The distributed mask fixes the mapping used in this analysis.
"""
import sys
from pathlib import Path
F = Path(__file__).resolve().parent
import pandas as pd, collections
h=pd.read_csv(Path(sys.argv[1]),sep='\t',dtype=str).fillna('')
a={};old=collections.defaultdict(set);syn=collections.defaultdict(set)
for row in h.itertuples():
 a[row.symbol]=row.hgnc_id
 for k in row.prev_symbol.split('|'):
    if k:old[k].add(row.hgnc_id)
 for k in row.alias_symbol.split('|'):
    if k:syn[k].add(row.hgnc_id)
def resolve(sym):return {a[sym]} if sym in a else old.get(sym) or syn.get(sym) or set()
t=pd.read_csv(F/'reference_sets.tsv',sep='\t').set_index('set').genes.map(lambda s:s.split(', '))
cen=pd.read_csv(F/'basal_centroids.tsv',sep='\t',index_col=0).index
sources={'puram':t.canonical_pEMT,'reference':t.ref_pEMT,'centroid':list(cen)}
sets={k:set().union(*(resolve(g) for g in gs)) for k,gs in sources.items()}
xx=[]
for g in sorted(set(a)|set(old)|set(syn)|set(sum(sources.values(),[]))):
 ids=resolve(g)
 flags=[(g in sources[k]) or bool(ids&sets[k]) for k in sources]
 if any(flags):xx.append([g,','.join(sorted(ids)),*flags])
cross=pd.DataFrame(xx,columns=['symbol','HGNC_ID','puram','reference','centroid'])
cross.to_csv(F/'hgnc_overlap_mask.tsv',index=False,sep='\t')
print(cross[cross.symbol.isin(t.ref_pEMT)&(cross.puram|cross.centroid)].to_string(index=False))
print('centroid unmapped',sum(not resolve(g) for g in cen),'core IDs',len(set().union(*(resolve(g) for g in t.malignant_core))))

