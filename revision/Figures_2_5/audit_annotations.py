"""Reconcile the GSE103322 lineage totals used for partitioning and scoring.
Run with the analysis directory as the sole argument. Prints aggregate counts.
"""
from collections import Counter
from pathlib import Path
import csv
import sys

root = Path(sys.argv[1])
def read(path):
    with (root/path).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))

meta = read('data/raw/single_cell/HNSC_GSE103322/CellMetainfo_table.tsv')
prob = read('results/sc_classifier_validation/per_cell_probabilities_HNSC_GSE103322.tsv')
labels = {r['']:r['standard_cell_type'] for r in prob}
assert len(meta)==len(set(r['Cell'] for r in meta))==5902
assert len(labels)==len(prob)==3949
assert set(labels).issubset({r['Cell'] for r in meta})

major = Counter(r['Celltype (major-lineage)'] for r in meta)
assert major['Malignant']==2488 and major['Fibroblasts']+major['Myofibroblasts']==1454
print('Partition, major-lineage labels',major)
print('Classifier, input labels',Counter(labels.values()))
print('Classifier, predicted classes',Counter(r['predicted_class'] for r in prob))
changed = Counter()
for r in meta:
    m = r['Celltype (major-lineage)']
    expected = ('malignant' if m=='Malignant' else 'fibroblast_stromal'
                if m in {'Fibroblasts','Myofibroblasts'} else 'excluded')
    used = labels.get(r['Cell'],'excluded')
    if expected!=used:
        changed[m,r['Celltype (original)'],used]+=1
assert sum(changed.values())==15
print('Differences (major lineage, original annotation, classifier input status)')
for k,v in sorted(changed.items()):
    print(*k,v,sep='\t')
