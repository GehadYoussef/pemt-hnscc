"""Build data for redraw25.R, using the analysis directory as the first argument.
Python 3.9+, standard library only. No tumour identifiers are exported.
Source logic: src/12_figures_and_tables/03_figure1_study_overview.py (Fig. 2)
and src/04_tcga_projection/10_independent_validation.py (Fig. 5).
"""
from pathlib import Path
import csv, statistics as st, sys
here=Path(__file__).resolve().parent
root=Path(sys.argv[1])
res=root/'results'
model=res/'multinomial_classifier'
tcga=res/'tcga_projection'

def table(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,delimiter=',' if path.suffix=='.csv' else '\t'))

def write(name,header,rows):
    with (here/(name+'.tsv')).open('w',encoding='utf8',newline='') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(header.split())
        writer.writerows(rows)

registry=table(root/'config/dataset_registry.tsv')
cells=table(res/'tables/tsv/S2b_sc_summary_by_cell_type.tsv')
counts=[]
for r in registry:
    ds=r['dataset_id']
    ns=[sum(int(t['n']) for t in cells if t['level']=='cell' and
            t['dataset_id']==ds and t['standard_cell_type']==cl) for cl in ['malignant','fibroblast_stromal']]
    counts.append([ds,'training' if r['use_for_training']=='yes' else r['role'].replace('_',' '),*ns])
# Tumour-tissue cell counts for GSE181919 (Choi et al.) entered directly.
counts.append(['GSE181919','partition replication',5113,1981])
write('F2b','dataset role malignant stromal',counts)
pb=table(root/'data/processed/pseudo_bulk/pseudobulk_metadata.tsv')
assert len(pb)==989
classes=['pEMT_high','epithelial_like','fibroblast_stromal_like']
write('F2c','dataset '+' '.join(classes),[[ds,*[sum(t['source_dataset']==ds and t['label']==cl for t in pb)
    for cl in classes]] for ds in sorted(set(t['source_dataset'] for t in pb))])
bench=[]
for setting in ('','_deployment'):
    rows=table(model/('classifier_benchmark_folds'+setting+'.tsv'))
    assert len(rows)==10
    bench.extend([setting or 'training',r['model'],r['fold'],r['held_out_dataset'],r['accuracy'],r['auroc_pEMT_high']] for r in rows)
write('F2d','setting model fold dataset accuracy auroc',bench)
coefs=table(model/'classifier_coefficients.tsv')
tops=[]
for cl in classes:
    n=sum(float(t[cl])!=0 for t in coefs)
    tops.extend([cl,n,t[''],t[cl]] for t in sorted(coefs,key=lambda t:-float(t[cl]))[:15])
write('F2efg','class nonzero gene coef',tops)
corr=table(tcga/'independent_validation_correlations.tsv')
genes=table(tcga/'independent_validation_gene_level.tsv')
write('F5a','gene class rho',[[r['gene'],r['gene_class'],r['spearman_rho_vs_pEMT_specificity']] for r in genes])
write('F5bc','cohort programme score rho',[[r['cohort'],r['published_signature'],r['score'],r['spearman_rho']] for r in corr])
# Fig. 5d. Recreate the published nine-gene score in all primaries, then
# standardise all four scores within the subtype-matched subset, as upstream.
def zscore(values):
    mu,sd=st.mean(values),st.stdev(values)
    return [(v-mu)/(sd or 1) for v in values]

refs=root/'data/references'
genes=(refs/'zhou2025_cetuximab_predictive_9genes.txt').read_text().split()
scores={r['']:r for r in table(tcga/'emt_score_panel_scores.tsv')}
path=root/'data/processed/tcga_hnsc/tcga_star_tpm_log2_for_projection.tsv'
with path.open(encoding='utf-8-sig') as f:
    hdr=f.readline().rstrip().split('\t')
    idx=[hdr.index(k) for k in scores]
    vectors={}
    for line in f:
        gene=line.split('\t',1)[0]
        if gene in genes:
            row=line.split('\t')
            vectors[gene]=zscore([float(row[i]) for i in idx])
assert len(idx)==520 and len(vectors)==9
for r,vals in zip(scores.values(),zip(*vectors.values())):
    r['zhou2025_predictive']=st.mean(vals)
types=['Basal','Classical','Atypical','Mesenchymal']
subtypes={t['sample_barcode']:t['RNA_subtype'] for t in table(refs/'TCGA_HNSC_4class_expression_subtype.csv')}
groups={k:subtypes.get(k[:12]+'-01') for k in scores}
groups={k:v for k,v in groups.items() if v in types}
assert [list(groups.values()).count(t) for t in types]==[87,49,68,75]
boxes=[]
for s in ['pEMT_specificity','zhou2025_predictive','puram_pemt','hallmark_EMT']:
    z=dict(zip(groups,zscore([float(scores[k][s]) for k in groups])))
    for group in types:
        v=sorted(z[k] for k in groups if groups[k]==group)
        q1,med,q3=st.quantiles(v,n=4,method='inclusive')
        iqr=q3-q1
        whisk=[x for x in v if q1-1.5*iqr<=x<=q3+1.5*iqr]
        boxes.append([s,group,len(v),min(whisk),q1,med,q3,max(whisk)])
write('F5d','score subtype n lower q1 median q3 upper',boxes)
print('Derived all panels, 279 subtype matches.')
