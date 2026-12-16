"""Held-out pEMT test. Run with Python, numpy, pandas, scipy, h5py and openpyxl.
Place the supplied reference_sets.tsv and basal_centroids.tsv beside this script.
Inputs: QC-filtered TISCH2 malignant/fibroblast H5AD files from the study's
single-cell pipeline, plus the two gzipped GSE181919 text files from GEO.
See Analysis_plan.txt for patient eligibility and endpoint definitions.
"""
import argparse
import gzip
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import binomtest, rankdata

SEED = 20261212
TEST = ['GSE172577', 'GSE181919', 'GSE150430', 'GSE162025']

def h5column(group):
    if isinstance(group, h5py.Group):
        codes = group['codes'][:]
        if np.min(codes) < 0:
            raise ValueError('Missing cell metadata')
        return group['categories'].asstr()[:][codes]
    return group.asstr()[:]

def tisch(cellroot, accession):
    files = list(cellroot.glob(f'*{accession}*/*malignant_fibroblast.h5ad'))
    if len(files) != 1:
        raise ValueError(f'Expected one H5AD for {accession}: {files}')
    with h5py.File(files[0]) as f:
        x = f['X']
        mat = sparse.csr_matrix((x['data'][:], x['indices'][:], x['indptr'][:]),shape=tuple(x.attrs['shape']))
        mat.eliminate_zeros()
        genes = pd.Index(h5column(f['var/_index']))
        patients = h5column(f['obs/Patient'])
        celltype = h5column(f['obs/standard_cell_type'])
    assert genes.is_unique and np.isfinite(mat.data).all() and (mat.data >= 0).all()
    return mat, genes, patients, celltype

def choi(directory):
    meta = pd.read_csv(directory/'GSE181919_Barcode_metadata.txt.gz',sep='\t',index_col=0)
    with gzip.open(directory/'GSE181919_UMI_counts.txt.gz','rb') as stream:
        cells = [s.decode().replace('.','-') for s in stream.readline().strip().split(b'\t')]
        meta = meta.loc[cells]
        take = np.flatnonzero(meta['tissue.type'].eq('CA') & meta['cell.type'].eq('Malignant.cells'))
        genes, rows = [], []
        for line in stream:
            gene, values = line.split(b'\t',1)
            raw = np.fromstring(values,dtype=np.int32,sep='\t')
            if len(raw) != len(cells): raise ValueError('Count columns do not align with cells')
            genes.append(gene.decode())
            rows.append(raw[take])
    mat = sparse.csr_matrix(np.stack(rows,axis=1),dtype=np.float32)
    genes = pd.Index(genes)
    assert genes.is_unique
    totals = np.asarray(mat.sum(axis=1)).ravel()
    assert (totals > 0).all()
    mat = mat.multiply((10000/totals)[:,None]).tocsr()
    mat.data = np.log1p(mat.data)
    return mat, genes, meta['patient.id'].to_numpy()[take]

def mean_vector(x):
    return np.asarray(x.mean(axis=0)).ravel()

def build_controls(discovery, shared, core, exclude):
    mat, genes, _, types = discovery
    m, f = mat[types=='malignant'], mat[types=='fibroblast_stromal']
    logmean = mean_vector(m)
    detect = m.getnnz(axis=0)/m.shape[0]
    m.data = np.expm1(m.data); f.data = np.expm1(f.data)
    mm, fm = mean_vector(m), mean_vector(f)
    df = pd.DataFrame({'logmean':logmean,'detected':detect,'malignant_mean_CP10K':mm,'fibroblast_mean_CP10K':fm},index=genes)
    eligible = df.loc[genes.isin(shared-exclude) & (mm >= 2*fm) & (detect >= .05)]
    cols = ['logmean','detected']
    sd = eligible[cols].std(ddof=0)
    pools = {}
    for g in core:
        distance = ((eligible[cols]-df.loc[g,cols])/sd).pow(2).sum(axis=1)
        pools[g] = distance.sort_values(kind='stable').index[:30].tolist()
    rng = np.random.default_rng(SEED); panels, seen = [], set()
    while len(panels) < 1000:
        selected = []
        for g in core:
            selected.append(str(rng.choice([s for s in pools[g] if s not in selected])))
        key = tuple(sorted(selected))
        if key not in seen:
            seen.add(key); panels.append(selected)
    balance = []
    for col in cols:
        target = df.loc[core,col].mean()
        matched = np.mean(df.loc[np.ravel(panels),col])
        balance.append([col,target,matched,(matched-target)/sd[col]])
    return panels, pd.DataFrame(balance,columns=['variable','core_mean','control_mean','difference_in_candidate_SD']),len(eligible)

def residualise(ranks, design):
    return ranks-design @ np.linalg.lstsq(design,ranks,rcond=None)[0]

def unit_columns(x):
    norms = np.linalg.norm(x,axis=0)
    if np.any(norms < 1e-8):raise ValueError('Constant patient score or rank residual')
    return x/norms

def analyse(dataset, values, core, ref, centroid, panels, variation):
    x, genes, patients = values
    needed = sorted(set(core+ref+list(np.ravel(panels))))
    expr = x[:,genes.get_indexer(needed)].toarray().astype(np.float64)
    sd = expr.std(axis=0)
    variation.extend([dict(cohort=dataset,gene=g,constant=bool(v==0)) for g,v in zip(needed,sd)])
    z = (expr-expr.mean(axis=0))/np.where(sd>0,sd,1)
    lookup = {g:i for i,g in enumerate(needed)}
    def score(gs):return z[:,[lookup[g] for g in gs]].mean(axis=1)
    bgenes = centroid.index.intersection(genes)
    bx = x[:,genes.get_indexer(bgenes)].toarray().astype(np.float64)
    bx -= np.median(bx,axis=0); bx -= bx.mean(axis=1)[:,None]
    bc = centroid.loc[bgenes].to_numpy(); bc = bc-bc.mean()
    basal = (bx@bc)/(np.linalg.norm(bx,axis=1)*np.linalg.norm(bc))
    complexity = x.getnnz(axis=1)
    panelweights = sparse.csr_matrix((np.ones(len(panels)*len(core))/len(core),
        ([lookup[g] for p in panels for g in p], np.repeat(np.arange(len(panels)),len(core)))),shape=(len(needed),len(panels)))
    control = (panelweights.T@z.T).T
    target, actual = score(ref), score(core)
    results, nulls, exclusions = [], [], []
    for patient in sorted(set(patients)):
        take = patients==patient; n = int(take.sum())
        if n < 50:
            exclusions.append([dataset,patient,n,'fewer than 50 malignant cells']);continue
        assert np.isfinite(basal[take]).all()
        d = np.column_stack([np.ones(n),rankdata(complexity[take])])
        b = rankdata(basal[take]); y = rankdata(target[take]); c = rankdata(actual[take])
        reduced = unit_columns(residualise(np.column_stack([y,c,b]),d))
        full = np.column_stack([d,b])
        resid = unit_columns(residualise(np.column_stack([y,c]),full))
        r = float(resid[:,0]@resid[:,1])
        null = unit_columns(residualise(rankdata(control[take],axis=0),full)).T@resid[:,0]
        results.append([dataset,patient,n,len(bgenes),reduced[:,0]@reduced[:,1],reduced[:,0]@reduced[:,2],r,np.median(null),r-np.median(null)])
        nulls.append(null)
    patients_table = pd.DataFrame(results,columns=['cohort','patient','malignant_cells','basal_genes','core_rho_depth_adjusted','Basal_rho_depth_adjusted','core_partial_rho','median_control_partial_rho','core_minus_median_control'])
    return patients_table,np.array(nulls),exclusions

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for opt in ['cells','choi','out']:parser.add_argument('--'+opt,type=Path,required=True)
    args = parser.parse_args();args.out.mkdir(exist_ok=True,parents=True)
    here=Path(__file__).resolve().parent
    stored=pd.read_csv(here/'reference_sets.tsv',sep='\t').set_index('set')['genes'].map(lambda v:v.split(', '))
    core=stored['malignant_core'];canonical=set(stored['canonical_pEMT'])
    centroid=pd.read_csv(here/'basal_centroids.tsv',sep='\t',index_col=0)['Basal']
    discovery=tisch(args.cells,'GSE103322')
    data={}
    for ds in TEST:
        if ds=='GSE181919':data[ds]=choi(args.choi)
        else:
            x,genes,p,t=tisch(args.cells,ds);mask=t=='malignant'
            data[ds]=(x[mask],genes,p[mask])
    shared=set(discovery[1]).intersection(*(v[1] for v in data.values()))
    assert set(core)<=shared and len(core)==12
    mask=pd.read_csv(here/'hgnc_overlap_mask.tsv',sep='\t').set_index('symbol')
    blocked_reference=set(mask.index[mask.puram|mask.centroid])
    blocked_controls=set(mask.index[mask.puram|mask.reference])
    ref=[g for g in stored['ref_pEMT'] if g in shared and g not in blocked_reference]
    assert len(ref)>=8
    panels,balance,eligible=build_controls(discovery,shared,core,blocked_controls)
    allrows,allnulls,summary,excluded,variation=[],[],[],[],[]
    for ds in TEST:
        p,null,exc=analyse(ds,data[ds],core,ref,centroid,panels,variation);excluded+=exc
        a=p.core_partial_rho.to_numpy();delta=p.core_minus_median_control.to_numpy()
        med=float(np.median(a));panel_medians=np.median(null,axis=0)
        rng=np.random.default_rng(SEED)
        boot=rng.integers(0,len(p),size=(10000,len(p)))
        ci=np.quantile(np.median(a[boot],axis=1),[.025,.975])
        dci=np.quantile(np.median(delta[boot],axis=1),[.025,.975])
        summary.append(dict(cohort=ds,patients=len(p),cells=int(p.malignant_cells.sum()),
            depth_adjusted_core=p.core_rho_depth_adjusted.median(),depth_adjusted_Basal=p.Basal_rho_depth_adjusted.median(),
            partial_core=med,lo=ci[0],hi=ci[1],positive=int((a>0).sum()),sign_p=binomtest(int((a>0).sum()),int((a!=0).sum())).pvalue,
            median_null=np.median(panel_medians),null_025=np.quantile(panel_medians,.025),null_975=np.quantile(panel_medians,.975),
            upper_tail=(1+sum(panel_medians>=med))/(1+len(panel_medians)),paired_difference=np.median(delta),delta_lo=dci[0],delta_hi=dci[1]))
        allrows.append(p); allnulls.append(pd.DataFrame(null.T,columns=[ds+'_'+str(k) for k in p.patient]))
    result=pd.DataFrame(summary)
    config=pd.DataFrame([('fixed_core',', '.join(core)),('retained_reference',', '.join(ref)),('excluded_Puram_overlap_including_previous_symbols',', '.join(g for g in stored['ref_pEMT'] if mask.loc[g,'puram'])),('excluded_centroid_overlap',', '.join(g for g in stored['ref_pEMT'] if g in centroid.index)),('reference_absent_from_common_gene_universe',', '.join(g for g in stored['ref_pEMT'] if g not in shared)),('eligible_control_genes',str(eligible)),('seed',str(SEED))],columns=['quantity','value'])
    with pd.ExcelWriter(args.out/'Supplementary_Data_58.xlsx',engine='openpyxl') as writer:
        for name,frame in [('Summary',result),('Patients',pd.concat(allrows)),('Matching_balance',balance),('Gene_definitions',config),('Matched_panels',pd.DataFrame(panels,columns=core)),('Null_patient_correlations',pd.concat(allnulls,axis=1)),('Excluded_patients',pd.DataFrame(excluded,columns=['cohort','patient','n','reason'])),('Gene_variation',pd.DataFrame(variation))]:
            frame.to_excel(writer,sheet_name=name,index=False)
    print(config.to_string(index=False));print(balance.to_string(index=False));print(result.round(4).to_string(index=False))
if __name__=='__main__':main()

