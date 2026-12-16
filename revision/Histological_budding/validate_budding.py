"""Pathology-defined budding validation. See README.txt for input paths and sources."""
import argparse, csv, gzip, hashlib, io, json, re, tarfile
from pathlib import Path
import numpy as np
import pandas as pd
from pypdf import PdfReader
from scipy.stats import binomtest, rankdata, spearmanr, wilcoxon

SEED = 20261212
def read_geomx(root):
    with gzip.open(next(root.glob('*GPL21697_series_matrix*')), 'rt', encoding='utf8') as stream:
        meta={r[0]:r[1:] for r in csv.reader(stream,delimiter='\t') if r and r[0] in ['!Sample_title','!Sample_geo_accession']}
    titles=dict(zip(meta['!Sample_geo_accession'],meta['!Sample_title']))
    with gzip.open(next(root.glob('*.pkc.gz')),'rt',encoding='utf-8-sig') as stream:
        probes=json.load(stream)['Targets']
    endogenous={p['Probes'][0]['RTS_ID']:p['DisplayName'] for p in probes if p['CodeClass'].startswith('Endogenous')}
    assert all(len(p['Probes'])==1 for p in probes if p['CodeClass'].startswith('Endogenous'))
    neg=[q['RTS_ID'] for p in probes if p['CodeClass'].startswith('Negative') for q in p['Probes']]
    data={}; rows=[]
    with tarfile.open(root/'GSE300414_RAW.tar') as archive:
        for member in archive:
            gsm=member.name.split('_')[0]
            d=gzip.decompress(archive.extractfile(member).read()).decode('utf-8-sig')
            seq=dict(line.split(',',1) for line in d.split('<NGS_Processing_Attributes>')[1].split('</NGS_Processing_Attributes>')[0].strip().splitlines())
            counts=dict((g,int(n)) for g,n in re.findall(r'^(RTS\d+),(\d+)\s*$',d,re.M))
            if gsm not in titles:
                assert sum(counts.values())<=1000
                continue
            case,roi,comp,region=titles[gsm].split('.')
            patient=case+('_nonbudding' if region=='non_budding' else '_budding')
            raw,stitched,aligned=[int(seq[k]) for k in ['Raw','Stitched','Aligned']]
            ng=np.array([counts.get(g,0) for g in neg]);logs=np.log(np.maximum(1,ng))
            loq=max(2,np.exp(logs.mean()+2*logs.std(ddof=1)))
            saturation=1-sum(counts.values())/max(1,aligned)
            rows.append([gsm,patient,roi,comp,region,raw,stitched/raw,aligned/raw,saturation,loq])
            data[gsm]=np.array([counts.get(g,0) for g in endogenous],dtype='int32')
    qc=pd.DataFrame(rows,columns=['GSM','patient','ROI','compartment','region','raw','stitched_fraction','aligned_fraction','saturation','LOQ']).set_index('GSM')
    assert len(qc)==len(titles) and qc.index.is_unique
    counts=pd.DataFrame.from_dict(data,orient='index',columns=endogenous.values())
    assert counts.columns.is_unique and counts.index.equals(qc.index)
    detected=counts.gt(qc.LOQ,axis=0)
    qc['fraction_detected']=detected.mean(axis=1)
    technical=(qc.raw>=40000)&(qc.stitched_fraction>=.8)&(qc.aligned_fraction>=.7)&(qc.saturation>=.5)
    qc['technical_pass']=technical
    qc['keep']=technical&(qc.fraction_detected>=.05)
    keep=qc['keep']
    genes=detected.loc[keep].mean()>=.10
    return counts,qc,genes

def zmean(x,genes):
    z=x[genes];return ((z-z.mean())/z.std(ddof=0)).mean(axis=1)
def basal_score(x,cen):
    genes=cen.index.intersection(x.columns);centered=x[genes]-x[genes].median()
    return centered.corrwith(cen[genes],axis=1),len(genes)

def geo_profiles(counts,qc,retained,sets,centroid,norm):
    rows=qc[qc['keep'] & qc.compartment.eq('Tumor')]
    denomcounts=counts.loc[rows.index,retained.index[retained]]
    factor=denomcounts.quantile(.75,axis=1) if norm=='Q3' else counts.loc[rows.index].sum(axis=1)
    assert factor.min()>0
    normalized=counts.loc[rows.index].div(factor,axis=0)*factor.median()
    profiles=np.log2(1+normalized.groupby([rows.patient,rows.region]).mean())
    scores=pd.DataFrame(index=profiles.index)
    for name,gs in sets.items():
        use=[g for g in gs if g in profiles.columns and (retained.get(g,False) or name=='core')]
        if name=='core':assert len(use)==12
        scores[name]=zmean(profiles,use)
    scores['Basal'],ncent=basal_score(profiles.loc[:,retained],centroid)
    scores['mean_detection']=rows.groupby(['patient','region']).fraction_detected.mean()
    scores['segments']=rows.groupby(['patient','region']).size()
    return scores,ncent

def bootstrap_median(x):
    rng=np.random.default_rng(SEED)
    return np.quantile(np.median(rng.choice(x,(10000,len(x))),axis=1),[.025,.975])

def association(df,a,b,c=None):
    x=df[[a,b]+([c] if c else [])].dropna().to_numpy()
    def rho(v):
        ranks=rankdata(v,axis=0)
        if c:
            design=np.column_stack([np.ones(len(v)),ranks[:,2]])
            ranks=ranks[:,:2]-design@np.linalg.lstsq(design,ranks[:,:2],rcond=None)[0]
        return np.corrcoef(ranks[:,0],ranks[:,1])[0,1]
    r=rho(x)
    rng=np.random.default_rng(SEED)
    ci=np.quantile([rho(x[rng.integers(len(x),size=len(x))]) for _ in range(10000)],[.025,.975])
    return [a,b,c or '',len(x),r,*ci]

def main():
    ap=argparse.ArgumentParser()
    for key in ['geo','supplement','tcga_scores','tcga_expression','inputs','output']:ap.add_argument('--'+key,type=Path,required=True)
    a=ap.parse_args()
    sets_raw=pd.read_csv(a.inputs/'reference_sets.tsv',sep='\t').set_index('set').genes.map(lambda s:s.split(', '))
    sets={'core':sets_raw.malignant_core,'canonical':sets_raw.canonical_pEMT,'stromal':sets_raw.stromal_core}
    cen=pd.read_csv(a.inputs/'basal_centroids.tsv',sep='\t',index_col=0).Basal
    counts,qc,genes=read_geomx(a.geo)
    scores,ncent=geo_profiles(counts,qc,genes,sets,cen,'Q3')
    alt,_=geo_profiles(counts,qc,genes,sets,cen,'library')
    # Technical-QC sensitivity: retain technically acceptable segments before the 5% detection cutoff.
    technical_qc=qc.copy()
    technical_qc['keep']=technical_qc.technical_pass
    relaxed,_=geo_profiles(counts,technical_qc,genes,sets,cen,'Q3')
    relaxed_diff=(relaxed.xs('buds',level=1).core-relaxed.xs('budding',level=1).core).dropna()
    paired=scores.xs('buds',level=1).join(scores.xs('budding',level=1),how='inner',lsuffix='_bud',rsuffix='_bulk')
    assert paired.index.is_unique and all(paired.index.str.endswith('_budding'))
    a_pair=alt.xs('buds',level=1).core-alt.xs('budding',level=1).core
    paired['library_core_diff']=a_pair
    for k in ['core','Basal','canonical','stromal','mean_detection']:
        paired[k+'_diff']=paired[k+'_bud']-paired[k+'_bulk']
    res=[]
    for k in ['core','Basal','canonical','stromal','library_core','mean_detection']:
        x=paired[k+'_diff'].dropna().to_numpy();lo,hi=bootstrap_median(x)
        res.append([k,len(x),int((x>0).sum()),int((x==0).sum()),np.median(x),lo,hi,wilcoxon(x,alternative='two-sided').pvalue,binomtest(int((x>0).sum()),int((x!=0).sum())).pvalue])
    x=relaxed_diff.to_numpy();lo,hi=bootstrap_median(x)
    res.append(['technical_QC_only',len(x),int((x>0).sum()),int((x==0).sum()),np.median(x),lo,hi,wilcoxon(x).pvalue,binomtest(int((x>0).sum()),int((x!=0).sum())).pvalue])
    effects=pd.DataFrame(res,columns=['score','n','positive','ties','median_difference','CI_low','CI_high','wilcoxon_p','sign_p'])
    # In a within-pair model the intercept is the estimated difference at zero covariate difference.
    adj=[]
    for c in ['Basal_diff','mean_detection_diff']:
        x=paired[[c,'core_diff']].dropna().to_numpy()
        def intercept(v):return np.linalg.lstsq(np.column_stack([np.ones(len(v)),v[:,0]]),v[:,1],rcond=None)[0][0]
        rng=np.random.default_rng(SEED);lo,hi=np.quantile([intercept(x[rng.integers(len(x),size=len(x))]) for _ in range(10000)],[.025,.975])
        adj.append([c,len(x),intercept(x),lo,hi])
    labs=[]
    pdf=PdfReader(a.supplement)
    for page in pdf.pages[2:4]:
        labs+=re.findall(r'(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})\s+(\d+)',page.extract_text())
    hist=pd.DataFrame(labs,columns=['patient','buds']).set_index('patient');hist.buds=hist.buds.astype(int)
    assert len(hist)==292 and hist.index.is_unique
    tc=pd.read_csv(a.tcga_scores,sep='\t',index_col=0);tc=tc[['malignant_arm_core','stromal_arm_core']].rename(columns={'malignant_arm_core':'core','stromal_arm_core':'stromal'})
    expr=pd.read_csv(a.tcga_expression,sep='\t',index_col=0)
    expr=expr[tc.index].T
    tc['Basal'],_=basal_score(expr,cen)
    tc['canonical']=zmean(expr,[g for g in sets['canonical'] if g in expr.columns])
    assert np.allclose(tc.core,zmean(expr,sets['core']),atol=.005)
    tc.index=tc.index.str[:12];assert tc.index.is_unique
    tc=hist.join(tc);complete=tc.dropna()
    results=[association(complete,k,'buds') for k in ['core','Basal','canonical','stromal']]
    results.append(association(complete,'core','buds','Basal'))
    results=pd.DataFrame(results,columns=['score','endpoint','adjustment','n','rho','CI_low','CI_high'])
    coverage=pd.DataFrame([{'gene':g,'assayed':g in counts,'passed_global_LOQ_filter':genes.get(g,False),'fraction_tumour_segments_above_LOQ':counts.loc[qc['keep']&qc.compartment.eq('Tumor'),g].gt(qc.loc[qc['keep']&qc.compartment.eq('Tumor'),'LOQ']).mean()} for g in sets['core']])
    report=pd.DataFrame([['total_tissue_segments',len(qc)],['technical_pass',int(qc.technical_pass.sum())],['post_QC_segments',int(qc['keep'].sum())],['post_QC_genes',int(genes.sum())],['retained_Basal_genes',ncent],['tcga_pathology_records',len(hist)],['TCGA_matched',len(complete)]],columns=['metric','value'])
    tables={'QC_summary':report,'Core_coverage':coverage,'Paired_effects':effects,'Paired_patients':paired.reset_index(),'Sensitivity_regression':pd.DataFrame(adj,columns=['covariate','n','adjusted_mean_difference','CI_low','CI_high']),'TCGA_correlations':results,'TCGA_pathology':tc.reset_index(),'Technical_QC_sensitivity':relaxed_diff.rename('core_diff').reset_index(),'Tumour_profiles':scores.reset_index(),'Segment_audit':qc.reset_index()}
    with pd.ExcelWriter(a.output,engine='openpyxl') as writer:
        for n,df in tables.items():
            df.to_excel(writer,sheet_name=n,index=False);ws=writer.sheets[n];ws.freeze_panes='B2';ws.auto_filter.ref=ws.dimensions
            for cells in ws.columns:ws.column_dimensions[cells[0].column_letter].width=min(43,max(13,max(len(str(cell.value)) for cell in cells[:25])+2))
    print(report.to_string(index=False));print(effects.round(4).to_string(index=False));print(results.round(4).to_string(index=False));print(adj);print(coverage.to_string(index=False))
if __name__=='__main__':main()

