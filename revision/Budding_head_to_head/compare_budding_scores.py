"""Compare the fixed 12-gene core and published budding signature in Figure 7.
Software dependencies and CLI paths are described in README.txt.
"""
import argparse, importlib.util
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest, rankdata, wilcoxon

SEED=20261212
NBOOT=10000

def summarize_pairs(pair, norm):
    d=pair[['core_diff','TBS_diff']].to_numpy()
    rng=np.random.default_rng(SEED)
    ix=rng.integers(len(d),size=(NBOOT,len(d)))
    result=[]
    for j,name in enumerate(['core','TBS']):
        x=d[:,j];cis=np.quantile(np.median(x[ix],axis=1),[.025,.975])
        result.append([norm,name,'native median bud minus bulk',len(x),np.median(x),*cis,wilcoxon(x).pvalue])
        proportion_ci=binomtest(int((x>0).sum()),len(x)).proportion_ci(method='exact')
        result.append([norm,name,'fraction higher in buds',len(x),np.mean(x>0),proportion_ci.low,proportion_ci.high,np.nan])
    flag=(d>0).astype(int)
    delta=flag[:,1]-flag[:,0]
    disagree=int((delta!=0).sum())
    p=binomtest(int((delta>0).sum()),disagree).pvalue if disagree else 1
    result.append([norm,'TBS minus core','difference in fractions',len(d),delta.mean(),*np.quantile(delta[ix].mean(axis=1),[.025,.975]),p])
    return result

def profile_scores(counts,qc,genes,core,tbs,ref,norm):
    ids=qc.index[qc['keep']]
    tumor=qc.loc[ids,'compartment'].eq('Tumor')
    factor=counts.loc[ids,genes[genes].index].quantile(.75,axis=1) if norm=='Q3' else counts.loc[ids].sum(axis=1)
    x=counts.loc[ids,sorted(set(core+tbs))].div(factor,axis=0)*factor[tumor].median()
    m=qc.loc[ids]
    a=x[tumor].groupby([m.loc[tumor.index[tumor],'patient'],m.loc[tumor.index[tumor],'region']]).mean()
    assert (a.loc[a.index.get_level_values(0).isin(ref.index),tbs]>0).all().all()
    profiles=np.log2(1+a)
    core_mu=profiles[core].mean();core_sd=profiles[core].std(ddof=0)
    score=pd.DataFrame({'core':((profiles[core]-core_mu)/core_sd).mean(axis=1),
                        'TBS':np.log2(a[tbs].where(a[tbs]>0)).mean(axis=1,skipna=False),
                        'TBS_log1p':profiles[tbs].mean(axis=1)})
    pair=score.xs('buds',level=1).join(score.xs('budding',level=1),how='inner',lsuffix='_bud',rsuffix='_bulk')
    for name in score.columns:pair[name+'_diff']=pair[name+'_bud']-pair[name+'_bulk']
    assert pair.index.is_unique and set(pair.index)==set(ref.index)
    check=ref['core_diff' if norm=='Q3' else 'library_core_diff'].reindex(pair.index)
    assert np.allclose(pair.core_diff,check)
    # Match tumour and adjacent stroma from the identical sampled ROI, then pool
    # regional replicates within each patient and region before scoring.
    use=m[m.patient.isin(pair.index)&m.region.isin(['buds','budding'])&m.compartment.isin(['Tumor','Stroma'])]
    roi=['patient','region','ROI']
    good=use.groupby(roi).compartment.transform('nunique').eq(2)
    use=use[good]
    assert not use.duplicated(roi+['compartment']).any()
    cm=x.loc[use.index].groupby([use[k] for k in ['patient','region','compartment']]).mean()
    # Some stromal profiles have zeros. Use a one-count offset for this secondary contrast.
    cs=pd.DataFrame({'core':((np.log2(cm[core]+1)-core_mu)/core_sd).mean(axis=1),'TBS_log1p':np.log2(1+cm[tbs]).mean(axis=1)})
    cf=cs.xs('Tumor',level=2)-cs.xs('Stroma',level=2)
    # Only patients with BOTH region types enter the equal-weight summary.
    n=cf.groupby(level=0).size()
    cf=cf[cf.index.get_level_values(0).isin(n[n==2].index)]
    return pair,cf

def tcstats(raw):
    # Columns core, TBS, bud count, Basal.
    r=rankdata(raw,axis=0);cor=np.corrcoef(r.T)
    def partial(j,controls):
        z=np.column_stack([np.ones(len(r)),r[:,controls]])
        v=r[:,[j,2]]
        v=v-z@np.linalg.lstsq(z,v,rcond=None)[0]
        return np.corrcoef(v.T)[0,1]
    case=raw[:,2]>0
    def auc(j):
        ranks=r[:,j];n=case.sum()
        return (ranks[case].sum()-n*(n+1)/2)/(n*(len(r)-n))
    return np.array([cor[0,2],cor[1,2],cor[1,2]-cor[0,2],cor[0,1],partial(0,[1]),partial(1,[0]),partial(0,[1,3]),partial(1,[0,3]),auc(0),auc(1),auc(1)-auc(0)])

def main():
    ap=argparse.ArgumentParser()
    for k in ['geo','geomx_code','pathology_workbook','reference_sets','tbs_list','tcga_expression','output']:
        ap.add_argument('--'+k,required=True,type=Path)
    a=ap.parse_args()
    spec=importlib.util.spec_from_file_location('geomx',a.geomx_code)
    prior=importlib.util.module_from_spec(spec);spec.loader.exec_module(prior)
    tbs=a.tbs_list.read_text(encoding='utf-8-sig').split()
    core=pd.read_csv(a.reference_sets,sep='\t').set_index('set').loc['malignant_core','genes'].split(', ')
    assert len(set(core))==12 and len(set(tbs))==28
    counts,qc,genes=prior.read_geomx(a.geo)
    ref=pd.read_excel(a.pathology_workbook,sheet_name='Paired_patients').set_index('patient')
    res=[];pairs={};comp=None
    for norm in ['Q3','library']:
        pairs[norm],cm=profile_scores(counts,qc,genes,core,tbs,ref,norm)
        if norm=='Q3':comp=cm
        res+=summarize_pairs(pairs[norm],norm)
    geo=pd.DataFrame(res,columns=['normalisation','score','quantity','n','estimate','CI_low','CI_high','two_sided_p'])
    tc=pd.read_excel(a.pathology_workbook,sheet_name='TCGA_pathology').set_index('patient')
    genes_wanted=set(tbs+core)
    chunks=[chunk.loc[chunk.index.isin(genes_wanted)] for chunk in pd.read_csv(a.tcga_expression,sep='\t',index_col=0,chunksize=1000)]
    ex=pd.concat(chunks).T
    assert genes_wanted<=set(ex.columns) and ex.columns.is_unique
    ex=ex[ex.index.str[13:15]=='01'];ex.index=ex.index.str[:12];assert ex.index.is_unique
    x=ex.loc[tc.index,tbs]
    assert np.isfinite(x.to_numpy()).all()
    tc['TBS']=x.mean(axis=1)
    # Verify the published log(x) and the study's stored log2(TPM+1) conventions.
    linear=np.exp2(x)-1
    tc['TBS_logTPM_positive']=np.log2(linear.where(linear>0)).mean(axis=1,skipna=False)
    assert len(tc)==292 and not tc[['core','TBS','buds','Basal']].isna().any().any()
    raw=tc[['core','TBS','buds','Basal']].to_numpy()
    point=tcstats(raw);rng=np.random.default_rng(SEED)
    reps=np.stack([tcstats(raw[rng.integers(len(tc),size=len(tc))]) for _ in range(NBOOT)])
    low,hi=np.quantile(reps,[.025,.975],axis=0)
    names=['core vs buds','TBS vs buds','TBS minus core rho','core vs TBS','core vs buds given TBS','TBS vs buds given core','core vs buds given TBS and Basal','TBS vs buds given core and Basal','core AUC any budding','TBS AUC any budding','TBS minus core AUC']
    stats=pd.DataFrame({'quantity':names,'n':len(tc),'estimate':point,'CI_low':low,'CI_high':hi})
    cg=comp.groupby(level=0).mean()
    cs=pd.DataFrame({'score':cg.columns,'patients':len(cg),'tumour_higher':(cg>0).sum().values,'median_tumour_minus_stroma':cg.median().values})
    coverage=pd.DataFrame({'gene':sorted(genes_wanted)})
    coverage['core']=coverage.gene.isin(core);coverage['TBS']=coverage.gene.isin(tbs);coverage['GeoMx_postQC']=coverage.gene.map(genes);coverage['TCGA_assayed']=coverage.gene.isin(ex)
    tables={'GeoMx_summary':geo,'GeoMx_Q3':pairs['Q3'].reset_index(),'GeoMx_library':pairs['library'].reset_index(),'TCGA_summary':stats,'TCGA_patients':tc.reset_index(),'Compartment_summary':cs,'Compartment_profiles':comp.reset_index(),'Gene_coverage':coverage}
    with pd.ExcelWriter(a.output,engine='openpyxl') as w:
        for name,data in tables.items():
            data.to_excel(w,sheet_name=name,index=False);ws=w.sheets[name];ws.freeze_panes='B2';ws.auto_filter.ref=ws.dimensions
            for col in ws.columns:ws.column_dimensions[col[0].column_letter].width=min(47,max(14,max(len(str(v.value)) for v in col[:35])+2))
    print(geo.round(4).to_string(index=False));print(stats.round(4).to_string(index=False));print(cs.to_string(index=False))
    print('TBS positive-TPM sensitivity',tc.TBS_logTPM_positive.notna().sum(),tc.TBS_logTPM_positive.corr(tc.buds,method='spearman'))
    print('coverage',coverage.groupby('TBS').GeoMx_postQC.sum().to_dict(),'overlap',sorted(set(tbs)&set(core)))
if __name__=='__main__':main()

