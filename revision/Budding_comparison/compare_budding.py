"""Paired comparisons of the 12-gene core with the 28-gene budding signature (Supplementary Fig. 22,
Supplementary Data 61). See README.txt for inputs and commands."""
import argparse, gzip, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import binomtest, rankdata, wilcoxon
from scipy import sparse

SEED=20261212

def named_sets(path):
    return pd.read_csv(path,sep='\t').set_index('set').genes.map(lambda s:s.split(', '))

def mean_z(x):
    sd=x.std(axis=0)
    return ((x-x.mean(axis=0))/np.where(sd>0,sd,1)).mean(axis=1)

def difference(group,first,second,kind,tag):
    a=group[first].to_numpy();b=group[second].to_numpy();v=a-b
    assert np.isfinite(v).all()
    draw=np.random.default_rng(SEED).integers(len(v),size=(10000,len(v)))
    lo,hi=np.quantile(np.median(v[draw],axis=1),[.025,.975])
    nonzero=v[v!=0]
    p=(binomtest(int(sum(nonzero>0)),len(nonzero)).pvalue if kind=='cell' else wilcoxon(nonzero).pvalue) if len(nonzero) else 1
    return dict(test=tag,first=first,second=second,n=len(v),median_first=np.median(a),median_second=np.median(b),median_paired=np.median(v),CI_low=lo,CI_high=hi,first_higher=sum(v>0),ties=sum(v==0),two_sided_p=p)

def get_expr(x,genes,gs,coverage,dataset,label):
    ix=genes.get_indexer(gs)
    used=[g for g,i in zip(gs,ix) if i>=0]
    missing=[g for g,i in zip(gs,ix) if i<0]
    coverage.append(dict(cohort=dataset,set=label,assayed=len(used),specified=len(gs),missing=', '.join(missing)))
    if len(used)<.8*len(gs):raise ValueError((dataset,label,missing))
    return x[:,ix[ix>=0]].toarray().astype(float)

def single(a,h,sets,tbs,orig,clean,custom_panels=None):
    centroid=pd.read_csv(a.held/'basal_centroids.tsv',sep='\t',index_col=0).Basal
    panels=pd.read_excel(a.w58,sheet_name='Matched_panels') if custom_panels is None else custom_panels
    archive=pd.read_excel(a.w58,sheet_name='Patients').set_index(['cohort','patient'])
    rows=[];coverage=[];summ=[];nulls=[]
    for ds in h.TEST:
        if ds=='GSE181919':x,genes,pat=h.choi(a.choi)
        else:
            x,genes,pat,ct=h.tisch(a.cells,ds);keep=ct=='malignant';x=x[keep];pat=pat[keep]
        cov=lambda gs,label:get_expr(x,genes,gs,coverage,ds,label)
        c=mean_z(cov(sets['malignant_core'],'core'))
        bt=cov(tbs,'TBS');t=bt.mean(axis=1);tz=mean_z(bt)
        y=mean_z(cov(clean,'clean_target'));old=mean_z(cov(orig,'original_target'))
        bg=centroid.index.intersection(genes);bx=x[:,genes.get_indexer(bg)].toarray().astype(float)
        bx-=np.median(bx,axis=0);bx-=bx.mean(axis=1,keepdims=True);bv=centroid[bg].to_numpy();bv=bv-bv.mean()
        basal=(bx@bv)/(np.linalg.norm(bx,axis=1)*np.linalg.norm(bv));del bx
        depth=x.getnnz(axis=1)
        pg=np.unique(panels.to_numpy());px=cov(list(pg),'original_null_genes')
        if custom_panels is None:
            psd=px.std(axis=0);px=(px-px.mean(axis=0))/np.where(psd>0,psd,1)
        pw=sparse.csr_matrix((np.full(panels.size,1/panels.shape[1]),(np.searchsorted(pg,panels.to_numpy().ravel()),np.repeat(np.arange(len(panels)),panels.shape[1]))),shape=(len(pg),len(panels)))
        null=(pw.T@px.T).T;del px
        ns=[]
        for patient in sorted(set(pat)):
            k=pat==patient;n=int(k.sum())
            if n<50:continue
            vals=rankdata(np.column_stack([y[k],old[k],c[k],t[k],tz[k]]),axis=0)
            d=np.column_stack([np.ones(n),rankdata(depth[k])])
            b=rankdata(basal[k]);design=np.column_stack([d,b])
            res=h.unit_columns(h.residualise(vals,design))
            dep=h.unit_columns(h.residualise(np.column_stack([vals,b]),d))
            assert abs(res[:,1]@res[:,2]-archive.loc[(ds,patient),'core_partial_rho'])<1e-6
            cr=res[:,0]@res[:,2];tr=res[:,0]@res[:,3]
            z=h.unit_columns(h.residualise(rankdata(null[k],axis=0),design))
            ns.append(res[:,0]@z)
            rows.append(dict(cohort=ds,patient=patient,cells=n,core=cr,TBS=tr,TBS_z=res[:,0]@res[:,4],core_original=res[:,1]@res[:,2],TBS_original=res[:,1]@res[:,3],core_depth=dep[:,0]@dep[:,2],TBS_depth=dep[:,0]@dep[:,3],Basal_depth=dep[:,0]@dep[:,5]))
        group=pd.DataFrame(rows).query('cohort==@ds')
        for first,second in [('core','TBS'),('core','TBS_z'),('core_original','TBS_original'),('core_depth','TBS_depth')]:summ.append(difference(group,first,second,'cell',ds))
        med=np.median(ns,axis=0)
        for i,v in enumerate(med):nulls.append(dict(cohort=ds,original_panel=i+1,median_partial_rho=v))
        print(ds,len(group),summ[-4],flush=True)
    return {'Cell_patients':pd.DataFrame(rows),'Cell_summary':pd.DataFrame(summ),'Matched_panel_medians':pd.DataFrame(nulls),'Cell_coverage':pd.DataFrame(coverage)}

def spatial(a,sets,tbs,mask):
    spots=pd.read_csv(a.metadata/'spots.tsv',sep='\t')
    samples=pd.read_csv(a.metadata/'samples.tsv',sep='\t').set_index('Sample')
    rawp=sets['ref_pEMT'];rawf=sets['ref_fibroblast']
    # Also remove previous HGNC symbols of canonical Puram genes from the spatial pEMT and fibroblast references.
    cp=[g for g in rawp if g not in tbs and not mask.loc[g,'puram']]
    cf=[g for g in rawf if g not in tbs and not mask.loc[g,'puram']]
    rows=[];cover=[];summ=[];ranking=[]
    for sample,md in spots.groupby('Sample'):
        paths=sorted(a.visium.glob('GSM*_'+sample+'_*matrix.mtx.gz'))
        if not paths:continue
        base=str(paths[0])[:-len('matrix.mtx.gz')]
        with gzip.open(base+'barcodes.tsv.gz','rt') as f:bar=pd.Index(v.strip() for v in f)
        with gzip.open(base+'features.tsv.gz','rt') as f:genes=pd.Index([v.split('\t')[1].removeprefix('GRCh38_') for v in f])
        md=md[md.SpotID.isin(bar)].copy()
        with gzip.open(paths[0],'rb') as f:x=mmread(f).T.tocsr()[bar.get_indexer(md.SpotID)]
        total=np.asarray(x.sum(axis=1)).ravel();good=total>=500
        x=x[good];total=total[good];md=md.loc[good].reset_index(drop=True)
        eligible=md.binCNAstatus.eq('Malignant') & md.EpiStroma.ne('Filtered_Out') & md.CNAsignal.notna()
        if eligible.sum()<200:continue
        # Use first deposited feature per gene as in Figure 1.
        lookup={g:i for i,g in reversed(list(enumerate(genes)))}
        for label,gs in [('core',sets['malignant_core']),('TBS',tbs),('ref_pEMT',cp),('ref_fibroblast',cf),('original_p',rawp),('original_f',rawf)]:
            present=[g for g in gs if g in lookup];cols=[lookup[g] for g in present]
            expr=np.log1p(x[:,cols].toarray()/total[:,None]*10000);vary=expr.std(axis=0)>0
            cover.append(dict(sample=sample,set=label,specified=len(gs),assayed=len(cols),variable=int(vary.sum()),missing=', '.join(set(gs)-set(present)),invariant=', '.join(np.array(present)[~vary])))
            assert sum(vary)>=.8*len(gs)
            if label=='TBS':
                md[label]=expr.mean(axis=1);md['TBS_z']=mean_z(expr[:,vary])
            else:md[label]=mean_z(expr[:,vary])
        m=md[eligible]
        for zone,d in [('all',m),('edge',m[m.Zone=='Zone_1']),('core',m[m.Zone.isin(['Zone_2','Zone_3'])])]:
            if len(d)<100:continue
            for ref,cols in [('disjoint',['ref_fibroblast','ref_pEMT','CNAsignal']),('original',['original_f','original_p','CNAsignal'])]:
                def std(z):return (z-z.mean(axis=0))/z.std(axis=0)
                A=np.column_stack([np.ones(len(d)),std(d[cols].to_numpy())])
                B=np.linalg.lstsq(A,std(d[['core','TBS','TBS_z']].to_numpy()),rcond=None)[0]
                row=dict(sample=sample,HPV=samples.loc[sample,'HPV'],zone=zone,ref=ref,spots=len(d))
                for j,name in enumerate(['core','TBS','TBS_z']):
                    for i,out in enumerate(['fib','pEMT']):row[name+'_'+out]=B[1+i,j]
                rows.append(row)
        blocks=m.groupby([m.array_row//6,m.array_col//12]);v=blocks[['ref_pEMT','core','TBS','TBS_z']].mean()[blocks.size()>=10]
        if len(v)>=4:
            i,j=np.triu_indices(len(v),1);diff=v.to_numpy()[i]-v.to_numpy()[j];sel=abs(diff[:,0])>v.ref_pEMT.std()
            if sel.sum()>=5:
                er=(np.sign(diff[sel,1:])!=np.sign(diff[sel,0,None])).mean(axis=0)
                ranking.append(dict(sample=sample,HPV=samples.loc[sample,'HPV'],pairs=sum(sel),core=er[0],TBS=er[1],TBS_z=er[2]))
    data=pd.DataFrame(rows)
    for (hpv,zone,ref),g in data.groupby(['HPV','zone','ref']):
        for b in ['TBS','TBS_z']:
            for ep in ['fib','pEMT']:summ.append(difference(g,'core_'+ep,b+'_'+ep,'spatial','/'.join([hpv,zone,ref])))
    print(pd.DataFrame(summ).query("test=='HPVneg/all/disjoint'").to_string(index=False),flush=True)
    grp=data.query("zone=='all' and ref=='disjoint'").groupby('HPV').size()
    assert grp['HPVneg']==15 and grp['HPVpos']==8
    return {'Tissue_patients':data,'Tissue_summary':pd.DataFrame(summ),'Region_ranking':pd.DataFrame(ranking),'Tissue_coverage':pd.DataFrame(cover),'Tissue_references':pd.DataFrame([(k,', '.join(v)) for k,v in [('pEMT',cp),('fibroblast',cf)]],columns=['set','genes'])}

def main():
    p=argparse.ArgumentParser()
    for key in ['held','w58','tbs','out','cells','choi','metadata','visium']:p.add_argument('--'+key,type=Path,required=True)
    p.add_argument('--mode',choices=['single','spatial','controls'],required=True)
    a=p.parse_args()
    sys.path.insert(0,str(a.held));import heldout_malignant_cells as h
    sets=named_sets(a.held/'reference_sets.tsv')
    tbs=a.tbs.read_text(encoding='utf-8-sig').split();assert len(set(tbs))==28
    orig=pd.read_excel(a.w58,sheet_name='Gene_definitions').set_index('quantity').loc['retained_reference','value'].split(', ')
    clean=[g for g in orig if g not in tbs]
    mask=pd.read_csv(a.held/'hgnc_overlap_mask.tsv',sep='\t').set_index('symbol')
    if a.mode=='single':
        tables=single(a,h,sets,tbs,orig,clean)
        tables['Cell_references']=pd.DataFrame([('original',', '.join(orig)),('disjoint',', '.join(clean))],columns=['set','genes'])
    elif a.mode=='controls':
        import h5py
        disc=h.tisch(a.cells,'GSE103322');shared=set(disc[1])
        for ds in ['GSE172577','GSE150430','GSE162025']:
            file=next(a.cells.glob('*'+ds+'*/*malignant_fibroblast.h5ad'))
            with h5py.File(file) as w:shared.intersection_update(h.h5column(w['var/_index']))
        with gzip.open(a.choi/'GSE181919_UMI_counts.txt.gz','rb') as stream:
            next(stream);shared.intersection_update(line.split(b'\t',1)[0].decode() for line in stream)
        exclude=set(mask.index[mask.puram|mask.reference])|set(tbs)
        panels,balance,_=h.build_controls(disc,shared,tbs,exclude)
        panels=pd.DataFrame(panels,columns=tbs)
        null=single(a,h,sets,tbs,orig,clean,panels)['Matched_panel_medians'].rename(columns={'original_panel':'TBS_matched_panel'})
        tables={'TBS_matched_medians':null,'TBS_matched_genes':panels,'TBS_match_balance':balance}
    else:tables=spatial(a,sets,tbs,mask)
    with pd.ExcelWriter(a.out,engine='openpyxl') as w:
        for name,frame in tables.items():frame.to_excel(w,sheet_name=name,index=False)
if __name__=='__main__':main()

