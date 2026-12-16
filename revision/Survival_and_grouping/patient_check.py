"""python patient_check.py PROJECT. Check of the discovery dataset only.
The extra model is a sensitivity analysis with fixed pre-existing labels. It is not a deployment validation.
"""
from pathlib import Path
import sys
import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.stats import spearmanr,mannwhitneyu
from scipy.special import softmax
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits
out=Path(__file__).resolve().parent
root=Path(sys.argv[1])
sc=root/'data/processed/single_cell/HNSC_GSE103322'
cfg=root/'config'
res=root/'results'
def tab(p):return pd.read_csv(p,sep='\t',index_col=0)
def readset(f):return {l.strip() for l in f.read_text().splitlines() if l.strip() and not l.startswith('#')}
meta=tab(cfg/'patient_metadata/puram_tableS1_patients.tsv')
ids={a:k for k,g in meta.tisch_patient_ids.items() for a in g.split(';')}
def col(x):
    if isinstance(x,h5py.Dataset):return x.asstr()[:]
    return np.array(list(x['categories'].asstr()[:])+[''])[x['codes'][:]]
with h5py.File(sc/'HNSC_GSE103322_labelled.h5ad') as f:
    x=f['X']
    mat=csr_matrix((x['data'][:],x['indices'][:],x['indptr'][:]),shape=tuple(x.attrs['shape']))
    genes=pd.Index(col(f['var/_index']))
    obs=pd.DataFrame({k:col(f['obs/'+k]) for k in ['Patient','Site','standard_cell_type','training_label']},index=col(f['obs/_index']))
obs['id']=obs.Patient.map(ids).fillna(obs.Patient)
mal=obs.standard_cell_type=='malignant'
valid=mal & obs.training_label.isin(['pEMT_high','epithelial_like'])
sizes=obs[mal].groupby('Patient').size()
tabular=obs[valid & obs.Patient.isin(sizes[sizes>=20].index)].groupby(['id','Patient','training_label']).size().unstack(fill_value=0)
tabular['in_training']=tabular.sum(axis=1)>=5
tabular['testable']=tabular.in_training & (tabular.pEMT_high>0) & (tabular.epithelial_like>0)
tabular['sibling_in_training']=tabular.groupby(level=0).in_training.transform('sum')>1
print(tabular.to_string(),flush=True)
print("Affected folds",sum(tabular.testable & tabular.sibling_in_training))
tabular.to_csv(out/'discovery_folds.csv')
def groups(column):
    return np.where(mal,'malignant|'+obs[column]+'|'+obs.Site,'fibroblast|'+obs[column]+'|all')
sig=readset(cfg/'signatures/puram_pemt.txt')
w=tab(res/'multinomial_classifier/classifier_coefficients.tsv')
w=w[(w!=0).any(axis=1)]
target=genes.intersection(sorted(sig|set(w.index)))
X=pd.DataFrame(mat[:,genes.get_indexer(target)].toarray(),columns=target,index=obs.index)
def fit(column):
    grp=groups(column)
    n=pd.Series(grp).value_counts()
    b=X.groupby(grp).mean().loc[n[n>=20].index]
    z=((b-b.mean())/b.std()).fillna(0)
    u=z.dot(w.reindex(target).fillna(0)).values
    return z,u,n
z,u,n=fit('Patient')
arch=tab(res/'sc_classifier_validation/pseudobulk_probabilities.tsv')
arch=arch[arch.dataset_id=='HNSC_GSE103322'].loc[z.index]
# Recover the fixed intercept contrasts from the archived probabilities without loading a pickle.
logits=np.log(arch[['P_'+c for c in w.columns]].values)-u
bias=np.median(logits-logits[:,[0]],axis=0)
error=np.max(np.abs(softmax(u+bias,axis=1)-arch[['P_'+c for c in w.columns]].values))
print('Maximum reconstruction error',error)
assert error<.0001
z,u,n=fit('id')
new=pd.DataFrame(softmax(u+bias,axis=1),index=z.index,columns=w.columns)
new['cells']=n
new['signature']=z[z.columns.intersection(list(sig))].mean(axis=1)
new['specificity']=new.pEMT_high-new[['epithelial_like','fibroblast_stromal_like']].max(axis=1)
new[['lineage','patient','site']]=new.index.str.split('|',regex=False,expand=True).to_frame(index=False).values
new.to_csv(out/'regrouped_profiles.csv',index=False)
print(new.groupby('lineage').size())
for site in ['all','Primary']:
    g=new[(new.lineage=='malignant') & ((new.site==site)|(site=='all'))]
    print('rho',site,len(g),spearmanr(g.signature,g.pEMT_high).statistic)
    if site=='Primary':
        node=g.patient.map(meta.N_positive)
        assert not node.isna().any()
        for k in ['pEMT_high','specificity','signature']:
            print(k,g.groupby(node)[k].median().to_dict(),mannwhitneyu(g[k][node==1],g[k][node==0],method='exact'))
# Independent sensitivity. The two-class label cutoffs of the study remain fixed. Within each split, select and scale genes using training cells only.
drop=set.union(*(readset(f) for f in (cfg/'signatures').glob('puram_*.txt')))
print('Puram list/detected',len(drop),sum(genes.isin(drop)))
eligible=obs[mal].groupby('id').size()
keep=valid & obs.id.isin(eligible[eligible>=20].index)
keep &= obs.id.map(obs[keep].groupby('id').size())>=5
D=mat[keep.to_numpy()][:,~genes.isin(drop)].astype('float64')
y=(obs.training_label[keep]=='pEMT_high').to_numpy().astype(int)
group=obs.id[keep].to_numpy()
rows=[]
with threadpool_limits(limits=1):
    for pat in np.unique(group):
        test=group==pat
        a=D[~test]
        var=np.asarray(a.power(2).mean(0)).ravel()-np.asarray(a.mean(0)).ravel()**2
        var[np.asarray((a>0).sum(0)).ravel()<10]=-1
        ix=np.argsort(-var,kind='stable')[:2000]
        assert (var[ix]>0).all()
        scale=StandardScaler().fit(a[:,ix].toarray())
        m=LogisticRegression(C=.1,max_iter=2000).fit(scale.transform(a[:,ix].toarray()),y[~test])
        pred=m.predict_proba(scale.transform(D[test][:,ix].toarray()))[:,1]
        for tr,pr in zip(y[test],pred):rows.append((pat,tr,pr))
pr=pd.DataFrame(rows,columns=['patient','observed','prediction'])
report=[]
for pat,g in pr.groupby('patient'):
    auc=roc_auc_score(g.observed,g.prediction) if g.observed.nunique()==2 else np.nan
    report.append((pat,len(g),sum(g.observed),auc))
summary=pd.DataFrame(report,columns=['patient','cells','high','AUC'])
summary.to_csv(out/'grouped_validation.csv',index=False)
print(summary)
for mask in [pr.patient.notna(),pr.patient.isin(summary.dropna().patient)]:
    g=pr[mask]
    print('Patients, cells, pooled AUC',g.patient.nunique(),len(g),roc_auc_score(g.observed,g.prediction))
print('Median within-patient AUC',summary.AUC.median())
