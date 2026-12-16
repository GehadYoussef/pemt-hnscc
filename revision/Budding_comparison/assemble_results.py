"""Assemble Supplementary Data 61 from the four analysis workbooks."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from compare_budding import difference

def main():
    p=argparse.ArgumentParser()
    p.add_argument('directory',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args();alltables={}
    for name in ['single','spatial','source','controls']:
        alltables.update(pd.read_excel(a.directory/(name+'.xlsx'),sheet_name=None))
    t=alltables['Tissue_patients'].query("zone=='all' and ref=='disjoint'").copy()
    for q in ['core','TBS','TBS_z']:t[q+'_magnitude']=t[q+'_fib'].abs()
    alltables['Absolute_fibroblast']=pd.DataFrame([difference(g,'core_magnitude',b+'_magnitude','spatial',hpv) for hpv,g in t.groupby('HPV') for b in ['TBS','TBS_z']])
    c=alltables['Cell_patients'];summary=[]
    for ds,g in c.groupby('cohort'):
        for score,sheet in [('core','Matched_panel_medians'),('TBS','TBS_matched_medians')]:
            null=alltables[sheet].query('cohort==@ds').median_partial_rho.to_numpy()
            threshold=g[score].median();assert len(null)==1000
            summary.append(dict(cohort=ds,score=score,median_patient_rho=threshold,median_panel_rho=np.median(null),max_panel_rho=null.max(),panels_at_least_score=(null>=threshold).sum(),empirical_upper_tail=(1+(null>=threshold).sum())/1001))
    alltables['Matched_summary']=pd.DataFrame(summary)
    alltables['Feature_identity']=pd.read_csv(Path(__file__).with_name('feature_identity.tsv'),sep='\t')
    with pd.ExcelWriter(a.output,engine='openpyxl') as w:
        for key in ['Cell_summary','Tissue_summary','Absolute_fibroblast','Matched_summary']+[k for k in alltables if k not in ['Cell_summary','Tissue_summary','Absolute_fibroblast','Matched_summary']]:
            alltables[key].to_excel(w,sheet_name=key,index=False)
            ws=w.sheets[key];ws.freeze_panes='B2';ws.auto_filter.ref=ws.dimensions
            for col in ws.iter_cols(max_row=min(35,ws.max_row)):
                ws.column_dimensions[col[0].column_letter].width=min(52,max(13,2+max(len(str(v.value or '')) for v in col)))
    print(pd.DataFrame(summary).round(3).to_string(index=False))
if __name__=='__main__':main()

