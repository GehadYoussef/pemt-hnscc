"""Build local figure inputs from analysis outputs at commit 3900e94.
Usage: python rebuild_plot_inputs.py PROJECT
Run inside a working copy. Local output files contain clinical observations.
"""
import csv,sys
from pathlib import Path
root=Path(__file__).resolve().parent
src=Path(sys.argv[1])/'results'
tc=src/'tcga_projection'
def read(f):
    with f.open(encoding='utf-8-sig',newline='') as fp:
        a=list(csv.reader(fp,delimiter='\t'))
    data={x[0]:dict(zip(a[0][1:],x[1:])) for x in a[1:] if x}
    assert len(data)==len(a)-1,f
    return data
def save(f,cols,data,n):
    assert len(data)==n,(f,len(data))
    with f.open('w',encoding='utf8',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=cols,extrasaction='ignore',delimiter='\t' if f.suffix=='.tsv' else ',')
        w.writeheader()
        for d in data:
            w.writerow({k:d[k] for k in cols})
    print(f.name,n)
fig=root/'Figures_1_4_6'/'input'
surv=root/'Survival_and_grouping'
master=read(tc/'tcga_master_trait_table.tsv')
panel=read(tc/'emt_score_panel_scores.tsv')
cols="pEMT_specificity P_pEMT_high GS76 KS hallmark_EMT puram_pemt puram_epi_dif_1 MLR_mu OS_time OS_event".split()
save(fig/'tcga.tsv',cols,[dict(master[k],**v) for k,v in panel.items() if k[13:15]=='01'],520)
p=read(src/'cetuximab_cohort'/'GSE65021_scores.tsv')
save(fig/'patients.tsv','long_pfs pEMT_specificity zhou2025_predictive'.split(),list(p.values()),40)
for i,c,n in [(2,'GSE41613',97),(3,'GSE65858',253)]:
    data=read(tc/'external'/(c+'_scores.tsv'))
    # Match the four-decimal precision of the original Kaplan-Meier plotting tables.
    for row in data.values():
        for k in ['OS_time','pEMT_specificity']:
            if row[k] not in ('','NA','NaN'):
                row[k]=round(float(row[k]),4)
    save(surv/('km%d.csv'%i),'OS_time OS_event pEMT_specificity'.split(),list(data.values()),n)
