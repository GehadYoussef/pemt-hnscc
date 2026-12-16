"""Does fibroblast burden shift the canonical pEMT score more than the 12-gene malignant core?

Held-out tissue: the standard Visium sections of Simkin et al. (Nat Genet 2026), GEO GSE268014, with the
authors' spot annotations (github.com/DSimkin/Spatial.HNSCC, metadata/merged_metadata_Extend.rds and
samples_metadata.rds). One section per patient.

Fixed before any comparison was run
  Scores      canonical Puram pEMT list (100 genes) and the 12-gene malignant core, scored as in
              Supplementary_Software_1_spatial_analysis.py: log1p counts per 10,000, per-gene z-score
              across the spots of the section with at least 500 transcripts, mean over genes. The stromal
              core is scored for description.
  Mask        spots that the authors call Malignant by inferred copy number (binCNAstatus), excluding
              spots they filtered out. These spots still vary in stromal content.
  References  (RNA-derived proxies, disjoint by deposited symbol, with the historical P3H2/LEPREL1 match addressed in the 24-gene check)
              malignant pEMT activity: the Simkin pEMT meta-programme genes outside the Puram list
              fibroblast burden:       the Simkin Fibroblast meta-programme genes outside the Puram list
              tumour-cell content:     the authors' copy-number signal (CNAsignal)
              Sensitivity: the authors' own per-spot pEMT and Fibroblast meta-programme scores and
              Percent_Epi, which do share genes with the scores.
  Primary     HPV-negative sections with at least 200 masked spots. HPV-positive sections are a
              sensitivity analysis.
  Model       within each section, over masked spots, all variables standardised:
              score ~ fibroblast + pEMT reference + tumour-cell content (ordinary least squares).
              Effect 1: fibroblast coefficient of the canonical score minus that of the core.
              Effect 2: pEMT-reference coefficient of each score.
              The patient is the unit: median across patients, 10,000-resample bootstrap interval over
              patients, two-sided Wilcoxon signed-rank test.
  Ranking     (secondary) regions are blocks of 6 array rows by 12 array columns with at least 10 masked
              spots. Among pairs of regions in a section whose reference pEMT means differ by more than
              one standard deviation of the region means, the share of pairs that a score orders the
              other way, overall and split at the median absolute difference in fibroblast burden.
  Zones       (secondary) the model refitted in the authors' Zone_1 (edge) and Zone_2 plus Zone_3 (core).

Inputs:  PEMT_SPATIAL/simkin/visium (GEO matrices), PEMT_SPATIAL/simkin/metadata (authors' RDS files),
         The ordered reference lists are bundled. PEMT_SPATIAL defaults to data/spatial. Outputs: simkin_results/.
"""
import gzip
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyreadr
import scipy.io
import scipy.sparse as sp
from scipy.stats import spearmanr, wilcoxon

HERE = Path(__file__).resolve().parent
DATA = Path(os.environ.get("PEMT_SPATIAL", "data/spatial")) / "simkin"

OUT = HERE / "simkin_results"
OUT.mkdir(exist_ok=True)
MIN_UMI, MIN_MASK, MIN_REGION = 500, 200, 10
RNG = np.random.default_rng(20261203)


def gene_sets():
    # Fixed, ordered lists also recorded in Supplementary Data 57c.
    import csv
    with (HERE / "Held_out_malignant_cells" / "reference_sets.tsv").open(encoding="utf-8-sig", newline="") as stream:
        rows=list(csv.DictReader(stream,delimiter="\t"))
    note=pd.DataFrame(rows)
    note["n_genes"]=note["n_genes"].astype(int)
    sets={r["set"]: r["genes"].split(", ") for r in rows[:5]}
    assert [len(set(x)) for x in sets.values()]==[100,12,14,28,39]
    assert not set(sets["ref_pEMT"]) & set(sets["ref_fibroblast"])
    assert not (set(sets["ref_pEMT"]) | set(sets["ref_fibroblast"])) & set(sets["canonical_pEMT"])
    return sets, note


def load_section(sample):
    files = sorted((DATA / "visium").glob(f"GSM*_{sample}_*matrix.mtx.gz")) + \
        sorted((DATA / "visium").glob(f"GSM*_{sample}_1_*matrix.mtx.gz"))
    if not files:
        return None
    stem = str(files[0])[: -len("matrix.mtx.gz")]
    X = sp.csr_matrix(scipy.io.mmread(gzip.open(stem + "matrix.mtx.gz")).T)  # spots x genes
    bc = [l.strip() for l in gzip.open(stem + "barcodes.tsv.gz", "rt")]
    genes = [l.rstrip("\n").split("\t")[1] for l in gzip.open(stem + "features.tsv.gz", "rt")]
    genes = [g[7:] if g.startswith("GRCh38_") else g for g in genes]  # one section uses a prefixed reference
    return X, bc, genes


def score(X, genes, sets):
    total = np.asarray(X.sum(axis=1)).ravel()
    idx = {}
    for i, g in enumerate(genes):
        idx.setdefault(g, i)
    out, used = {}, {}
    for name, gs in sets.items():
        cols = [idx[g] for g in gs if g in idx]
        sub = np.log1p(X[:, cols].toarray() / total[:, None] * 1e4)
        ok = sub.std(axis=0) > 0
        sub = sub[:, ok]
        out[name] = ((sub - sub.mean(axis=0)) / sub.std(axis=0)).mean(axis=1)
        used[name] = int(ok.sum())
        assert used[name] >= 0.8 * len(gs), (name, used[name], len(gs))
    return pd.DataFrame(out), used


def zs(v):
    v = np.asarray(v, float)
    return (v - v.mean()) / v.std()


def ols(y, cols):
    A = np.column_stack([np.ones(len(y))] + [zs(c) for c in cols])
    return np.linalg.lstsq(A, zs(y), rcond=None)[0][1:]


def fit(d, fib, pemt, tum):
    r = {}
    for s in ("canonical_pEMT", "malignant_core", "stromal_core"):
        b = ols(d[s], [d[fib], d[pemt], d[tum]])
        r[f"{s}_beta_fibroblast"], r[f"{s}_beta_pEMT"], r[f"{s}_beta_tumour"] = b
    r["delta_beta_fibroblast_canonical_minus_core"] = r["canonical_pEMT_beta_fibroblast"] - r["malignant_core_beta_fibroblast"]
    r["delta_beta_pEMT_canonical_minus_core"] = r["canonical_pEMT_beta_pEMT"] - r["malignant_core_beta_pEMT"]
    return r


def ranking(d, fib, pemt):
    reg = d.assign(block=(d["array_row"] // 6).astype(str) + "_" + (d["array_col"] // 12).astype(str))
    g = reg.groupby("block")
    m = g[["canonical_pEMT", "malignant_core", pemt, fib]].mean()[g.size() >= MIN_REGION]
    if len(m) < 4:
        return {}
    i, j = np.triu_indices(len(m), 1)
    dp = m[pemt].to_numpy()[i] - m[pemt].to_numpy()[j]
    clear = np.abs(dp) > m[pemt].std()
    if clear.sum() < 5:
        return {"n_regions": len(m), "n_clear_pairs": int(clear.sum())}
    df = np.abs(m[fib].to_numpy()[i] - m[fib].to_numpy()[j])[clear]
    hi = df > np.median(df)
    r = {"n_regions": len(m), "n_clear_pairs": int(clear.sum())}
    for s in ("canonical_pEMT", "malignant_core"):
        ds = (m[s].to_numpy()[i] - m[s].to_numpy()[j])[clear]
        wrong = np.sign(ds) != np.sign(dp[clear])
        r[f"{s}_discordant"] = wrong.mean()
        r[f"{s}_discordant_fibroblast_similar"] = wrong[~hi].mean()
        r[f"{s}_discordant_fibroblast_different"] = wrong[hi].mean()
    return r


def summarise(df, cols, label):
    rows = []
    for c in cols:
        v = df[c].dropna().to_numpy()
        if len(v) < 5:
            continue
        boot = np.median(RNG.choice(v, (10000, len(v))), axis=1)
        rows.append({"group": label, "quantity": c, "n_patients": len(v), "median": np.median(v),
                     "ci_low": np.percentile(boot, 2.5), "ci_up": np.percentile(boot, 97.5),
                     "n_positive": int((v > 0).sum()), "p_wilcoxon": wilcoxon(v)[1] if np.any(v != 0) else np.nan})
    return rows


def main():
    sets, note = gene_sets()
    note.to_csv(OUT / "simkin_reference_gene_sets.tsv", sep="\t", index=False)
    meta = pyreadr.read_r(str(DATA / "metadata/merged_metadata_Extend.rds"))[None]
    samp = pyreadr.read_r(str(DATA / "metadata/samples_metadata.rds"))[None].set_index("Sample")
    join, per, zone_rows, rank_rows = [], [], [], []
    for sample, md in meta.groupby("Sample", sort=True):
        hpv = samp.loc[sample, "HPV"]
        j = {"sample": sample, "HPV": hpv, "site": samp.loc[sample, "Site"], "n_metadata_spots": len(md)}
        sec = load_section(sample)
        if sec is None:
            j["status"] = "no GEO matrix found"
            join.append(j)
            continue
        X, bc, genes = sec
        pos = {b: i for i, b in enumerate(bc)}
        md = md[md["SpotID"].isin(pos)].copy()
        j["n_geo_barcodes"], j["n_joined"] = len(bc), len(md)
        Xj = X[[pos[b] for b in md["SpotID"]]]
        total = np.asarray(Xj.sum(axis=1)).ravel()
        j["median_abs_diff_complexity_pct"] = float(np.median(np.abs((Xj > 0).sum(axis=1).A1 - md["Complexity"]) / md["Complexity"]) * 100)
        keep = total >= MIN_UMI
        md, Xj = md[keep].reset_index(drop=True), Xj[keep]
        sc, used = score(Xj, genes, sets)
        d = pd.concat([md, sc], axis=1)
        j.update({f"n_genes_{k}": v for k, v in used.items()})
        mask = (d["binCNAstatus"] == "Malignant") & (d["EpiStroma"] != "Filtered_Out") & d["CNAsignal"].notna()
        m = d[mask]
        j["n_spots_scored"], j["n_masked"] = len(d), len(m)
        j["status"] = "eligible" if len(m) >= MIN_MASK else "fewer than 200 masked spots"
        # agreement of the gene-disjoint references with the authors' own meta-programme scores
        j["rho_ref_fibroblast_vs_authors_Fibroblast"] = spearmanr(d["ref_fibroblast"], d["Fibroblast"])[0]
        j["rho_ref_pEMT_vs_authors_pEMT"] = spearmanr(d["ref_pEMT"], d["pEMT"])[0]
        join.append(j)
        if len(m) < MIN_MASK:
            continue
        r = {"sample": sample, "HPV": hpv, "site": samp.loc[sample, "Site"], "n_masked": len(m),
             "pEMT_pattern": samp.loc[sample, "pEMT_Pattern"],
             "rho_fibroblast_pEMT": spearmanr(m["ref_fibroblast"], m["ref_pEMT"])[0],
             "rho_fibroblast_tumour": spearmanr(m["ref_fibroblast"], m["CNAsignal"])[0],
             "rho_pEMT_tumour": spearmanr(m["ref_pEMT"], m["CNAsignal"])[0],
             "rho_canonical_core": spearmanr(m["canonical_pEMT"], m["malignant_core"])[0]}
        r.update(fit(m, "ref_fibroblast", "ref_pEMT", "CNAsignal"))
        A = np.column_stack([zs(m["ref_fibroblast"]), zs(m["ref_pEMT"]), zs(m["CNAsignal"])])
        r["max_vif"] = float(np.max(np.diag(np.linalg.inv(np.corrcoef(A.T)))))
        s2 = fit(m, "Fibroblast", "pEMT", "Percent_Epi")
        r.update({f"authors_refs_{k}": v for k, v in s2.items() if k.startswith("delta") or k.endswith("beta_pEMT") or k.endswith("beta_fibroblast")})
        per.append(r)
        rr = ranking(m, "ref_fibroblast", "ref_pEMT")
        rank_rows.append({"sample": sample, "HPV": hpv, **rr})
        for zname, zsel in (("edge (Zone_1)", m["Zone"] == "Zone_1"), ("core (Zone_2 and Zone_3)", m["Zone"].isin(["Zone_2", "Zone_3"]))):
            mz = m[zsel]
            if len(mz) >= 100:
                zone_rows.append({"sample": sample, "HPV": hpv, "zone": zname, "n_spots": len(mz),
                                  **fit(mz, "ref_fibroblast", "ref_pEMT", "CNAsignal")})
        print(sample, hpv, len(m), {k: round(v, 2) for k, v in r.items() if "beta_fib" in k or "beta_pEMT" in k and "authors" not in k})
    join, per, zones, rank = map(pd.DataFrame, (join, per, zone_rows, rank_rows))
    join.to_csv(OUT / "simkin_join_report.tsv", sep="\t", index=False)
    per.to_csv(OUT / "simkin_per_patient.tsv", sep="\t", index=False)
    zones.to_csv(OUT / "simkin_zones_per_patient.tsv", sep="\t", index=False)
    rank.to_csv(OUT / "simkin_ranking_per_patient.tsv", sep="\t", index=False)

    main_cols = ["canonical_pEMT_beta_fibroblast", "malignant_core_beta_fibroblast", "stromal_core_beta_fibroblast",
                 "delta_beta_fibroblast_canonical_minus_core", "canonical_pEMT_beta_pEMT", "malignant_core_beta_pEMT",
                 "delta_beta_pEMT_canonical_minus_core", "canonical_pEMT_beta_tumour", "malignant_core_beta_tumour",
                 "authors_refs_delta_beta_fibroblast_canonical_minus_core", "authors_refs_canonical_pEMT_beta_pEMT",
                 "authors_refs_malignant_core_beta_pEMT", "rho_fibroblast_pEMT", "rho_fibroblast_tumour", "max_vif"]
    rows = []
    for lab, sel in (("HPV-negative (primary)", per["HPV"] == "HPVneg"), ("HPV-positive (sensitivity)", per["HPV"] == "HPVpos"),
                     ("all sections", per["HPV"].notna())):
        rows += summarise(per[sel], main_cols, lab)
    neg = rank[rank["HPV"] == "HPVneg"].copy()
    for a in ("discordant", "discordant_fibroblast_similar", "discordant_fibroblast_different"):
        if f"canonical_pEMT_{a}" in neg:
            neg[f"delta_{a}_canonical_minus_core"] = neg[f"canonical_pEMT_{a}"] - neg[f"malignant_core_{a}"]
    rows += summarise(neg, [c for c in neg.columns if "discordant" in c], "HPV-negative, ranking of regions")
    zn = zones[zones["HPV"] == "HPVneg"]
    for zname, zd in zn.groupby("zone"):
        rows += summarise(zd, ["delta_beta_fibroblast_canonical_minus_core", "canonical_pEMT_beta_pEMT",
                               "malignant_core_beta_pEMT"], f"HPV-negative, {zname}")
    summ = pd.DataFrame(rows)
    summ.to_csv(OUT / "simkin_summary.tsv", sep="\t", index=False)
    with pd.ExcelWriter(OUT / "Supplementary_Data_57.xlsx", engine="openpyxl") as xl:
        for name, df, title in [
            ("SD57_external_per_patient", per,
             "Supplementary Data 57. External Visium cohort (GSE268014, Simkin et al.): per-section models over "
             "spots called malignant by inferred copy number. Standardised coefficients of the canonical pEMT "
             "score, the malignant core and the stromal core on the fibroblast reference, the malignant pEMT "
             "reference and the inferred copy-number signal. Columns starting authors_refs repeat the model with "
             "the authors' own per-spot scores."),
            ("SD57b_external_summary", summ,
             "Supplementary Data 57b. Summary across patients of Supplementary Data 57, 57e and 57f: median, "
             "10,000-resample bootstrap 95% interval over patients, number of patients with a positive value and "
             "two-sided Wilcoxon signed-rank p."),
            ("SD57c_external_gene_sets", note,
             "Supplementary Data 57c. Gene sets of the external tissue test and the genes removed so that the "
             "references are disjoint by deposited symbol. The 24-gene check also addresses P3H2/LEPREL1."),
            ("SD57d_external_join_report", join,
             "Supplementary Data 57d. Join of the GEO count matrices to the authors' spot annotations for each "
             "section, with the number of spots, the number in the mask and eligibility."),
            ("SD57e_external_ranking", rank,
             "Supplementary Data 57e. Ranking of regions within each section: among pairs of regions with a clear "
             "difference in the malignant pEMT reference, the share ordered the other way by each score."),
            ("SD57f_external_zones", zones,
             "Supplementary Data 57f. The model of Supplementary Data 57 refitted within the authors' edge zone "
             "and core zones.")]:
            df.round(4).to_excel(xl, sheet_name=name, index=False, startrow=1)
            xl.sheets[name].cell(1, 1, title)
    pd.set_option("display.width", 220)
    print(join[["sample", "HPV", "n_metadata_spots", "n_joined", "n_masked", "status"]].to_string())
    print(summ.round(3).to_string())

    draw_external_figures(per,rank)

from statistics import median
from xml.etree import ElementTree as ET
SVG = "http://www.w3.org/2000/svg"
BLUE, ORANGE = "#0072B2", "#D55E00"

def el(parent, tag, **attrs):
    return ET.SubElement(parent, f"{{{SVG}}}{tag}", {k.replace("_","-"):str(v) for k,v in attrs.items()})
def txt(parent,x,y,value,size=7,anchor="middle",weight="normal"):
    el(parent,"text",x=x,y=y,font_family="Arial, sans-serif",font_size=size,text_anchor=anchor,font_weight=weight,fill="#171717").text=value
def line(p,x1,y1,x2,y2,colour,width=.65):
    return el(p,"line",x1=x1,y1=y1,x2=x2,y2=y2,stroke=colour,stroke_width=width)
def canvas(w,h):
    root=ET.Element(f"{{{SVG}}}svg",width=f"{w}pt",height=f"{h}pt",viewBox=f"0 0 {w} {h}")
    el(root,"rect",width=w,height=h,fill="white");return root
def save(root,path):
    ET.ElementTree(root).write(str(path),encoding="utf-8",xml_declaration=True)
ET.register_namespace("",SVG)
def paired(p,left,right,top,bot,data,ref,letter):
    h=bot-top
    def y(v):return top+(1-v)*h/1.2
    x0=left+0.24*(right-left);x1=right-0.20*(right-left)
    txt(p,left-17,top-8,letter,10,"start","bold")
    txt(p,(left+right)/2,top-8,"Fibroblast reference" if ref=="fibroblast" else "Malignant pEMT reference",8)
    for v in [0,.5,1]:
        line(p,left-2,y(v),left,y(v),"#222");txt(p,left-4,y(v)+2.3,f"{v:.1f}",6.5,"end")
    line(p,left,top,left,bot,"#222")
    line(p,left,y(0),right,y(0),"#aaa",.45).set("stroke-dasharray","2 2")
    vals=[(float(r["canonical_pEMT_beta_"+ref]),float(r["malignant_core_beta_"+ref])) for r in data]
    for a,b in vals:line(p,x0,y(a),x1,y(b),"#a4a4a4",.7)
    for x,vs,col,lbl in [(x0,[a for a,b in vals],BLUE,"Canonical"),(x1,[b for a,b in vals],ORANGE,"Malignant")]:
        for v in vs:el(p,"circle",cx=x,cy=y(v),r=2.0,fill=col)
        line(p,x-6,y(median(vs)),x+6,y(median(vs)),"black",1.4)
        txt(p,x,bot+9,lbl);txt(p,x,bot+17,"pEMT" if lbl=="Canonical" else "core")
    lab=el(p,"g",transform=f"translate({left-20},{(top+bot)/2}) rotate(-90)")
    txt(lab,0,0,"Adjusted coefficient",6.6)
def draw_external_figures(per,rank):
    pos=[x for x in per.to_dict("records") if x["HPV"]=="HPVpos"]
    neg=[x for x in rank.to_dict("records") if x["HPV"]=="HPVneg"]
    assert len(pos)==8 and len(neg)==15
    r=canvas(483,183)
    paired(r,30,129,34,139,pos,"fibroblast","a");paired(r,188,286,34,139,pos,"pEMT","b")
    left,right,top,bot=349,478,34,139
    txt(r,left-16,26,"c",10,"start","bold");txt(r,416,26,"Regional ranking",8)
    dd=[(float(row[s+"_discordant_fibroblast_"+k])*100) for row in neg for s in ["canonical_pEMT","malignant_core"] for k in ["similar","different"]]
    ymax=max(50,10*int(max(dd)//10+1))
    def y(v):return bot-(bot-top)*v/ymax
    for v in range(0,ymax+1,10):
        txt(r,left-4,y(v)+2,str(v),6,"end");line(r,left-2,y(v),left,y(v),"#222")
    line(r,left,top,left,bot,"#222");line(r,left,bot,right,bot,"#222")
    for i,k in enumerate(["similar","different"]):
        mid=left+35+i*60
        for off,s,c in [(-8,"canonical_pEMT",BLUE),(8,"malignant_core",ORANGE)]:
            vs=[float(row[s+"_discordant_fibroblast_"+k])*100 for row in neg]
            for j,v in enumerate(vs):el(r,"circle",cx=mid+off+(j%5-2)*1.45,cy=y(v),r=1.8,fill=c)
            line(r,mid+off-5,y(median(vs)),mid+off+5,y(median(vs)),"black",1.2)
        txt(r,mid,bot+11,k.capitalize())
    txt(r,416,bot+25,"Fibroblast reference of region pair",6.5)
    g=el(r,"g",transform="translate(330,87) rotate(-90)");txt(g,0,0,"Discordant region pairs (%)",6.6)
    for x,c,label in [(354,BLUE,"Canonical pEMT"),(418,ORANGE,"Malignant core")]:
        el(r,"circle",cx=x,cy=11,r=2,fill=c);txt(r,x+4,13,label,6,"start")
    save(r,OUT/"Supplementary_Figure_21.svg")
    primary=[row for row in per.to_dict("records") if row["HPV"]=="HPVneg"]
    assert len(primary)==15
    r=canvas(324,165)
    paired(r,30,130,28,130,primary,"fibroblast","e")
    paired(r,195,305,28,130,primary,"pEMT","f")
    save(r,OUT/"Figure_1ef_external_tissue.svg")

if __name__ == "__main__":
    main()
