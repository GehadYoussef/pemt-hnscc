"""Spatial check of the malignant and stromal cores in public Visium sections of HNSCC.

Inputs (public, GEO): GSE208253 (12 oral SCC sections, 10 patients), GSE181300 (8 sections, 2 patients)
and GSE252265 (8 tongue SCC sections, 8 patients), unpacked under the folder named by the environment
variable PEMT_SPATIAL (default data/spatial, relative to the working directory). Gene sets come from the
project repository tree named by PEMT_RELEASE (default data/release, read only).

Each spot is scored for the malignant core, the stromal core and the full Puram pEMT list (mean per-gene
z-score within the section), and for epithelial and fibroblast marker sets that share no gene with the
pEMT list. Spearman correlations are computed within each section, and sections are summarised per patient.

Outputs: spatial_results/spatial_section_correlations.tsv, spatial_patient_summary.tsv,
spatial_gene_sets.tsv, Supplementary_Fig_20.png and Supplementary_Data_56.xlsx.
"""
import gzip
import json
import os
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from PIL import Image
from scipy.stats import spearmanr, wilcoxon

HERE = Path(__file__).resolve().parent
DATA = Path(os.environ.get("PEMT_SPATIAL", "data/spatial"))
REL = Path(os.environ.get("PEMT_RELEASE", "data/release"))  # project repository tree, read only
OUT = HERE / "spatial_results"
OUT.mkdir(exist_ok=True)
MIN_UMI = 500

CEN = pd.read_csv(REL / "data/raw/tcga2015_subtype_centroids/classification_centroid_728genes.txt",
                  sep="\t", index_col=0)

# GSE208253 section to patient, from Supplementary Table 1 of Arora et al. (Nat Commun 2023, 14:5029):
# 12 sections from 10 patients. GEO sample_N is section SN of that table.
ARORA_PATIENT = {"s1": "P1", "s2": "P2", "s3": "P3", "s4": "P4", "s5": "P5", "s6": "P6", "s7": "P7", "s8": "P7",
                 "s9": "P8", "s10": "P8", "s11": "P9", "s12": "P10"}

EPITHELIAL = ["KRT5", "KRT14", "KRT6A", "KRT17", "SFN", "PKP1", "TP63", "S100A2"]
FIBROBLAST = ["DCN", "LUM", "COL1A2", "COL3A1", "COL6A3", "PDGFRB", "FAP", "POSTN", "FBLN1", "SFRP2"]


def gene_sets():
    arms = pd.read_csv(REL / "results/arm_scores/arm_gene_sets.tsv", sep="\t").set_index("score")["genes"]
    pemt = [l.strip() for l in (REL / "config/signatures/puram_pemt.txt").read_text().splitlines()
            if l.strip() and not l.startswith("#")]
    assert len(pemt) == 100, len(pemt)
    sets = {"malignant_core": arms["malignant_arm_core"].split(", "),
            "stromal_core": arms["stromal_arm_core"].split(", "),
            "pEMT_full_list": pemt,
            "epithelial_markers": EPITHELIAL,
            "fibroblast_markers": FIBROBLAST}
    clash = (set(EPITHELIAL) | set(FIBROBLAST)) & set(pemt)
    assert not clash, f"marker genes in the pEMT list: {clash}"
    return sets


def excluded(sets):
    """Genes left out of every centroid score: the pEMT list and the epithelial and fibroblast markers."""
    return set(sets["pEMT_full_list"]) | set(EPITHELIAL) | set(FIBROBLAST)


def read_h5(path):
    with h5py.File(path, "r") as f:
        m = f["matrix"]
        X = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:]).T.tocsr()
        bc = [b.decode() for b in m["barcodes"][:]]
        genes = [g.decode() for g in m["features/name"][:]]
    return X, bc, genes


def sections():
    """Yield dataset, section, patient, counts (spots x genes), barcodes, genes, files for the map."""
    d = DATA / "GSE208253"
    for h in sorted(d.glob("*_filtered_feature_bc_matrix.h5"), key=lambda p: int(p.name.split("_s")[1].split("_")[0])):
        stem = h.name.replace("_filtered_feature_bc_matrix.h5", "")
        s = stem.split("_")[1]
        X, bc, genes = read_h5(h)
        yield "GSE208253", s, f"GSE208253_{ARORA_PATIENT[s]}", X, bc, genes, (d, stem)
    d = DATA / "GSE181300"
    patient = {"HNSCC201125T04": 1, "HNSCC201125T05": 1, "HNSCC201125T07": 1, "HNSCC201125T10": 1,
               "P210325T1": 2, "P210325T3": 2, "P210325T5": 2, "P210325T6": 2}
    for h in sorted(d.glob("*_filtered_feature_bc_matrix.h5")):
        s = h.name.replace("_filtered_feature_bc_matrix.h5", "").split("_", 1)[1]
        X, bc, genes = read_h5(h)
        yield "GSE181300", s, f"GSE181300_P{patient[s]}", X, bc, genes, None
    d = DATA / "GSE252265"
    X, bc, genes = read_h5(d / "GSE252265_filtered_feature_bc_matrix.h5")
    libs = pd.read_csv(d / "GSE252265_aggregation.csv.gz")["library_id"].tolist()
    suffix = np.array([int(b.split("-")[1]) for b in bc])
    for i, lib in enumerate(libs, start=1):
        keep = np.where(suffix == i)[0]
        yield "GSE252265", lib, f"GSE252265_{lib}", X[keep], [bc[j] for j in keep], genes, None


def score_section(X, genes, sets):
    """log1p counts per 10,000, then the mean per-gene z-score of each set across the spots of the section."""
    total = np.asarray(X.sum(axis=1)).ravel()
    keep = total >= MIN_UMI
    X, total = X[keep], total[keep]
    idx = {}
    for i, g in enumerate(genes):
        idx.setdefault(g, i)
    scores, used = {}, {}
    for name, gs in sets.items():
        cols = [idx[g] for g in gs if g in idx]
        sub = np.log1p(X[:, cols].toarray() / total[:, None] * 1e4)
        ok = sub.std(axis=0) > 0
        sub = sub[:, ok]
        z = (sub - sub.mean(axis=0)) / sub.std(axis=0)
        scores[name] = z.mean(axis=1)
        used[name] = int(ok.sum())
    sc = pd.DataFrame(scores)
    # Subtype centroid scores: Pearson correlation of each spot with each TCGA centroid, over centroid genes
    # outside the pEMT list and the two marker sets that are detected in at least 5% of spots. Genes are mean-centred across spots
    # (the median of a sparse gene is zero, so the median-centring used for bulk cohorts does not apply).
    cg = [g for g in CEN.index if g in idx and g not in excluded(sets)]
    sub = X[:, [idx[g] for g in cg]].toarray()
    det = (sub > 0).mean(axis=0) >= 0.05
    cg = [g for g, d in zip(cg, det) if d]
    sub = np.log1p(sub[:, det] / total[:, None] * 1e4)
    sub = sub - sub.mean(axis=0)
    sub = sub - sub.mean(axis=1, keepdims=True)
    sub /= np.linalg.norm(sub, axis=1, keepdims=True)
    for k in ("Basal", "Mesenchymal"):
        c = CEN.loc[cg, k].to_numpy()
        c = (c - c.mean()) / np.linalg.norm(c - c.mean())
        sc[f"{k}_centroid"] = sub @ c
    used["centroid"] = len(cg)
    return sc, used, keep


PAIRS = [("malignant_core", "epithelial_markers"), ("malignant_core", "fibroblast_markers"),
         ("stromal_core", "epithelial_markers"), ("stromal_core", "fibroblast_markers"),
         ("pEMT_full_list", "epithelial_markers"), ("pEMT_full_list", "fibroblast_markers"),
         ("malignant_core", "stromal_core"), ("epithelial_markers", "fibroblast_markers"),
         ("Basal_centroid", "epithelial_markers"), ("Basal_centroid", "fibroblast_markers"),
         ("Mesenchymal_centroid", "epithelial_markers"), ("Mesenchymal_centroid", "fibroblast_markers"),
         ("Basal_centroid", "malignant_core"), ("Basal_centroid", "stromal_core")]


def single_cell(sets):
    """Cell of origin of the centroid genes, and the Basal score across malignant-only pseudobulks."""
    import anndata as ad
    pemt = set(sets["pEMT_full_list"])
    rows, pb = [], None
    for name, f in [("GSE103322", "HNSC_GSE103322/HNSC_GSE103322.h5ad"), ("GSE150321", "LSCC_GSE150321/LSCC_GSE150321.h5ad")]:
        a = ad.read_h5ad(REL / "data/processed/single_cell" / f)
        major = a.obs["Celltype (major-lineage)"].astype(str)
        mal, caf = major.eq("Malignant").values, major.isin(["Fibroblasts", "Myofibroblasts"]).values
        genes = [g for g in CEN.index if g in a.var_names]
        X = np.expm1(a[:, genes].X.toarray() if sp.issparse(a.X) else np.asarray(a[:, genes].X))  # linear CP10K
        m, c = X[mal].mean(axis=0), X[caf].mean(axis=0)
        ok = (m + c) > 0
        share = pd.Series(m[ok] / (m[ok] + c[ok]), index=np.array(genes)[ok])
        for k in CEN.columns:
            top = CEN.loc[share.index, k].sort_values(ascending=False).index[:100]
            top_np = [g for g in CEN.loc[[g for g in share.index if g not in excluded(sets)], k]
                      .sort_values(ascending=False).index[:100]]
            rho, p = spearmanr(CEN.loc[share.index, k], share)
            rows.append({"dataset": name, "centroid": k, "n_malignant_cells": int(mal.sum()),
                         "n_fibroblasts": int(caf.sum()), "n_centroid_genes_detected": len(share),
                         "top100_n_malignant_side": int((share[top] > 0.5).sum()),
                         "top100_median_malignant_share": share[top].median(),
                         "top100_without_pEMT_and_marker_genes_n_malignant_side": int((share[top_np] > 0.5).sum()),
                         "rho_centroid_value_vs_malignant_share": rho, "p_rho": p})
        if name == "GSE103322":
            # Pool records with the same numeric identifier across source prefixes.
            num = a.obs["Patient"].astype(str).str.extract(r"(\d+)$")[0].values
            site = a.obs["Source"].astype(str).values
            allg = list(a.var_names)
            XA = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
            excl = excluded(sets)

            def profiles(groups):
                prof = {}
                for g_ in sorted(set(groups[mal]), key=str):
                    sel = mal & (groups == g_)
                    if g_ is not None and sel.sum() >= 20:
                        lin = XA[sel].copy()
                        lin.data = np.expm1(lin.data)
                        prof[g_] = (np.log2(np.asarray(lin.sum(axis=0)).ravel() / sel.sum() + 1), int(sel.sum()))
                E = pd.DataFrame({k: v[0] for k, v in prof.items()}, index=allg)
                cg = [g for g in CEN.index if g in E.index and g not in excl]
                x = E.loc[cg].sub(E.loc[cg].median(axis=1), axis=0)
                d = pd.DataFrame({"profile": E.columns, "n_malignant_cells": [prof[k][1] for k in E.columns]})
                for k in ("Basal", "Mesenchymal"):
                    d[f"{k}_centroid"] = x.corrwith(CEN.loc[cg, k]).values
                for s in ("malignant_core", "stromal_core"):
                    gs = [g for g in sets[s] if g in E.index and E.loc[g].std() > 0]
                    z = E.loc[gs].sub(E.loc[gs].mean(axis=1), axis=0).div(E.loc[gs].std(axis=1), axis=0)
                    d[s] = z.mean().values
                return d, len(cg)

            def corrs(d, unit):
                out = []
                for a_, b_ in [("Basal_centroid", "malignant_core"), ("Basal_centroid", "stromal_core"),
                               ("Mesenchymal_centroid", "malignant_core"), ("malignant_core", "stromal_core")]:
                    r_, p_ = spearmanr(d[a_], d[b_])
                    out.append({"unit": unit, "n": len(d), "pair": f"{a_} vs {b_}", "spearman_rho": r_, "p": p_})
                return out

            by_patient, ncg = profiles(np.array(["MEEI" + n for n in num], dtype=object))
            primary = np.where(site == "Tumor", np.array(["MEEI" + n for n in num], dtype=object), None)
            by_primary, _ = profiles(primary)
            by_site, _ = profiles(np.array([f"MEEI{n}_{s}" for n, s in zip(num, site)], dtype=object))
            by_patient.insert(0, "unit", "patient, all malignant cells")
            by_primary.insert(0, "unit", "patient, primary tumour only")
            by_site.insert(0, "unit", "patient and site")
            pb = pd.concat([by_patient, by_primary, by_site], ignore_index=True)
            pbc = pd.DataFrame(corrs(by_patient, "patient, all malignant cells")
                               + corrs(by_primary, "patient, primary tumour only")
                               + corrs(by_site, "patient and site (not independent)"))
            pb.attrs["n_centroid_genes"] = ncg
    cell = pd.DataFrame(rows)
    cell.to_csv(OUT / "centroid_genes_by_cell.tsv", sep="\t", index=False)
    pb.to_csv(OUT / "basal_within_malignant_pseudobulks.tsv", sep="\t", index=False)
    pbc.to_csv(OUT / "basal_within_malignant_correlations.tsv", sep="\t", index=False)
    print(cell.round(3).to_string()); print(pbc.round(3).to_string()); print("centroid genes", pb.attrs)
    return cell, pb, pbc


def main():
    sets = gene_sets()
    rows, maps = [], {}
    for ds, sec, pat, X, bc, genes, files in sections():
        sc, used, keep = score_section(X, genes, sets)
        r = {"dataset": ds, "section": sec, "patient": pat, "n_spots": len(sc),
             **{f"n_genes_{k}": v for k, v in used.items()}}
        for a, b in PAIRS:
            r[f"rho_{a}__{b}"] = spearmanr(sc[a], sc[b])[0]
        # tumour-rich spots: epithelial marker score above and fibroblast marker score below the section median
        tr = (sc["epithelial_markers"] > sc["epithelial_markers"].median()) & \
             (sc["fibroblast_markers"] < sc["fibroblast_markers"].median())
        r["n_tumour_rich_spots"] = int(tr.sum())
        r["rho_tumour_rich_Basal_centroid__malignant_core"] = spearmanr(sc.loc[tr, "Basal_centroid"],
                                                                       sc.loc[tr, "malignant_core"])[0]
        rows.append(r)
        if files is not None:
            maps[sec] = (sc, [b for b, k in zip(bc, keep) if k], files)
        print(ds, sec, len(sc), {k: round(v, 2) for k, v in r.items() if k.startswith("rho_")})
    res = pd.DataFrame(rows)
    res.to_csv(OUT / "spatial_section_correlations.tsv", sep="\t", index=False)

    rho = [c for c in res.columns if c.startswith("rho_")]
    pat = res.groupby(["dataset", "patient"], sort=False)[rho].mean().reset_index()
    summ = []
    for c in rho:
        v = pat[c].to_numpy()
        summ.append({"correlation": c[4:].replace("__", " vs "), "n_patients": len(v), "n_sections": len(res),
                     "median_rho": np.median(v), "min_rho": v.min(), "max_rho": v.max(),
                     "n_patients_positive": int((v > 0).sum()),
                     "p_wilcoxon_signed_rank": wilcoxon(v)[1]})
    for a, b, lab in [("rho_Basal_centroid__epithelial_markers", "rho_Basal_centroid__fibroblast_markers",
                       "Basal centroid: epithelial minus fibroblast"),
                      ("rho_malignant_core__epithelial_markers", "rho_malignant_core__fibroblast_markers",
                       "malignant core: epithelial minus fibroblast"),
                      ("rho_stromal_core__fibroblast_markers", "rho_stromal_core__epithelial_markers",
                       "stromal core: fibroblast minus epithelial")]:
        v = (pat[a] - pat[b]).to_numpy()
        summ.append({"correlation": lab, "n_patients": len(v), "n_sections": len(res), "median_rho": np.median(v),
                     "min_rho": v.min(), "max_rho": v.max(), "n_patients_positive": int((v > 0).sum()),
                     "p_wilcoxon_signed_rank": wilcoxon(v)[1]})
    summ = pd.DataFrame(summ)
    summ.to_csv(OUT / "spatial_patient_summary.tsv", sep="\t", index=False)
    gs = pd.DataFrame([{"set": k, "n_genes": len(v), "genes": ", ".join(v)} for k, v in sets.items()])
    gs.to_csv(OUT / "spatial_gene_sets.tsv", sep="\t", index=False)
    print(summ.round(3).to_string())

    # ---- workbook
    sc_tabs = single_cell(sets)
    with pd.ExcelWriter(OUT / "Supplementary_Data_56.xlsx", engine="openpyxl") as xl:
        for name, df, title in [
            ("SD56_spatial_sections", res.drop(columns=["contrast"], errors="ignore"),
             "Supplementary Data 56. Visium sections of HNSCC (GSE208253, GSE181300, GSE252265): Spearman "
             "correlation across spots, within each section, between the malignant core, the stromal core, the "
             "full Puram pEMT list, the Basal and Mesenchymal centroid scores (TCGA centroids without the pEMT "
             "genes and the marker genes) and epithelial and fibroblast marker scores. Spots with fewer than 500 transcripts were "
             "excluded. Tumour-rich spots have an epithelial marker score above and a fibroblast marker score "
             "below the section median."),
            ("SD56b_spatial_patients", summ,
             "Supplementary Data 56b. The correlations of Supplementary Data 56 averaged within patient and "
             "summarised across the 20 patients, with a two-sided Wilcoxon signed-rank test against zero."),
            ("SD56c_spatial_gene_sets", gs,
             "Supplementary Data 56c. Gene sets scored in the spatial analysis. The marker sets share no gene "
             "with the Puram pEMT list."),
            ("SD56d_centroid_genes_by_cell", sc_tabs[0],
             "Supplementary Data 56d. Single-cell origin of the subtype centroid genes: for the 100 genes with "
             "the largest value in each TCGA centroid, the malignant share of mean expression per cell "
             "(malignant cells against fibroblasts) in GSE103322 and GSE150321, and the Spearman correlation "
             "between centroid value and malignant share across all centroid genes detected."),
            ("SD56e_basal_within_malignant", sc_tabs[1],
             "Supplementary Data 56e. GSE103322: malignant-cell pseudobulks with at least 20 malignant cells, built "
             "per patient from all malignant cells, per patient from primary-tumour cells only, and per patient "
             "and site, scored for the Basal and Mesenchymal centroids (without the pEMT and marker genes), the "
             "malignant core and the stromal core."),
            ("SD56f_basal_within_malig_rho", sc_tabs[2],
             "Supplementary Data 56f. Spearman correlations between the scores of Supplementary Data 56e, for "
             "each unit of analysis. The patient is the independent unit. Profiles per patient and site include "
             "matched primary and nodal samples and are shown for description only.")]:
            df.round(4).to_excel(xl, sheet_name=name, index=False, startrow=1)
            xl.sheets[name].cell(1, 1, title)

    # ---- figure
    col = {"GSE208253": "#0072B2", "GSE181300": "#D55E00", "GSE252265": "#009E73"}
    ex = res[res.dataset == "GSE208253"].copy()
    ex["contrast"] = ex["rho_malignant_core__epithelial_markers"] - ex["rho_malignant_core__fibroblast_markers"]
    sec = ex.sort_values("contrast").iloc[len(ex) // 2]["section"]  # upper middle section (seventh of 12 in ascending order)
    sc, bcs, (d, stem) = maps[sec]
    pos = pd.read_csv(d / f"{stem}_tissue_positions_list.csv.gz", header=None, index_col=0)
    sf = json.loads(gzip.open(d / f"{stem}_scalefactors_json.json.gz").read())["tissue_hires_scalef"]
    img = np.asarray(Image.open(gzip.open(d / f"{stem}_tissue_hires_image.png.gz")))
    xy = pos.loc[bcs, [5, 4]].to_numpy() * sf
    pad = 40
    x0, x1 = max(xy[:, 0].min() - pad, 0), min(xy[:, 0].max() + pad, img.shape[1])
    y0, y1 = max(xy[:, 1].min() - pad, 0), min(xy[:, 1].max() + pad, img.shape[0])

    plt.rcParams.update({"font.family": "Arial", "font.size": 8})
    fig = plt.figure(figsize=(7.2, 6.6))
    g = fig.add_gridspec(2, 3, height_ratios=[1, 1.05], hspace=0.32, wspace=0.12)
    panels = [("a", None, "H&E"), ("b", "malignant_core", "Malignant core"), ("c", "stromal_core", "Stromal core")]
    for i, (lab, key, title) in enumerate(panels):
        ax = fig.add_subplot(g[0, i])
        ax.imshow(img, alpha=1.0 if key is None else 0.25)
        if key is not None:
            v = sc[key].to_numpy()
            lim = np.percentile(np.abs(v), 98)
            m = ax.scatter(xy[:, 0], xy[:, 1], c=v, s=5, cmap="RdBu_r", vmin=-lim, vmax=lim, linewidths=0)
            cb = fig.colorbar(m, ax=ax, orientation="horizontal", fraction=0.045, pad=0.03)
            cb.set_label("mean z-score", fontsize=7)
            cb.ax.tick_params(labelsize=6)
        else:
            cb = fig.colorbar(plt.cm.ScalarMappable(), ax=ax, orientation="horizontal", fraction=0.045, pad=0.03)
            cb.ax.set_visible(False)  # keeps panel a the same size as b and c
        ax.set_xlim(x0, x1)
        ax.set_ylim(y1, y0)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(title, fontsize=8)
        ax.text(-0.02, 1.06, lab, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom", ha="right")
    ax = fig.add_subplot(g[1, :])
    groups = [("malignant_core", "Malignant core"), ("stromal_core", "Stromal core"),
              ("pEMT_full_list", "Full pEMT list"), ("Basal_centroid", "Basal centroid"),
              ("Mesenchymal_centroid", "Mesenchymal centroid")]
    rng = np.random.default_rng(0)
    for j, (s, _) in enumerate(groups):
        for off, mk, face in ((-0.2, "epithelial_markers", True), (0.2, "fibroblast_markers", False)):
            c = f"rho_{s}__{mk}"
            for ds, sub in res.groupby("dataset", sort=False):
                ax.scatter(j + off + rng.uniform(-0.1, 0.1, len(sub)), sub[c], s=15, alpha=0.9,
                           facecolors=col[ds] if face else "none", edgecolors=col[ds], linewidths=0.8,
                           label=ds if (j == 0 and face) else None)
            ax.plot([j + off - 0.15, j + off + 0.15], [pat[c].median()] * 2, color="black", lw=1.4)
    ax.scatter([], [], s=15, facecolors="grey", edgecolors="grey", label="against epithelial markers")
    ax.scatter([], [], s=15, facecolors="none", edgecolors="grey", label="against fibroblast markers")
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([g[1] for g in groups], fontsize=7.5)
    ax.axhline(0, color="grey", lw=0.6, ls="--")
    ax.set_ylabel("Spearman correlation across spots, per section")
    ax.set_ylim(-1, 1)
    ax.legend(frameon=False, fontsize=6.5, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=5,
              columnspacing=1.0, handletextpad=0.2)
    ax.spines[["top", "right"]].set_visible(False)
    ax.text(-0.06, 1.1, "d", transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom", ha="right")
    fig.savefig(OUT / "Supplementary_Fig_20.png", dpi=300, bbox_inches="tight")
    print("example section", sec, "wrote", OUT)


if __name__ == "__main__":
    main()
