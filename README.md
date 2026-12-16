# pemt-hnscc

This repository accompanies the [Alkhatib et al. preprint](https://doi.org/10.64898/2026.10.09.757840) and the revised study, *Reducing fibroblast influence on partial EMT scores in head and neck squamous cell carcinoma*.

The partial EMT (pEMT) gene list of Puram et al. (2017) is divided by the cell type that expresses
each gene in single-cell data. A classifier trained on single-cell pseudobulks scores the malignant
pEMT state in bulk tumours. Both parts of the gene list are then tested against survival in four
bulk cohorts and against outcome under cetuximab in patients and patient-derived xenografts. The
scripts in `src/` generate the baseline analysis. The figure and table numbers in the baseline workflow refer to the earlier study version.

## Study results · V2.0

The [result archive](study_results/Alkhatib_pEMT_HNSCC_results.zip) contains all 61 workbooks and 206 worksheets. Use the [workbook guide](study_results/README.txt) to locate analyses and the [checksums](study_results/SHA256SUMS) to verify the downloads. Supplementary Data 57b reports the paired spatial estimates used in the abstract and Figure 1.

The authors’ original derived results are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [MIT licence](LICENSE) applies to the analysis code. Third-party materials remain subject to their source terms.

### Reproducing the analysis from the archived release

This release contains the analysis scripts, fixed inputs for the revised figures and all study result workbooks. For a full rerun, obtain the external reference files and source metadata described in [the data inventory](data/README.md) under their original terms. The [versioned analysis repository](https://github.com/GehadYoussef/pemt-hnscc/tree/5497faf665e083a0582015d2b87d1e33634658e4) documents the required project layout. The archive omits third-party reference collections and the original patient metadata. The paired spatial check below runs with the supplied files alone.

## Revised analyses

Start with the [revision instructions](revision/README.txt) for the current figures and supplementary tables. The [original analysis commit](https://github.com/GehadYoussef/pemt-hnscc/tree/3900e9475d8514c93a9e262dbb0229d5b03190bf) remains available for reproducibility. Use the revised scripts together with that baseline. The older [Zenodo software release](https://doi.org/10.5281/zenodo.23065629) predates the external pEMT controls.

To verify the primary paired contrasts, install Python and NumPy, then run the following commands from the repository root.

~~~sh
cd revision
python Survival_and_grouping/paired_summary.py
~~~

The script uses the included derived spatial coefficients. The full workflow also needs the source datasets listed in [the data inventory](data/README.md). No linked clinical records or licensed drug catalogues are distributed with the revision. Original derived result tables in the revision are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Third-party material retains its original terms.

## Repository layout

```text
config/                   parameters, random seeds, gene signatures, dataset registry
data/
  README.md               where to download every input
  references/             small public reference files used by the code (committed)
  raw/                    downloaded inputs (not committed)
  processed/              intermediate files written by the code (not committed)
src/
  pemt/                   shared functions: configuration, plotting style, survival helpers,
                          MLR-EMT, Firth logistic regression, published gene sets
  00_setup/               input check
  01_single_cell_qc/      import and quality control of the single-cell datasets
  02_multinomial_pemt_model/  training labels, pseudobulk mixtures, elastic-net classifier
  03_sc_classifier_validation/  classifier in the single-cell datasets, label-free recovery
  04_tcga_projection/     bulk cohorts: projection, EMT score panel, survival, meta-analysis
  05_wgcna/               co-expression network of TCGA-HNSC
  06_network_analysis/    network proximity and LINCS signature reversal
  07_depmap_broad_prism_validation/  cell-line drug sensitivity and CRISPR dependency
  09_gene_partition/      partition of the pEMT gene list by cell type and its replication
  10_cetuximab/           cetuximab-treated patients, xenografts and cell lines, MLR-EMT states
  11_composition_and_mechanism/  composition simulation, proteome, ligand-receptor analysis
  12_figures_and_tables/  combined figures and the supplementary workbook
  13_revision/            Hartung-Knapp pooling, Basal centroid, log-odds summary, Gavish meta-programmes,
                          BayesPrism deconvolution (optional, needs R), single-patient scoring,
                          xenograft Basal comparison, external partial EMT controls
run_all.sh, run_all.ps1   run every stage in order
```

`results/` is created when the code runs. Figures are written to `results/figures/` under the
names used in the baseline analysis (for example `Figure_6.png` and `Supplementary_Figure_8.png`), and the
supplementary tables to `results/tables/Supplementary_Data_1.xlsx`.

## Installation

Python 3.11 is required.

```bash
python -m venv .venv
source .venv/bin/activate        # on Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

The optional BayesPrism stage (`src/13_revision/06_bayesprism_deconvolution.R`) also needs R 4.4 and
the R package BayesPrism, installed from GitHub (https://github.com/Danko-Lab/BayesPrism), with the CRAN
packages data.table, Matrix, R.utils, snowfall, NMF, gplots and tidyestimate and the Bioconductor
packages scran and BiocParallel:

```r
install.packages(c("remotes", "BiocManager", "data.table", "Matrix", "R.utils", "snowfall", "NMF",
                   "gplots", "tidyestimate"))
BiocManager::install(c("scran", "BiocParallel"))
remotes::install_github("Danko-Lab/BayesPrism/BayesPrism")
```

The baseline results were produced with R 4.4.2, BayesPrism 2.2.3 (GitHub commit 1905205),
scran 1.32.0, BiocParallel 1.38.0, NMF 0.28, snowfall 1.84-6.3, gplots 3.3.0, data.table 1.16.4,
Matrix 1.7-1, R.utils 2.13.0 and tidyestimate 1.1.1.

## Data

All inputs are public except the DrugBank export, which requires a DrugBank licence.
`data/README.md` lists every file, its source and the path it must be saved under.
`python src/00_setup/00_check_inputs.py` reports which inputs are present.

## Running

```bash
bash run_all.sh                  # on Windows: .\run_all.ps1
```

The scripts run in the order listed in `run_all.sh`. Each script can also be run on its own once
the outputs it reads exist, for example:

```bash
python src/10_cetuximab/01_cetuximab_cohort.py
```

Five scripts need network access. `src/04_tcga_projection/00_prepare_cptac_rnaseq.py` downloads the
CPTAC-3 RNA-seq files from the GDC, `src/06_network_analysis/05_lincs_signature_reversal.py` and
`src/11_composition_and_mechanism/05_lincs_random_controls.py` query the SigCom LINCS API,
`src/13_revision/03_basal_centroid.py` downloads the TCGA 2015 subtype centroids and classification
matrix from the GDC, and `src/13_revision/05_gavish_meta_programmes.py` downloads Supplementary Table 2
of Gavish et al. 2023. Each download is kept under `data/raw/` and reused. All parameters and random
seeds are in `config/config.yaml`.

The last stage is optional. `src/13_revision/06_bayesprism_deconvolution.R` deconvolves TCGA-HNSC and
GSE65021 with BayesPrism, using GSE181919 as the single-cell reference, and
`src/13_revision/07_bayesprism_analysis.py` analyses the result. The TCGA-HNSC run takes about five
hours on about 20 cores (set the number with `--cores=N`, default 18). `run_all.sh` and `run_all.ps1`
run this stage only when `Rscript` and BayesPrism are installed, and otherwise print a message and skip
it.

## Figures and tables in the baseline analysis

| Item | Script |
|---|---|
| Figure 1 | `src/12_figures_and_tables/03_figure1_study_overview.py` |
| Figure 2 | `src/09_gene_partition/01_pemt_gene_partition.py` |
| Figure 3 | `src/03_sc_classifier_validation/03_validation_figure.py` |
| Figure 4 | `src/12_figures_and_tables/04_figure4_survival_and_scores.py` |
| Figure 5 | `src/04_tcga_projection/10_independent_validation.py` |
| Figure 6, Supplementary Fig. 8 | `src/10_cetuximab/01_cetuximab_cohort.py` |
| Figure 7 | `src/11_composition_and_mechanism/02_cptac_proteome_phospho.py` |
| Supplementary Fig. 1 | `src/09_gene_partition/03_tyler_tirosh_benchmark.py` |
| Supplementary Fig. 2 | `src/05_wgcna/02_run_wgcna.py` |
| Supplementary Fig. 3 | `src/05_wgcna/03_module_trait_correlations.py` |
| Supplementary Figs. 4 and 5 | `src/03_sc_classifier_validation/04_umap_figure.py` |
| Supplementary Fig. 6 | `src/02_multinomial_pemt_model/05_benchmark_classifiers.py` |
| Supplementary Fig. 7 | `src/03_sc_classifier_validation/05_label_free_embedding.py` |
| Supplementary Fig. 9 | `src/11_composition_and_mechanism/03_caf_tumour_ligand_receptor.py` |
| Supplementary Fig. 10 | `src/04_tcga_projection/09_external_cohorts.py` |
| Supplementary Figs. 11 and 15 | `src/12_figures_and_tables/02_combined_figures.py` |
| Supplementary Fig. 12 | `src/04_tcga_projection/11_subgroup_analysis.py` |
| Supplementary Fig. 13 | `src/06_network_analysis/05_lincs_signature_reversal.py` |
| Supplementary Fig. 14 | `src/07_depmap_broad_prism_validation/05_moa_permutation_test.py` |
| Supplementary Figs. 16 and 17 | `src/06_network_analysis/04_network_figures.py` |
| Supplementary Fig. 18 | `src/04_tcga_projection/08_clinical_associations.py` |
| Supplementary Tables S1 to S49 | `src/12_figures_and_tables/01_build_supplementary_tables.py`, `05_extend_supplementary_tables.py` and `06_number_supplementary_tables.py` |
| Hartung-Knapp pooling of the survival hazard ratios (`results/survival_meta_hk/`) | `src/13_revision/01_hartung_knapp_meta.py` |
| Malignant core and pEMT specificity with the canonical signature in GSE65021 (`results/cetuximab_cohort/GSE65021_core_vs_canonical.tsv`) | `src/13_revision/02_core_vs_canonical.py` |
| Basal centroid score in GSE65021 and TCGA-HNSC (`results/basal_centroid/`) | `src/13_revision/03_basal_centroid.py` |
| Saturation and log-odds summaries of pEMT specificity (`results/specificity_saturation/`) | `src/13_revision/04_saturation_logodds.py` |
| Gavish et al. 2023 meta-programmes and the Tyler and Tirosh availability record (`results/published_programmes/`) | `src/13_revision/05_gavish_meta_programmes.py` |
| Single-patient scoring of the Basal centroid score and the malignant core in GSE65021 (`results/single_patient/`) | `src/13_revision/08_single_patient_scoring.py` |
| Basal centroid score against the malignant core in the xenograft panels (`results/pdx_basal/`) | `src/13_revision/09_pdx_basal_centroid.py` |
| Mammary EMT clusters (Knutsen et al. 2023, via Sahoo et al. 2024) and the spatial partial EMT programme (Simkin et al. 2026) as external controls (`results/external_pemt_controls/`) | `src/13_revision/10_external_pemt_controls.py` |
| BayesPrism deconvolution of TCGA-HNSC and GSE65021 with GSE181919 as the reference (`results/bayesprism/`) | `src/13_revision/06_bayesprism_deconvolution.R` and `07_bayesprism_analysis.py` |

## Citation

Alkhatib DZR, Lunetto S, Chakraborty P, Jolly MK, Philpott MP, Biddle A, Youssef G, Han N. Malignant and stromal partial EMT programmes and cetuximab outcome in head and neck cancer. bioRxiv [preprint]. 2026. https://doi.org/10.64898/2026.10.09.757840

## Licence

The code is released under the MIT licence (see `LICENSE`). The reference files in
`data/references/` keep the terms of their sources, which are listed in `data/README.md`.
