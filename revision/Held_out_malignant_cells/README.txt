Held-out malignant-cell analysis (Additional file 3)

Use Python 3 with numpy, scipy, pandas, h5py and openpyxl. Keep heldout_malignant_cells.py, reference_sets.tsv, basal_centroids.tsv and hgnc_overlap_mask.tsv in the same directory. Analysis_plan.txt records the design, which was fixed before any association was calculated.

Run from a terminal with the three paths below set to your data and output directories.

python heldout_malignant_cells.py --cells PATH_TO_PROCESSED_SINGLE_CELL --choi PATH_TO_GSE181919 --out OUTPUT_DIRECTORY

The cells directory should contain the study's QC-filtered TISCH2 matrices in per-cohort subdirectories. The script selects one *malignant_fibroblast.h5ad file for each of GSE103322, GSE172577, GSE150430 and GSE162025. These H5ADs use the published pipeline's harmonised Patient and standard_cell_type fields (malignant and fibroblast_stromal) and log(1 + counts per 10,000) in X. The single-cell preparation pipeline is in the project repository at commit 3900e94. GSE103322 supplies the control-gene matching statistics. The Choi directory contains the GEO files GSE181919_UMI_counts.txt.gz and GSE181919_Barcode_metadata.txt.gz as deposited.

The fixed input gene lists reproduce Supplementary Data 57c. The centroid file is the TCGA HNSCC 728-gene subtype centroid table (GDC file a6d6c614-90dd-4870-9daf-47ade3fad506). The score uses the Basal column. The target excludes every centroid gene and all genes of the Puram pEMT list. hgnc_overlap_mask.tsv is a fixed HGNC crosswalk that applies this exclusion to current symbols, previous symbols and aliases, so P3H2 (previously LEPREL1) is excluded from the target. build_hgnc_mask.py rebuilds the mask from the HGNC complete-set TSV.

The script writes a detailed local Supplementary_Data_58.xlsx. Workbook conventions below describe this local file. The public workbook omits patient identifiers and gives cohort medians by matched panel and exclusion counts by cohort. Export its Patients and Summary sheets as tab-separated files with the column headers unchanged. With R and a Cairo-enabled PNG device, the following command reproduces Figure 1g,h.

Rscript plot_heldout_panels.R Patients.tsv Summary.tsv panels.png

Workbook conventions: Null_patient_correlations and Matched_panels use the same row order (1–1,000). Columns in Matched_panels identify the discovery core gene each sampled control matched. Correlations are within patient. Cohort estimates are unweighted patient medians. Panel upper-tail fractions compare the observed median with the matched-panel medians. Excluded_patients lists patients with some malignant cells but fewer than 50 eligible cells. Gene_variation records zero-variance genes, whose standardised contributions were set to zero.
