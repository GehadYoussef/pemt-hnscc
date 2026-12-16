A 12-gene signature tracks partial EMT with less fibroblast influence in head and neck squamous cell carcinoma

Revised analyses and supporting files (Additional file 3)

Start with the scripts and fixed gene lists in this archive. Supplementary Data 57b is the source for the paired estimates in the abstract and Fig. 1e, f. To check these estimates without downloading tissue data, install Python and NumPy, then run the following command from the unzipped archive.

python Survival_and_grouping/paired_summary.py

This writes recomputed_spatial_summary.csv beside the script. The first HPV-negative fibroblast contrast for the full signature minus the core is 0.2908 (95% interval 0.1987 to 0.5142). For the malignant pEMT reference it is -0.0079 (-0.0424 to 0.0600). The coefficients use arbitrary section numbers that preserve the order of resampling. The script calculates the median of within-section differences. Use it with spatial_coefficients.csv for an arithmetic check, or start with the Visium matrices below to refit the model.

Source data and analysis versions

The project README at the original commit describes an earlier manuscript version. Its submission wording and figure numbering are historical. Use this directory for the revised analysis, figure numbering and input reconstruction. The baseline analysis runs from the project root. The commands in this guide start in the revision directory or in a standalone extraction of Additional file 3.

The scripts use Python 3.11 or 3.12 and R 4.4.2. The project provides shell and PowerShell launchers. Follow the baseline requirements and the individual analysis guides. The revised plotting scripts use R with Cairo and the survival package. Use the supplied fixed inputs unless you are regenerating them from the cited sources.

The MIT licence applies to the authors' code. Original derived result tables are available under CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). These terms do not extend to third-party material. Source data, fixed lists derived from external resources and licensed inputs remain subject to the respective source terms.

Base project at commit 3900e9475d8514c93a9e262dbb0229d5b03190bf
https://github.com/GehadYoussef/pemt-hnscc/tree/3900e9475d8514c93a9e262dbb0229d5b03190bf

The earlier Zenodo release V1.0 (https://doi.org/10.5281/zenodo.23065629) predates the external pEMT controls. Follow the figure numbering in this archive. PROJECT denotes a local copy of the pinned project with the required inputs and generated outputs. Obtain source data under their applicable terms. Follow the project setup instructions and use run_all.sh or run_all.ps1 to generate the required results locally. Generated results and controlled or licensed source files are separate from the code. The DrugBank export used for the network analysis requires separate access from DrugBank (https://go.drugbank.com/releases/latest). Consult the source terms for STITCH 5 (https://stitch-db.org/) before reusing its associations.

Software 2 reads the ordered lists in Held_out_malignant_cells/reference_sets.tsv, corresponding to Supplementary Data 57c. These lists can also be traced to the project analyses. After preparing the gene partition, classifier outputs and external controls inputs, src/10_cetuximab/05_direct_arm_scores.py produces results/arm_scores/arm_gene_sets.tsv and src/13_revision/10_external_pemt_controls.py produces results/external_pemt_controls/gene_sets.tsv.

Local working files

Additional file 2 gives summary statistics for clinical and pathology variables, derived estimates without source identifiers and group summaries of proximity results. The analysis scripts generate more detailed local tables. Keep working files under the original data-use conditions. Use separate output directories to avoid overwriting the public tables.

For Fig. 4, Fig. 6 and Supplementary Fig. 8, run the following command from this directory once the corresponding results exist.

python rebuild_plot_inputs.py PROJECT

The script creates tcga.tsv and patients.tsv under Figures_1_4_6/input, and km2.csv and km3.csv under Survival_and_grouping. The Kaplan-Meier plotting files use four decimal places. Run patient_check.py as described below to prepare the other two local inputs for Fig. 3 and Supplementary Fig. 6.

To make the detailed workbooks used for the pathology and cell analyses, follow the folder instructions in this order.

1. Held_out_malignant_cells generates local Supplementary_Data_58.xlsx. Use it in Budding_comparison for Supplementary Data 61.
2. Histological_budding generates local Supplementary_Data_59.xlsx. Use it in Budding_head_to_head to generate local Supplementary_Data_60.xlsx and draw Fig. 7.
3. Use those local workbooks for any export that needs a patient key, an individual pathology observation or a complete paired profile. Folder instructions describe the local outputs.

Revised supplementary figures

Use R 4.4.2 with Cairo graphics and the survival package. Run these commands in the unzipped software directory. Substitute the path of the generated results directory for PROJECT/results and a local output folder for OUT. The selected plot numbers are optional. With no selection the script attempts all five.

Rscript --vanilla supplementary_plots.R PROJECT/results OUT 4 7 9 10
Rscript --vanilla supplementary_plots.R PROJECT/results OUT 17

Figure 4 uses sc_classifier_validation/per_cell_emt_scores_*.tsv. Its two consecutive pages use sf4a.png and sf4b.png. Figure 7 uses tyler_tirosh/tcga_scores_with_tyler_tirosh.tsv. Figure 9 uses tcga_projection/tcga_master_trait_table.tsv and cox_multivariable_M2.tsv from the same folder. The TCGA Cox coefficient in this plot is per unit of pEMT specificity. The pooled model in main Fig. 4 reports hazard ratios per standard deviation.

Figure 10 uses the supplied Survival_and_grouping/subgroups.csv and can be drawn alone with an existing directory as the first argument. Figure 17 requires locally generated drug_proximity_drugbank_seeds.tsv files for canonical_pEMT, pEMT_axis and classifier_pEMT_high under network_analysis. Use licensed sources for this step. The other plots do not require the network data. Do not include working clinical or licensed catalogue files in the public archive.

Contents

Supplementary_Software_1_spatial_analysis.py. Malignant and stromal cores in the Visium sections of GSE208253, GSE181300 and GSE252265 (Supplementary Fig. 20 and Supplementary Data 56).
Supplementary_Software_2_external_tissue_test.py. External tissue test in the Visium sections of GSE268014 (Fig. 1e, f, Supplementary Fig. 21 and Supplementary Data 57).
Held_out_malignant_cells. Held-out malignant-cell analysis (Fig. 1g, h and Supplementary Data 58), with the fixed gene lists, Basal centroid and HGNC overlap mask used by several folders.
Histological_budding. Pathology-defined tumour budding in GSE300414 and TCGA-HNSC (Figure 7 and Supplementary Data 59).
Budding_head_to_head. The 12-gene core and the 28-gene budding signature compared against histological budding (Figure 7 and Supplementary Data 60).
Budding_comparison. The 12-gene core and the 28-gene budding signature compared in tissue and malignant cells (Supplementary Fig. 22 and Supplementary Data 61).
Survival_and_grouping. Survival estimates, patient grouping and the common-reference spatial comparison (Figure 3, Supplementary Figs. 6, 8 and 23, and inputs for Supplementary Fig. 10), with derived estimates.

Figures_1_4_6 and Figures_2_5 contain the plotting code and summary inputs for these figures. See the README.txt in each folder. Figure 3 uses Survival_and_grouping/discovery_figure.R.

Supplementary Software 1 and 2

Set the PEMT_SPATIAL environment variable for both scripts. Software 1 also needs PEMT_RELEASE. PEMT_SPATIAL is the folder of unpacked GEO Visium data, with subfolders GSE208253, GSE181300 and GSE252265 for Software 1 and simkin/visium and simkin/metadata for Software 2. The metadata folder holds merged_metadata_Extend.rds and samples_metadata.rds from the Simkin et al. Spatial.HNSCC GitHub repository. For Software 1, PEMT_RELEASE is the prepared project directory, which supplies the gene sets, the subtype centroids and the processed single-cell files. The defaults are data/spatial and data/release, relative to the working directory. Results are written to spatial_results and simkin_results beside the scripts. Python packages: numpy, pandas, scipy, matplotlib, h5py, Pillow and anndata for Software 1, and numpy, pandas, scipy, matplotlib and pyreadr for Software 2. Install openpyxl for Excel output.

python Supplementary_Software_1_spatial_analysis.py
python Supplementary_Software_2_external_tissue_test.py

Survival_and_grouping

Run the following commands from Survival_and_grouping. Substitute for PROJECT the path to a local copy of the project repository, including its results and data folders. R 4.4.2 with survival and Python with numpy, pandas, scipy, h5py, scikit-learn and threadpoolctl were used. The figure scripts use base R.

Rscript --vanilla refit.R PROJECT/results
Rscript --vanilla sensitivity.R PROJECT/results
Rscript --vanilla time_varying.R PROJECT/results
Rscript --vanilla survival_panel.R

refit.R reads cohort scores, arm scores, log-odds summaries and GEO series matrices. It requires the tcga_projection, arm_scores and specificity_saturation result folders and the GSE41613 and GSE65858 series matrices under PROJECT/data/raw/external_cohorts. It recovers the four recorded age bands of GSE41613 and checks the documented HPV16 DNA and RNA indicator of GSE65858. estimates.csv holds the cohort models and Schoenfeld diagnostics. pooled.csv holds the pooled estimates, with k - 1 degrees of freedom for the Hartung-Knapp intervals. For the main estimates, filter to model adjusted, months 0, pooling random and cohort_left_out none.

sensitivity.R writes survival_sensitivity.csv and pooled_sensitivity.csv. Scenario age_bands is the primary analysis. Scenario as_archived uses the age coding of the deposited derived score table, in which the six GSE41613 patients aged 19 to 39 years have no age value and so drop out of the adjusted models. age_proxy replaces each age band by a representative age, and age_stratified stratifies the model by age band. unknown_HPV_category codes unresolved GSE65858 HPV16 results as a separate category. strict_HPV omits patients with unresolved results. missing_HPV16_excluded omits unresolved results except those with another HPV type. time_varying.R uses the derived GSE41613 score table and assigns its six blank age fields to the 19 to 39 band, which sensitivity.R checks against the series matrix. survival_panel.R writes leave_one_out.csv and the pooled forest plot. Run refit.R first.

python patient_check.py PROJECT
Rscript --vanilla discovery_figure.R PROJECT
Rscript --vanilla suppfig.R

patient_check.py uses the labelled GSE103322 h5ad file, the patient table, the signature definitions, the classifier coefficients and the pseudobulk probabilities from the project repository. It writes regrouped_profiles.csv, in which cells are grouped by lineage, patient and, for malignant cells, site, and grouped_validation.csv, which holds the leave-one-patient-out prediction of the expression labels. Only six patients have both expression labels. discovery_figure.R draws Figure 3. suppfig.R draws Supplementary Figs. 6 and 8 from grouped_validation.csv, estimates.csv, km2.csv and km3.csv. Use supplementary_plots.R for Supplementary Fig. 10. The subgroup estimates come from Supplementary Data 21. Run rebuild_plot_inputs.py from the archive root to reconstruct km2.csv and km3.csv from the external cohort results before plotting.

Rscript --vanilla ../Budding_comparison/export_annotations.R RDS_FOLDER ANNOTATION_FOLDER
python spatial_check.py VISIUM_FOLDER ANNOTATION_FOLDER
Rscript --vanilla spatial_figure.R

Use the GSE268014 matrices and the published spot metadata of Simkin et al. spatial_check.py also reads Held_out_malignant_cells/reference_sets.tsv and Budding_head_to_head/TBS28.txt from this archive. In spatial_coefficients.csv and spatial_summary.csv, reference "original" is the 28-gene malignant pEMT reference of Fig. 1e, f and reference "common" is the 24-gene reference that also excludes the budding signature genes and P3H2. spatial_summary.csv reports comparator minus core. Reverse the sign and the confidence bounds to express core minus budding signature. For the four signed full-minus-core comparisons against the original references, paired_summary.py replays the primary resampling sequence with seed 20261203, including prior draws for each stratum. The remaining comparisons, including the 24-gene sensitivity analysis, use seed 20261212. All intervals use 10,000 patient resamples. spatial_figure.R draws Supplementary Fig. 23.
