Reproducing Figures 1, 4 and 6

Before drawing Figures 4 and 6, run python rebuild_plot_inputs.py PROJECT
from the parent directory. See the main README for the required local results.
This step creates the two clinical plotting files in the input directory.
Figure 1 uses only the tables supplied here.

Run the following commands from the directory containing this file and the
input subdirectory. R 4.4.2 with Cairo graphics and the survival package was
used to generate the figures.

Rscript plot_figure_1.R
Rscript plot_figures_4_6.R

Optional arguments are an output directory and resolution in dpi. The
defaults are the current directory and 600 dpi. The figures are 170 mm wide.
All type is at least 7 pt at this width. No image files are required as inputs.
The numeric tables omit patient and sample identifiers. The scripts reproduce
the figures from study outputs, including summary statistics. Refer to the
analysis scripts for model fitting and resampling.

Figure 1

partition.tsv and replication.tsv contain columns from the released results
in pemt_partition/puram_pemt_gene_partition.tsv and replication_per_gene.tsv
(Supplementary Data 1 and 2). The latter extract retains the two datasets in
panel d. The join uses the 94 common genes. Panel a uses total expression
across cell types. Panel d compares shares of mean expression per cell in the
malignant and fibroblast compartments. Colour in panel c depends on which of
the two compartments contributes more total expression.
coefficients.tsv contains the four coefficients in panels e and f for the
15 HPV-negative tumours in Supplementary Data 57, sheet SD57_external_per_patient.
oral.tsv contains the GSE172577 depth-adjusted correlations from the Patients
sheet of Supplementary Data 58. cohorts.tsv is from its Summary sheet.

Figure 4

tcga.tsv joins emt_score_panel_scores.tsv to OS_time and OS_event in
tcga_master_trait_table.tsv on the primary tumour barcode. joint.tsv contains
the coefficient summaries from emt_score_panel_joint_cox.tsv. The three
source files are in the released tcga_projection results directory. Panel a
uses all 520 primary tumours. Panels b and c use 519 with positive follow-up
and complete data. The script recomputes Kaplan-Meier curves, log-rank tests
and risk tables. Joint Cox models in panel d use 424 complete cases.
meta.csv contains adjusted, full follow-up random-effects estimates from
Survival_and_grouping/pooled.csv in Additional file 3 (months = 0, no cohort
left out). The graphic uses the Hartung-Knapp confidence limits. The script
requires 875 tumours, 353 deaths and four cohorts.

Figure 6

patients.tsv and scores.tsv contain columns from GSE65021_scores.tsv and
GSE65021_pfs_association.tsv under cetuximab_cohort. Panel a uses linear
interpolation for quartiles. Whiskers end at the most extreme observed values
within 1.5 interquartile ranges of the quartiles. Horizontal offsets separate
points without changing the scores. Panel b recomputes each empirical ROC
curve and checks its area against the saved estimate.
arms.tsv uses six rows from arm_scores/gse65021_arm_association.tsv.
basal.tsv uses basal_score from basal_centroid/GSE65021_centroid_score_association.tsv.
pdx.tsv uses the four displayed scores from pdx_basal/pdx_basal_association.tsv.
Panel e uses patient-level summaries for GSE84713 (26 patients, 28 models).
