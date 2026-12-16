Head-to-head comparison of two HNSCC scores against histological tumour budding

The fixed 12-gene malignant core and the 28-gene TBS were scored on the same patients in GSE300414 and TCGA-HNSC. The 28-gene list was transcribed from Fig. 3a of Ourailidis et al., Genome Medicine 18, 43 (2026), https://doi.org/10.1186/s13073-026-01612-2. The text defines the mean and its equation shows the sum of 28 logged values. We use the mean. The two differ by a constant multiplier. No weights or cutoffs were estimated. The GEO data were used to derive the TBS, and TCGA-HNSC was used to evaluate it in the source publication.

Inputs and execution
Unpack Additional file 3. Generate a local Supplementary_Data_59.xlsx using the command in Histological_budding/README.txt. The public tables summarise the pathology observations. From the software archive, use Histological_budding/validate_budding.py for the DCC quality-control reader and Held_out_malignant_cells/reference_sets.tsv for the frozen core. See Histological_budding/README.txt for the public GeoMx inputs and TCGA STAR expression matrix. TBS28.txt is in this directory. Supplementary_Data_59.xlsx supplies the 23 paired core contrasts and the 292 matched primary cancer IDs, histological counts, core and Basal scores. Python packages: numpy, pandas, scipy, openpyxl, pypdf. The plotting script uses base R.

From this directory, run:
python compare_budding_scores.py --geo PATH_TO_GSE300414 --geomx_code ../Histological_budding/validate_budding.py --pathology_workbook PATH_TO/Supplementary_Data_59.xlsx --reference_sets ../Held_out_malignant_cells/reference_sets.tsv --tbs_list TBS28.txt --tcga_expression PATH_TO/tcga_star_tpm_log2_for_projection.tsv --output Supplementary_Data_60.xlsx

From the local Supplementary_Data_60.xlsx, export the GeoMx_Q3 and TCGA_patients sheets to TSV with headers and no row numbers. Then run:
Rscript plot_head_to_head.R GeoMx_Q3.tsv TCGA_patients.tsv Figure_7.png

Reading the outputs
Positive paired differences mean higher expression in buds. The patient bootstrap compares directional agreement on a common scale. The core and TBS native numerical effect sizes have different units. Intervals for individual proportions are exact binomial intervals. For continuous endpoints, patients were resampled jointly before reranking. Intervals are percentile intervals from 10,000 draws. Partial correlations condition on the ranks of the other score and, where indicated, the Basal score. Any-budding AUC uses bud count greater than zero. Gene_coverage indicates membership, availability on the TCGA input matrix and global GeoMx detection (7,638 genes retained, see Supplementary Data 59 for QC). In the secondary tumour–stroma comparison a one-count offset was used for TBS across all compartment profiles because some included genes had zero counts. A positive patient-level compartment difference means that the average tumour-minus-stroma difference across bud and bulk regions was above zero.

