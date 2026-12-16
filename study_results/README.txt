Supporting data for “A 12-gene signature tracks partial EMT with less fibroblast influence in head and neck squamous cell carcinoma”

Alkhatib et al. · 16 December 2026

These results support a secondary analysis of partial epithelial-to-mesenchymal transition (pEMT) in head and neck squamous cell carcinoma. The study compares a 12-gene malignant core with the full pEMT signature, examines their associations with fibroblast expression in tumour sections, and assesses associations with tumour budding, survival and cetuximab outcomes.

The archive contains 61 Excel workbooks with 206 worksheets. The accompanying guide lists each workbook and worksheet. Supplementary Data 57b reports the primary paired spatial contrasts. Supplementary Data 20 and 54 report survival models and sensitivity analyses. The treatment comparisons are exploratory.

These are derived results, including de-identified estimates within individual samples. The archive excludes raw sequencing data, linked clinical records, histology images and licensed drug catalogues. CC BY 4.0 applies to the authors’ original results. Third-party materials remain subject to their original terms. The code and source-data instructions are available in the linked repository.

Archive
Alkhatib_pEMT_HNSCC_results.zip
SHA-256  f85c2c3fe4c49c1836448bac072d0788ff7ea7592fcd828a1a7031b6e3089d3e

Licence for original results
Creative Commons Attribution 4.0 International
https://creativecommons.org/licenses/by/4.0/

Code and source information
https://github.com/GehadYoussef/pemt-hnscc/tree/5497faf665e083a0582015d2b87d1e33634658e4
https://github.com/GehadYoussef/pemt-hnscc/tree/5497faf665e083a0582015d2b87d1e33634658e4/revision
https://github.com/GehadYoussef/pemt-hnscc/tree/5497faf665e083a0582015d2b87d1e33634658e4/data/README.md

Related preprint
https://doi.org/10.64898/2026.10.09.757840

Reading the files

Extract the ZIP and open the workbooks in numerical order. Worksheet names and numbering follow the supplement. The guide below preserves the authors’ labels. Figure and table numbers refer to the revised study. SD denotes Supplementary Data. HR denotes hazard ratio, CI confidence interval and AUC area under the receiver operating characteristic curve. Use the workbook values for analysis, since the article rounds some values.

Workbook guide

Each numbered workbook contains one or more worksheets. We report cohort summaries for clinical and pathology data and omit study identifiers from derived estimates. The revision directory in the code repository explains how to reproduce the analyses. Small P and q values may round to zero. A permutation exceedance count of zero means that no sampled value reached the observed statistic.

Supplementary Data 1. Cellular sources of expression for the 95 of 100 Puram pEMT genes detected in GSE103322.

Supplementary Data 1 (sheet SD1_pemt_gene_partition). Cellular sources of expression for the 95 of 100 Puram pEMT genes detected in GSE103322. Columns give the share of total expression (linear scale) and detection rate in malignant cells, fibroblasts, endothelium and immune cells, the arm the gene is assigned to, its gene family, the log₂ fold change between pEMT-high and epithelial-like malignant cells, and whether it is among the classifier's top 100 positive coefficients.

Supplementary Data 2. Each Puram pEMT gene in GSE103322, GSE150321 and GSE181919: malignant share of total expression and the composition-independent malignant share of mean expression per cell, detection rates, and arm by the per-cell measure.

Supplementary Data 2 (sheet SD2_partition_replication). Each Puram pEMT gene in GSE103322, GSE150321 and GSE181919: malignant share of total expression and the composition-independent malignant share of mean expression per cell, detection rates, and arm by the per-cell measure.

Supplementary Data 2b (sheet SD2b_partition_repl_summary). Arm counts, correlations of per-cell shares with total shares in GSE103322 and comparison of hemidesmosome genes with other genes. Supplementary Data 2c gives pairwise agreement.

Supplementary Data 2c (sheet SD2c_partition_repl_cross). Agreement of the per-cell measure between each pair of GSE103322, GSE150321 and GSE181919, and the genes on the same side of parity in all three.

Supplementary Data 2d (sheet SD2d_partition_GSE181919_pts). GSE181919 per-patient analysis: for each pEMT gene, the number of patients with at least 20 malignant cells and 20 fibroblasts in tumour tissue, the median per-cell malignant share across them, and the fraction of patients in which the gene is malignant-predominant.

Supplementary Data 3. Gene sets used to score the two arms of the pEMT partition directly.

Supplementary Data 3 (sheet SD3_arm_gene_sets). Gene sets used to score the two arms of the pEMT partition directly. They are the total-share arms (52 and 43 genes), the cores (12 genes with malignant share at least 80% and 14 with fibroblast share at least 60%), the consensus arms (16 and 58 genes on the same side of parity by mean expression per cell in GSE103322, GSE150321 and GSE181919, Supplementary Data 2), and sensitivity sets with the Zhou genes removed or alternative core thresholds.

Supplementary Data 3b (sheet SD3b_arm_tcga_correlations). Spearman correlation of each direct arm score with pEMT specificity, the published scores and the M06 and M13 module eigengenes in the 520 TCGA-HNSC primaries.

Supplementary Data 3c (sheet SD3c_arm_survival_pooled). Hazard ratio per SD for each direct arm score and comparators, univariable and adjusted, pooled over TCGA-HNSC, GSE41613, CPTAC-3 and GSE65858 by random and fixed effects.

Supplementary Data 3d (sheet SD3d_arm_survival_cohorts). Per-cohort Cox estimates underlying Supplementary Data 3c.

Supplementary Data 3e (sheet SD3e_tcga_systemic_therapy). TCGA-HNSC adjusted hazard ratios after excluding patients whose legacy clinical record marks systemic (targeted molecular) therapy, and restricted to those recorded as not receiving it.

Supplementary Data 3f (sheet SD3f_arm_GSE65021). Direct arm scores in GSE65021: bootstrap AUC, rank-biserial correlation, two-sided Mann-Whitney p, Firth odds ratio per SD with profile-likelihood interval, and correlation with pEMT specificity and the Puram signature.

Supplementary Data 3g (sheet SD3g_arm_GSE65021_joint). Joint Firth models in GSE65021: malignant and stromal arm together, and the malignant arm with each epithelial score.

Supplementary Data 3h (sheet SD3h_arm_definition_timeline). Availability of GSE65021 outcomes during score definition. The malignant and stromal gene sets derive from single-cell expression. All definitions were fixed before testing in xenografts.

Supplementary Data 4. WGCNA modules (signed, soft power 13, 8,000 most variable genes, 520 primaries): size, correlation of the module eigengene with the classifier outputs and Hallmark EMT, overlap with the Puram pEMT signature (hypergeometric p), best-matching program, top hubs by kME.

Supplementary Data 4 (sheet SD4_wgcna_modules). WGCNA modules (signed, soft power 13, 8,000 most variable genes, 520 primaries): size, correlation of the module eigengene with the classifier outputs and Hallmark EMT, overlap with the Puram pEMT signature (hypergeometric p), best-matching program, top hubs by kME.

Supplementary Data 4b (sheet SD4b_module_trait). Module eigengene to trait correlations (Pearson r and p), primaries only.

Supplementary Data 4c (sheet SD4c_module_enrichment). Hypergeometric enrichment of each module for the Puram programs, Hallmark EMT and immune/stromal marker sets.

Supplementary Data 4d (sheet SD4d_gene_modules). Module assignment for every gene in the WGCNA input (core_member_pre_PAM = assigned before the PAM step) and kME to every module eigengene.

Supplementary Data 4e (sheet SD4e_network_seeds). Seed gene sets for the network analysis. pEMT_axis is the M13 members with kME >= 0.7, canonical_pEMT the Puram pEMT genes in M06, and classifier_pEMT_high the top 100 positive pEMT-high classifier coefficients.

Supplementary Data 5. Classifier probabilities and concordance with expression programmes.

Supplementary Data 5 (sheet SD5_sc_pseudobulk). Distributions of predicted probabilities and expression scores across malignant and fibroblast profiles by dataset and cell type.

Supplementary Data 5b (sheet SD5b_sc_rank_agreement). Agreement between the classifier and the Puram pEMT signature within malignant pseudobulks and malignant cells of each single-cell dataset: Spearman correlation of the pEMT-high probability with the signature score. For cell-level correlations, genes were standardised across malignant cells.

Supplementary Data 5c (sheet SD5c_puram_nodal_status). Nodal status in the single-cell discovery data (GSE103322): primary-site malignant pseudobulk scores of node-positive against node-negative patients, all of them training data. p_one_sided tests N+ > N0, the direction Puram et al. reported. p_two_sided_exact is the exact two-sided Mann-Whitney p-value. The groups separate in the opposite direction (U = 0).

Supplementary Data 5d (sheet SD5d_puram_ln_vs_primary). Direction and median difference of the pEMT-high probability in matched nodal and primary profiles.

Supplementary Data 5e (sheet SD5e_sc_summary_by_cell_type). Classifier output by cell type in each single-cell dataset, for single cells and for pseudobulks: mean probability of each class and the percentage whose most probable class is each class.

Supplementary Data 5f (sheet SD5f_per_cell_score_correlation). Spearman correlations of pEMT-high probability with the full signature, Hallmark EMT and the Tan mesenchymal minus epithelial mean z-score. Genes were standardised across scored cells before restriction to malignant cells.

Supplementary Data 6. Alternative classifiers on the identical pseudobulk training set and leave-one-dataset-out folds: accuracy, AUROC per class, log loss, and Spearman correlation of each model's P(pEMT-high) with the elastic net on the held-out fold.

Supplementary Data 6 (sheet SD6_classifier_benchmark). Alternative classifiers on the identical pseudobulk training set and leave-one-dataset-out folds: accuracy, AUROC per class, log loss, and Spearman correlation of each model's P(pEMT-high) with the elastic net on the held-out fold.

Supplementary Data 6b (sheet SD6b_classifier_benchmark_mean). Mean of each learner's performance across the held-out folds of Supplementary Data 6.

Supplementary Data 7. Clinical features and expression scores in TCGA-HNSC primary tumours.

Supplementary Data 7 (sheet SD7_tcga_scores). Counts by HPV status and pathological stage, with distributions of age and scores among 520 primary tumours. Missing values are reported by variable.

Supplementary Data 8. Saturation of pEMT specificity at plus or minus 1 and of its log-odds summary in each cohort.

Supplementary Data 8 (sheet SD8_saturation_tails). Saturation of pEMT specificity at plus or minus 1 and of its log-odds summary in each cohort.

Supplementary Data 8b (sheet SD8b_saturation_gse65021). GSE65021: pEMT specificity and its log-odds summaries against long progression-free survival.

Supplementary Data 8c (sheet SD8c_saturation_survival). Pooled hazard ratio per SD of pEMT specificity and its log-odds summaries across the four survival cohorts, DerSimonian–Laird and Hartung–Knapp, with each cohort left out in turn.

Supplementary Data 8d (sheet SD8d_saturation_xenografts). Xenograft panels: pooled Firth odds ratio of pEMT specificity and its log-odds summaries.

Supplementary Data 8e (sheet SD8e_saturation_correlations). Spearman correlation of each summary with pEMT specificity and the malignant core in each cohort.

Supplementary Data 9. Recovery of expression-defined labels after holding out each discovery patient.

Supplementary Data 9 (sheet SD9_patient_folds). Distribution of cell counts across folds and within-patient AUCs for patients with both labels.

Supplementary Data 9b (sheet SD9b_patient_summary). Pooled AUC across all labelled cells and across patients with both labels.

Supplementary Data 10. Each gene of the Tyler and Tirosh style EMT signature set resolved to the cancer or fibroblast compartment in GSE103322 by share of expression.

Supplementary Data 10 (sheet SD10_tt_compartments). Each gene of the Tyler and Tirosh style EMT signature set resolved to the cancer or fibroblast compartment in GSE103322 by share of expression.

Supplementary Data 11. Spearman correlation matrix among the EMT score panel, the malignant arm, and the cancer and fibroblast compartment scores obtained by applying the Tyler and Tirosh decoupling principle to the 520 TCGA-HNSC primaries.

Supplementary Data 11 (sheet SD11_tt_correlations). Spearman correlation matrix among the EMT score panel, the malignant arm, and the cancer and fibroblast compartment scores obtained by applying the Tyler and Tirosh decoupling principle to the 520 TCGA-HNSC primaries.

Supplementary Data 12. TCGA-HNSC: Spearman correlation of each of the 41 Gavish et al. 2023 cancer meta-programmes with our scores and the published signatures.

Supplementary Data 12 (sheet SD12_gavish_mp_tcga). TCGA-HNSC: Spearman correlation of each of the 41 Gavish et al. 2023 cancer meta-programmes with our scores and the published signatures.

Supplementary Data 12b (sheet SD12b_gavish_mp_overlap). Gene overlap (hypergeometric, 23,436-gene classifier universe) of each meta-programme with the malignant core, the stromal core, the classifier's top 100 pEMT-high coefficients and the Puram pEMT genes.

Supplementary Data 12c (sheet SD12c_gavish_mp_gse65021). GSE65021: each meta-programme against long progression-free survival, AUC with bootstrap interval, two-sided Mann-Whitney p and Benjamini–Hochberg q over the 41 programmes.

Supplementary Data 12d (sheet SD12d_gavish_mp_joint). GSE65021: selected meta-programmes entered with the malignant core in one Firth model.

Supplementary Data 13. GSE103322: cell of origin of two published partial EMT gene sets and their companion sets, the mammary EMT clusters of Knutsen et al. 2023 as tabulated by Sahoo et al. 2024 (EMT_down, EMT_partial, EMT_up) and the spatial HNSCC programmes of Simkin et al. 2026 (pEMT, Fibroblast, Epithelial).

Supplementary Data 13 (sheet SD13_ext_pemt_cell_of_origin). GSE103322: cell of origin of two published partial EMT gene sets and their companion sets, the mammary EMT clusters of Knutsen et al. 2023 as tabulated by Sahoo et al. 2024 (EMT_down, EMT_partial, EMT_up) and the spatial HNSCC programmes of Simkin et al. 2026 (pEMT, Fibroblast, Epithelial). For each set, genes detected, median share of total expression from malignant cells and from fibroblasts, and genes with a larger malignant than fibroblast share.

Supplementary Data 13b (sheet SD13b_ext_pemt_tcga). TCGA-HNSC primaries: Spearman correlation (and p) of each external set, scored as the mean per-gene z-score, with the TCGA 2015 Basal centroid score, the malignant and stromal cores and pEMT specificity.

Supplementary Data 13c (sheet SD13c_ext_pemt_basal_steiger). TCGA-HNSC primaries: comparison of the correlation of the Basal centroid score with a partial EMT set and with its full EMT or fibroblast counterpart, Steiger test for dependent correlations.

Supplementary Data 13d (sheet SD13d_ext_pemt_gse65021). GSE65021: each external set against long progression-free survival, with the AUC and its 2,000-resample bootstrap interval, the two-sided Mann-Whitney p and the Spearman correlation with the Basal score and the two cores. Sets with p < 0.05 were entered with the Basal centroid score in a joint Firth model (odds ratios per SD). The cores and the Basal score are shown for reference.

Supplementary Data 13e (sheet SD13e_ext_pemt_gene_sets). The external gene sets as scored: Knutsen et al. 2023 mammary EMT clusters (Sahoo et al. 2024, Table S1, one Ensembl-only entry dropped) and Simkin et al. 2026 spatial meta-programmes (figshare file Final_Metaprograms_Extended.csv).

Supplementary Data 14. Simulated tumours built from GSE181919 cells: standardised regression of each score on the share of pEMT-high malignant cells (q), the fibroblast fraction (f) and the immune fraction (u), with the partial R squared of each factor.

Supplementary Data 14 (sheet SD14_composition_simulation). Simulated tumours built from GSE181919 cells: standardised regression of each score on the share of pEMT-high malignant cells (q), the fibroblast fraction (f) and the immune fraction (u), with the partial R squared of each factor.

Supplementary Data 14b (sheet SD14b_simulated_tumours). Design and scores of the 450 simulated tumours.

Supplementary Data 15. BayesPrism deconvolution with GSE181919 as the reference: Spearman correlations of the estimated cell fractions and of gene-set scores on deconvolved malignant-cell and fibroblast expression with the bulk scores, in TCGA-HNSC (520 primaries) and GSE65021 (40 patients, microarray).

Supplementary Data 15 (sheet SD15_bayesprism_correlations). BayesPrism deconvolution with GSE181919 as the reference: Spearman correlations of the estimated cell fractions and of gene-set scores on deconvolved malignant-cell and fibroblast expression with the bulk scores, in TCGA-HNSC (520 primaries) and GSE65021 (40 patients, microarray).

Supplementary Data 15b (sheet SD15b_bayesprism_gse65021_pfs). GSE65021: deconvolved scores and cell fractions against long progression-free survival, AUC with 2,000-resample bootstrap interval and two-sided Mann-Whitney p, in all 40 patients and in the 31 primary-tumour specimens, with the bulk scores alongside.

Supplementary Data 15c (sheet SD15c_bayesprism_tcga_subtype). TCGA-HNSC: deconvolved scores and cell fractions by TCGA 2015 expression subtype (279 primaries), Kruskal-Wallis and Basal against the rest.

Supplementary Data 15d (sheet SD15d_bayesprism_fractions). Summary of the estimated cell fractions per cohort. TCGA fractions are from the initial Gibbs step.

Supplementary Data 15e (sheet SD15e_bayesprism_reference). Composition of the GSE181919 single-cell reference: cells available and used per cell type and state.

Supplementary Data 16. Spearman correlations among the EMT scores in TCGA-HNSC primaries.

Supplementary Data 16 (sheet SD16_emt_panel_correlation). Spearman correlations among the EMT scores in TCGA-HNSC primaries.

Supplementary Data 16b (sheet SD16b_emt_panel_head_to_head). Head-to-head: pEMT specificity and each score in the same adjusted Cox model (stage, age, site, HPV). Columns give the HR per SD of each given the other, the likelihood-ratio p for adding either to clinical covariates plus the other, and the cross-validated C-index of clinical + score with and without pEMT specificity.

Supplementary Data 16c (sheet SD16c_emt_panel_cox). EMT score panel: hazard ratio per SD, univariable and adjusted (stage, age, site, HPV), and cross-validated C-index.

Supplementary Data 17. Published MLR-EMT model in each cohort: cohort normalisation offset, epithelial, hybrid and mesenchymal state counts, and correlation with the simplified implementation and with the other scores.

Supplementary Data 17 (sheet SD17_mlr_versions_cohorts). Published MLR-EMT model in each cohort: cohort normalisation offset, epithelial, hybrid and mesenchymal state counts, and correlation with the simplified implementation and with the other scores.

Supplementary Data 17b (sheet SD17b_mlr_versions_GSE65021). MLR-EMT in GSE65021 computed with the simplified implementation and as published by George et al., following the authors' reference code: AUC, rank-biserial, odds ratios and correlations.

Supplementary Data 18. MLR-EMT read as a three-state model.

Supplementary Data 18 (sheet SD18_mlr_emt_states). MLR-EMT read as a three-state model. For GSE65021 and TCGA-HNSC, the range of each state probability and of the score. For GSE65021, the AUC for prolonged progression-free survival, two-sided Mann-Whitney p and Firth odds ratio per SD. Spearman correlation with pEMT specificity, the malignant core, 76GS and the Puram pEMT signature.

Supplementary Data 18b (sheet SD18b_mlr_emt_state_counts). GSE65021 patients by most probable MLR-EMT state and progression-free survival group, with the Fisher test of hybrid against mesenchymal.

Supplementary Data 19. Cox proportional-hazards models for overall survival in TCGA-HNSC primaries (pEMT specificity per unit, site reference oropharynx).

Supplementary Data 19 (sheet SD19_cox_models). Cox proportional-hazards models for overall survival in TCGA-HNSC primaries (pEMT specificity per unit, site reference oropharynx).

Supplementary Data 19b (sheet SD19b_cv_cindex). Repeated 5-fold cross-validated concordance index of the clinical model with and without pEMT specificity.

Supplementary Data 19c (sheet SD19c_km_logrank). Log-rank test across pEMT specificity tertiles (Kaplan–Meier, Figure 4b).

Supplementary Data 20. Random-effects (DerSimonian–Laird) meta-analysis of the adjusted hazard ratio per SD across TCGA-HNSC, GSE41613, CPTAC-3 and GSE65858, for every score: pooled HR, 95% CI, Cochran's Q, I-squared and tau-squared.

Supplementary Data 20 (sheet SD20_survival_meta). Random-effects (DerSimonian–Laird) meta-analysis of the adjusted hazard ratio per SD across TCGA-HNSC, GSE41613, CPTAC-3 and GSE65858, for every score: pooled HR, 95% CI, Cochran's Q, I-squared and tau-squared.

Supplementary Data 20b (sheet SD20b_survival_meta_hk). Random-effects pooling of univariable and adjusted estimates with each cohort omitted in turn. DL denotes normal inference with DerSimonian–Laird variance and HK denotes Hartung–Knapp inference.

Supplementary Data 20c (sheet SD20c_meta_inputs). The per-cohort adjusted hazard ratios, confidence intervals, sample sizes and event counts that entered the meta-analysis.

Supplementary Data 21. Adjusted Cox hazard ratio per SD for every score within each anatomical site and HPV stratum of TCGA-HNSC.

Supplementary Data 21 (sheet SD21_subgroup_tcga). Adjusted mortality hazard ratios by site and HPV status in TCGA-HNSC. Scores are standardised within each subgroup. Subgroup estimates alone cannot establish effect modification.

Supplementary Data 21b (sheet SD21b_subgroup_external). External cohort and subgroup Cox models. GSE65858 dual positivity requires documented HPV16 DNA and RNA positivity.

Supplementary Data 22. CPTAC-3 overall mortality per SD within each analysis sample (106 univariable, 104 adjusted for age, stage and site, 40 deaths). Supplementary Data 42b uses cohort-wide SDs for pooling.

Supplementary Data 22 (sheet SD22_cptac_cox). CPTAC-3 overall mortality per SD within each analysis sample (106 univariable, 104 adjusted for age, stage and site, 40 deaths). Supplementary Data 42b uses cohort-wide SDs for pooling.

Supplementary Data 23. Per-gene Spearman correlation with pEMT specificity in TCGA-HNSC primaries, grouped into hemidesmosome/laminin-332, EGFR ligands and receptor, basal keratinocyte, classical mesenchymal EMT, and fibroblast/ECM stroma.

Supplementary Data 23 (sheet SD23_gene_level). Per-gene Spearman correlation with pEMT specificity in TCGA-HNSC primaries, grouped into hemidesmosome/laminin-332, EGFR ligands and receptor, basal keratinocyte, classical mesenchymal EMT, and fibroblast/ECM stroma.

Supplementary Data 23b (sheet SD23b_coefficient_overlap). Hypergeometric overlap of the top 100 positive pEMT-high classifier coefficients with each published gene set, against the 23,436-gene classifier universe. The classifier was trained only on single-cell pseudobulk labels, without the EGF-stimulation, cetuximab-outcome or tumour-budding data behind those sets.

Supplementary Data 23c (sheet SD23c_published_correlations). Spearman correlation of five externally published HNSCC programmes (the 171-gene EGFR-induced EMT signature of Schinke 2022, three sets from Zhou 2025 with 46 EGFR invasion fDEGs, a 59-gene invasive network and 9 cetuximab-PFS predictors, and the 28-gene tumour budding signature of Ourailidis 2026) with every score in the panel, in TCGA-HNSC, GSE41613, GSE65858 and CPTAC-3. The Schinke and Zhou lists come from their supplementary files and the budding signature from Fig. 3a of Ourailidis et al. (10.1186/s13073-026-01612-2).

Supplementary Data 23d (sheet SD23d_tcga_subtype). Each score by TCGA 2015 four-class expression subtype (Basal, Classical, Atypical, Mesenchymal, n = 279 matched primaries), with Kruskal-Wallis across subtypes and Basal-vs-rest and Mesenchymal-vs-rest Mann-Whitney.

Supplementary Data 23e (sheet SD23e_joint_cox). Adjusted Cox (stage, age, site, HPV) with pEMT specificity and one published signature in the same model, per SD, with likelihood-ratio tests for adding either to the other.

Supplementary Data 24. Ligand-receptor pairs from fibroblasts to each malignant state by LIANA consensus of five methods, with magnitude and specificity ranks for pEMT-high and epithelial-like targets and the difference in log₁₀ specificity between them.

Supplementary Data 24 (sheet SD24_caf_lr_pairs). Ligand-receptor pairs from fibroblasts to each malignant state by LIANA consensus of five methods, with magnitude and specificity ranks for pEMT-high and epithelial-like targets and the difference in log₁₀ specificity between them.

Supplementary Data 24b (sheet SD24b_caf_lr_matched). The same comparison repeated five times with pEMT-high cells downsampled to the epithelial-like cell count, giving the per-seed difference, its mean, and the number of samples favouring pEMT-high.

Supplementary Data 24c (sheet SD24c_ligand_source). Share of total expression and detection rate per cell group for EGFR-family ligands and receptors and for canonical fibroblast-derived ligands, used to test autocrine against paracrine supply.

Supplementary Data 25. Each score by the consensus expression clusters GSE65858 publishes for itself.

Supplementary Data 25 (sheet SD25_gse65858_subtype). Each score by the consensus expression clusters GSE65858 publishes for itself. These clusters share their names with the TCGA four-class calls but were derived de novo within that cohort, and the externally defined Zhou cetuximab-PFS gene set peaks in a different class here than in TCGA.

Supplementary Data 26. Characteristics of the 40 patients treated with platinum plus cetuximab.

Supplementary Data 26 (sheet SD26_GSE65021_scores). GSE65021 cohort counts by PFS group, sex, stage, grade, prior radiotherapy, site and specimen origin. Age and scores are summarised by quartiles.

Supplementary Data 27. Associations with long PFS on platinum plus cetuximab. Columns give medians, rank-biserial correlations, Mann–Whitney tests, bootstrap AUCs and maximum-likelihood odds ratios per SD. Firth estimates are in Supplementary Data 28. The 12-score adjustment excludes the Zhou positive control and four direct gene scores. Supplementary Data 29 gives the primary 16-score adjustment.

Supplementary Data 27 (sheet SD27_GSE65021_association). Associations with long PFS on platinum plus cetuximab. Columns give medians, rank-biserial correlations, Mann–Whitney tests, bootstrap AUCs and maximum-likelihood odds ratios per SD. Firth estimates are in Supplementary Data 28. The 12-score adjustment excludes the Zhou positive control and four direct gene scores. Supplementary Data 29 gives the primary 16-score adjustment.

Supplementary Data 28. Firth penalised logistic regression in GSE65021, each score alone, unadjusted and adjusted: odds ratio of prolonged progression-free survival per SD, profile penalised-likelihood interval and penalised likelihood-ratio p.

Supplementary Data 28 (sheet SD28_GSE65021_firth). Firth penalised logistic regression in GSE65021, each score alone, unadjusted and adjusted: odds ratio of prolonged progression-free survival per SD, profile penalised-likelihood interval and penalised likelihood-ratio p.

Supplementary Data 28b (sheet SD28b_GSE65021_core_vs_canonica). GSE65021: the malignant core and, separately, pEMT specificity entered together with the full signature in one Firth-penalised logistic regression of long progression-free survival, both terms standardised within the cohort. rho_between_terms is the Spearman correlation of the two terms. The terms are collinear, so the estimates are imprecise.

Supplementary Data 28c (sheet SD28c_GSE65021_firth_h2h). Firth head-to-head models, pEMT specificity with each other score.

Supplementary Data 28d (sheet SD28d_GSE65021_firth_epi). Firth models entering MLR-EMT or KS with 76GS or Puram epithelial differentiation.

Supplementary Data 29. The 16 scores in the GSE65021 multiplicity family include ten published comparators, two classifier measures and four direct arm scores. Columns give AUC, two-sided Mann–Whitney P and Benjamini–Hochberg q.

Supplementary Data 29 (sheet SD29_GSE65021_fdr_family). The 16 scores in the GSE65021 multiplicity family include ten published comparators, two classifier measures and four direct arm scores. Columns give AUC, two-sided Mann–Whitney P and Benjamini–Hochberg q.

Supplementary Data 30. Transportability of pEMT specificity and the malignant core in GSE65021: AUC with within-cohort, leave-one-out and external-reference (GSE65858) standardisation, and agreement with the published within-cohort score.

Supplementary Data 30 (sheet SD30_GSE65021_transport). Transportability of pEMT specificity and the malignant core in GSE65021: AUC with within-cohort, leave-one-out and external-reference (GSE65858) standardisation, and agreement with the published within-cohort score.

Supplementary Data 31. Firth odds ratio per SD in GSE65021 for the malignant core and pEMT specificity, alone and adjusted for the stromal core, an 18-gene immune score, or both, with their correlations with these covariates.

Supplementary Data 31 (sheet SD31_GSE65021_purity). Firth odds ratio per SD in GSE65021 for the malignant core and pEMT specificity, alone and adjusted for the stromal core, an 18-gene immune score, or both, with their correlations with these covariates.

Supplementary Data 32. Paired bootstrap comparison (2,000 resamples) of the AUC of each primary measure with 76GS, Puram epithelial differentiation, the full signature and the Zhou nine-gene set.

Supplementary Data 32 (sheet SD32_GSE65021_paired_auc). Paired bootstrap comparison (2,000 resamples) of the AUC of each primary measure with 76GS, Puram epithelial differentiation, the full signature and the Zhou nine-gene set.

Supplementary Data 33. Exploratory combined marker in GSE65021, specified after the single-score results were known.

Supplementary Data 33 (sheet SD33_GSE65021_combined). Exploratory combined marker in GSE65021, specified after the single-score results were known. It is pEMT specificity plus Puram epithelial differentiation, as an equal-weight sum of standardised scores, with 76GS and sign-reversed MLR-EMT as sensitivity partners. Columns give the AUC with 2,000-resample bootstrap interval, the paired bootstrap gain over pEMT specificity alone (gain_over_axis), leave-one-out AUC of a fitted two-term logistic model, and AUC in the 31 primary-tumour specimens.

Supplementary Data 34. GSE65021: Basal centroid score (correlation with the TCGA 2015 Basal centroid, 674 genes), with and without the pEMT and Zhou genes, against long progression-free survival: AUC with bootstrap interval, two-sided Mann-Whitney p, Firth odds ratio per SD, and Spearman correlations with our scores.

Supplementary Data 34 (sheet SD34_GSE65021_basal_centroid). GSE65021: Basal centroid score (correlation with the TCGA 2015 Basal centroid, 674 genes), with and without the pEMT and Zhou genes, against long progression-free survival: AUC with bootstrap interval, two-sided Mann-Whitney p, Firth odds ratio per SD, and Spearman correlations with our scores.

Supplementary Data 34b (sheet SD34b_GSE65021_subtype_calls). GSE65021: centroid subtype calls by progression-free survival group.

Supplementary Data 34c (sheet SD34c_GSE65021_basal_joint). GSE65021: the malignant core and, separately, pEMT specificity entered with the Basal centroid score in one Firth model of long progression-free survival.

Supplementary Data 34d (sheet SD34d_GSE65021_basal_paired_auc). GSE65021: paired bootstrap difference in AUC of each primary measure against the Basal centroid score (2,000 resamples of patients).

Supplementary Data 34e (sheet SD34e_TCGA_basal_score). TCGA-HNSC: Basal centroid score against pEMT specificity and the cores, and agreement of the centroid calls with the published subtype calls.

Supplementary Data 35. GSE65021: the Basal centroid score and the malignant core scored for each patient against four references (all 40 patients, the other 39 patients, GSE65858 on the same array family, and no reference), with the AUC for long progression-free survival, its 2,000-resample bootstrap interval and the Spearman correlation with the within-cohort score.

Supplementary Data 35 (sheet SD35_single_patient_scoring). GSE65021: the Basal centroid score and the malignant core scored for each patient against four references (all 40 patients, the other 39 patients, GSE65858 on the same array family, and no reference), with the AUC for long progression-free survival, its 2,000-resample bootstrap interval and the Spearman correlation with the within-cohort score.

Supplementary Data 36. Cetuximab response in two head and neck cancer PDX panels (GSE84713 per patient and over all models, GSE183881 over tested models): AUC with bootstrap interval, two-sided Mann-Whitney p and Firth odds ratio per SD for each score, and correlation with pEMT specificity.

Supplementary Data 36 (sheet SD36_pdx_cetuximab). Cetuximab response in two head and neck cancer PDX panels (GSE84713 per patient and over all models, GSE183881 over tested models): AUC with bootstrap interval, two-sided Mann-Whitney p and Firth odds ratio per SD for each score, and correlation with pEMT specificity.

Supplementary Data 36b (sheet SD36b_pdx_pooled). Fixed-effect pooling of the two PDX panels: odds ratio per SD with 95% interval.

Supplementary Data 36c (sheet SD36c_pdx_scores_GSE84713). Score distributions by response across the 28 xenograft models. The main analysis combines models from the same donor.

Supplementary Data 36d (sheet SD36d_pdx_continuous_RTV). Spearman correlations of GSE84713 scores with tumour volume at week 3 relative to baseline on cetuximab monotherapy (Klinghammer et al. (10.18632/oncotarget.27763), Table 1). The n_models field counts 14 matched tumour IDs from 15 profiles. Lower values indicate less relative tumour growth.

Supplementary Data 36e (sheet SD36e_pdx_paired_auc). Paired bootstrap AUC differences in the two PDX panels: malignant core and pEMT specificity against 76GS, Puram epithelial differentiation and the full signature.

Supplementary Data 36f (sheet SD36f_pdx_combined). The patient-cohort combination (pEMT specificity plus Puram epithelial differentiation, equal weights) evaluated in the two PDX panels without refitting.

Supplementary Data 37. GSE84713 and GSE183881: the TCGA 2015 Basal centroid score, the malignant core, pEMT specificity, the stromal core and the Zhou nine-gene set against cetuximab response, with the AUC and its 2,000-resample bootstrap interval, the two-sided Mann-Whitney p, the Firth odds ratio per SD and the Spearman correlation with the Basal centroid score.

Supplementary Data 37 (sheet SD37_pdx_basal_association). GSE84713 and GSE183881: the TCGA 2015 Basal centroid score, the malignant core, pEMT specificity, the stromal core and the Zhou nine-gene set against cetuximab response, with the AUC and its 2,000-resample bootstrap interval, the two-sided Mann-Whitney p, the Firth odds ratio per SD and the Spearman correlation with the Basal centroid score. GSE84713 is analysed per patient.

Supplementary Data 37b (sheet SD37b_pdx_basal_joint). GSE84713 and GSE183881: Firth logistic regression of cetuximab response on the malignant core and the Basal centroid score entered together, both standardised, with the Spearman correlation between them.

Supplementary Data 37c (sheet SD37c_pdx_basal_paired_auc). GSE84713 and GSE183881: the difference in AUC between the malignant core and the Basal centroid score, with its paired 2,000-resample bootstrap interval.

Supplementary Data 37d (sheet SD37d_pdx_basal_pooled). GSE84713 and GSE183881 pooled: inverse-variance weighted Firth odds ratio per SD for each score.

Supplementary Data 37e (sheet SD37e_pdx_published_subtype). GSE84713: cetuximab response by the molecular subtype reported by the depositors (BA basal, CL classical, MS mesenchymal), per patient.

Supplementary Data 38. Cetuximab sensitivity of cell lines (GDSC1 drug 1114) against each score: Spearman correlation with the dose-response area and ln IC50 (negative = higher score in more sensitive lines), and AUC for the most sensitive quartile, in the head and neck panel and in a squamous panel.

Supplementary Data 38 (sheet SD38_gdsc_cetuximab). Cetuximab sensitivity of cell lines (GDSC1 drug 1114) against each score: Spearman correlation with the dose-response area and ln IC50 (negative = higher score in more sensitive lines), and AUC for the most sensitive quartile, in the head and neck panel and in a squamous panel.

Supplementary Data 38b (sheet SD38b_gdsc_cetuximab_scores). Per-line scores and cetuximab response for both cell-line panels.

Supplementary Data 39. Spearman correlation of every score with the abundance of each protein in the five pre-specified sets across 108 CPTAC-3 tumours, with Benjamini–Hochberg q values.

Supplementary Data 39 (sheet SD39_cptac_protein). Spearman correlation of every score with the abundance of each protein in the five pre-specified sets across 108 CPTAC-3 tumours, with Benjamini–Hochberg q values.

Supplementary Data 40. Spearman correlation of pEMT specificity with each of 21,057 phosphosites quantified in at least 30 tumours, before and after regressing out the abundance of the site's own parent protein, with q values and membership of the EGFR to MAPK cascade.

Supplementary Data 40 (sheet SD40_cptac_phosphosites). Spearman correlation of pEMT specificity with each of 21,057 phosphosites quantified in at least 30 tumours, before and after regressing out the abundance of the site's own parent protein, with q values and membership of the EGFR to MAPK cascade.

Supplementary Data 41. Set-level test of the EGFR to MAPK cascade phosphosites against a null in which the score is permuted across tumours and the whole statistic recomputed 2,000 times.

Supplementary Data 41 (sheet SD41_cptac_pathway_perm). Set-level test of the EGFR to MAPK cascade phosphosites against a null in which the score is permuted across tumours and the whole statistic recomputed 2,000 times.

Supplementary Data 42. Association of each score with pathological N and T stage, HPV status, site, and (legacy TCGA clinicalMatrix) grade, lymphovascular invasion, perineural invasion, extranodal extension and positive margin (Mann-Whitney / Spearman / Kruskal-Wallis).

Supplementary Data 42 (sheet SD42_clinical_associations). Association of each score with pathological N and T stage, HPV status, site, and (legacy TCGA clinicalMatrix) grade, lymphovascular invasion, perineural invasion, extranodal extension and positive margin (Mann-Whitney / Spearman / Kruskal-Wallis).

Supplementary Data 42b (sheet SD42b_external_cohorts_cox). Cohort estimates before and after adjustment. Covariates include age band and stage group in GSE41613, age, stage and site in CPTAC-3, and age, UICC stage, site and documented HPV16 DNA and RNA positivity in GSE65858.

Supplementary Data 42c (sheet SD42c_GSE41613_scores). GSE41613 distributions of age band, stage group, vital status and marker scores.

Supplementary Data 42d (sheet SD42d_GSE65858_scores). Clinical variables, HPV16 results, events and score distributions for the 253 samples before complete-case selection.

Supplementary Data 43. Mechanism-of-action share of reversing L1000 compound signatures for the real query against 50 random gene sets of the same size, with enrichment, empirical p (add-one) and Benjamini–Hochberg q.

Supplementary Data 43 (sheet SD43_lincs_moa_50_sets). Mechanism-of-action share of reversing L1000 compound signatures for the real query against 50 random gene sets of the same size, with enrichment, empirical p (add-one) and Benjamini–Hochberg q.

Supplementary Data 43b (sheet SD43b_lincs_two_sided). Per-compound sign test of reversing against mimicking signatures, one-sided as in Supplementary Data 44b and two-sided, each with Benjamini–Hochberg false discovery rate.

Supplementary Data 44. Mechanism-of-action classes among reversing L1000 signatures, against five random gene sets of the same size (specificity control).

Supplementary Data 44 (sheet SD44_lincs_moa). Mechanism-of-action classes among reversing L1000 signatures, against five random gene sets of the same size (specificity control).

Supplementary Data 44b (sheet SD44b_lincs_compounds). SigCom LINCS two-sided enrichment of the classifier signature (top 150 pEMT-high coefficients up, top 150 epithelial-like coefficients down) against the L1000 compound library: per perturbagen, the number of signatures reversing and mimicking the query and a sign test with BH-FDR.

Supplementary Data 44c (sheet SD44c_lincs_xpr). Same query against the L1000 CRISPR knockout library.

Supplementary Data 44d (sheet SD44d_lincs_shrna). Same query against the L1000 shRNA library.

Supplementary Data 45. DepMap models: classifier probabilities after within-cohort z-scoring.

Supplementary Data 45 (sheet SD45_depmap_scores_hnscc). [hnscc] DepMap models: classifier probabilities after within-cohort z-scoring.

Supplementary Data 45b (sheet SD45b_depmap_scores_pan_squamou). [pan_squamous] DepMap models: classifier probabilities after within-cohort z-scoring.

Supplementary Data 46. PRISM secondary screen: Spearman correlation of pEMT specificity with AUC per compound (negative = pEMT-high models more sensitive), BH-FDR, tertile AUC difference and proximity-hit flags.

Supplementary Data 46 (sheet SD46_prism_hnscc). [hnscc] PRISM secondary screen: Spearman correlation of pEMT specificity with AUC per compound (negative = pEMT-high models more sensitive), BH-FDR, tertile AUC difference and proximity-hit flags.

Supplementary Data 46b (sheet SD46b_prism_pan_squamous). [pan_squamous] PRISM secondary screen: Spearman correlation of pEMT specificity with AUC per compound (negative = pEMT-high models more sensitive), BH-FDR, tertile AUC difference and proximity-hit flags.

Supplementary Data 46c (sheet SD46c_prism_set_test_hnscc). [hnscc] Shift of proximity-hit compounds towards pEMT-high sensitivity, by the Mann-Whitney test across compounds (anti-conservative, because compounds screened on the same cell lines are not independent) and by the cell-line permutation null, which is the reported test.

Supplementary Data 46d (sheet SD46d_prism_set_test_pan_squamo). [pan_squamous] Shift of proximity-hit compounds towards pEMT-high sensitivity, by the Mann-Whitney test across compounds (anti-conservative, because compounds screened on the same cell lines are not independent) and by the cell-line permutation null, which is the reported test.

Supplementary Data 47. CRISPR (Chronos) dependency: Spearman correlation of pEMT specificity with gene effect per gene (negative = stronger dependency in pEMT-high models), BH-FDR, and membership of seed, key-protein and drug-target sets.

Supplementary Data 47 (sheet SD47_crispr_hnscc). [hnscc] CRISPR (Chronos) dependency: Spearman correlation of pEMT specificity with gene effect per gene (negative = stronger dependency in pEMT-high models), BH-FDR, and membership of seed, key-protein and drug-target sets.

Supplementary Data 47b (sheet SD47b_crispr_pan_squamous). [pan_squamous] CRISPR (Chronos) dependency: Spearman correlation of pEMT specificity with gene effect per gene (negative = stronger dependency in pEMT-high models), BH-FDR, and membership of seed, key-protein and drug-target sets.

Supplementary Data 47c (sheet SD47c_crispr_sets_hnscc). [hnscc] Gene-set level CRISPR summary (Mann-Whitney of rho, set vs other genes).

Supplementary Data 47d (sheet SD47d_crispr_sets_pan_squamous). [pan_squamous] Gene-set level CRISPR summary (Mann-Whitney of rho, set vs other genes).

Supplementary Data 48. Every mechanism-of-action class with >= 5 compounds, and the network-predicted compound sets, tested against a permutation null that shuffles pEMT specificity across cell lines and recomputes the class statistic (5,000 permutations).

Supplementary Data 48 (sheet SD48_prism_moa_permutation). Every mechanism-of-action class with >= 5 compounds, and the network-predicted compound sets, tested against a permutation null that shuffles pEMT specificity across cell lines and recomputes the class statistic (5,000 permutations). Unlike the Mann-Whitney comparison across compounds, this test does not treat compounds screened on the same lines as independent. No class reaches FDR 0.05 in either cohort.

Supplementary Data 49. Network proximity by seed set, source of drug targets and approval status. Each analysis used 1,000 degree-matched draws. The tables summarise the proximity z-scores, numbers of hits and hits that remained significant after removal of any one seed. The underlying DrugBank export requires a licence.

Supplementary Data 49 (sheet SD49_canonical_pEMT_drugbank). Canonical pEMT module, using DrugBank targets.

Supplementary Data 49b (sheet SD49b_canonical_pEMT_stitch). Canonical pEMT module, using STITCH targets.

Supplementary Data 49c (sheet SD49c_classifier_pEMT_high_drug). Classifier pEMT-high genes, using DrugBank targets.

Supplementary Data 49d (sheet SD49d_classifier_pEMT_high_stit). Classifier pEMT-high genes, using STITCH targets.

Supplementary Data 49e (sheet SD49e_pEMT_axis_drugbank). pEMT-axis module, using DrugBank targets.

Supplementary Data 49f (sheet SD49f_pEMT_axis_stitch). pEMT-axis module, using STITCH targets.

Supplementary Data 50. Network proximity seeded on the 52 malignant-arm pEMT genes of the single-cell partition (linear scale), independent of the classifier and containing no EGFR-family gene.

Supplementary Data 50 (sheet SD50_malignant_arm_proximity). Numbers of drugs tested, hits, approved hits and seed-stable hits by target database, before and after excluding targets that were themselves seeds.

Supplementary Data 51. Leave-one-dataset-out cross-validation of the classifier for two constructions of the training pseudobulks (the bulk-like sum of linear counts per 10,000, renormalised and log-transformed, as trained, and the mean of the cells' log-normalised profiles), each evaluated with the training-fold scaler and with the held-out fold standardised within itself, as bulk cohorts are scored.

Supplementary Data 51 (sheet SD51_pseudobulk_construction_cv). Leave-one-dataset-out cross-validation of the classifier for two constructions of the training pseudobulks (the bulk-like sum of linear counts per 10,000, renormalised and log-transformed, as trained, and the mean of the cells' log-normalised profiles), each evaluated with the training-fold scaler and with the held-out fold standardised within itself, as bulk cohorts are scored.

Supplementary Data 51b (sheet SD51b_pseudobulk_construction). Classifier refitted on the mean-of-log pseudobulks (same cells): overlap of its top 100 pEMT-high coefficients with the main (summed) classifier, correlation of its pEMT specificity with the main score in TCGA-HNSC and GSE65021, and its AUC for prolonged progression-free survival in GSE65021 beside the main classifier's.

Supplementary Data 52. Head-to-head logistic models in GSE65021 entering pEMT specificity and one other score together, unadjusted and adjusted, with the correlation between the two scores in this cohort.

Supplementary Data 52 (sheet SD52_GSE65021_headtohead). Head-to-head logistic models in GSE65021 entering pEMT specificity and one other score together, unadjusted and adjusted, with the correlation between the two scores in this cohort.

Supplementary Data 53. Logistic models in GSE65021 entering one score oriented away from the epithelial state (MLR-EMT or KS) and one epithelial score (76GS or Puram epithelial differentiation) together, unadjusted and adjusted, with the correlation between the two scores in this cohort.

Supplementary Data 53 (sheet SD53_GSE65021_vs_epithelial). Logistic models in GSE65021 entering one score oriented away from the epithelial state (MLR-EMT or KS) and one epithelial score (76GS or Puram epithelial differentiation) together, unadjusted and adjusted, with the correlation between the two scores in this cohort. MLR-EMT is the published model. Estimates are maximum likelihood, and the Firth estimates are in Supplementary Data 28d.

Supplementary Data 54. Pooled hazard ratio per SD under four specifications (univariable and adjusted, each fixed-effect and random-effects), with standard errors taken directly from the Cox fits, not back-calculated from confidence intervals.

Supplementary Data 54 (sheet SD54_survival_sensitivity). Pooled hazard ratio per SD under four specifications (univariable and adjusted, each fixed-effect and random-effects), with standard errors taken directly from the Cox fits, not back-calculated from confidence intervals.

Supplementary Data 54b (sheet SD54b_sensitivity_per_cohort). The per-cohort estimates behind the sensitivity analysis, univariable and adjusted.

Supplementary Data 54c (sheet SD54c_leave_one_cohort_out). Leave-one-cohort-out random-effects pooling, testing whether either conclusion depends on a single cohort.

Supplementary Data 54d (sheet SD54d_truncation). Pooling after truncating follow-up in every cohort at 36 and 60 months, since median follow-up differs markedly between cohorts.

Supplementary Data 54e (sheet SD54e_gse65858_treatment). GSE65858 stratified by treatment modality (single modality versus multimodal).

Supplementary Data 55. Strict proximity variant: a drug's targets that are themselves seed genes are removed before the distance is computed, so a drug scores only if it lies in the neighbourhood of the programme and not on one of its genes.

Supplementary Data 55 (sheet SD55_strict_proximity_canonical). Canonical pEMT module. Proximity score quartiles and hit counts by approval group after excluding overlapping targets.

Supplementary Data 55b (sheet SD55b_strict_proximity_classifi). Classifier pEMT-high genes. Proximity score quartiles and hit counts by approval group after excluding overlapping targets.

Supplementary Data 55c (sheet SD55c_strict_proximity_pEMT_axi). pEMT-axis module. Proximity score quartiles and hit counts by approval group after excluding overlapping targets.

Supplementary Data 56. Spatial correlations and cellular sources of subtype genes.

Supplementary Data 56 (sheet SD56_spatial_sections). Distribution of spot counts, coverage and within-section correlations across sections by dataset. See SD56b for the patient-weighted results.

Supplementary Data 56b (sheet SD56b_spatial_patients). The same correlations averaged within patient and summarised across the 20 patients, with a two-sided Wilcoxon signed-rank test against zero.

Supplementary Data 56c (sheet SD56c_spatial_gene_sets). Gene sets scored in the spatial analysis. The marker sets share no gene with the Puram pEMT list.

Supplementary Data 56d (sheet SD56d_centroid_genes_by_cell). For the 100 genes with the largest value in each TCGA subtype centroid, the malignant share of mean expression per cell in GSE103322 and GSE150321, and the Spearman correlation between centroid value and malignant share across all centroid genes detected.

Supplementary Data 56e (sheet SD56e_basal_within_malignant). Distributions of Basal, Mesenchymal and core scores for each definition of a malignant-cell profile in GSE103322.

Supplementary Data 56f (sheet SD56f_basal_within_malig_rho). Spearman correlations between the scores of Supplementary Data 56e for each unit of analysis. The patient is the independent unit. Profiles per patient and site include matched primary and nodal samples and are shown for description only.

Supplementary Data 57. External tissue test of the full signature and the malignant core in the Visium sections of GSE268014 (Simkin et al.).

Supplementary Data 57 (sheet SD57_external_per_patient). Paired regression coefficients in the eligible malignant spots of each section, grouped by HPV status. The reference gene lists are in SD57c. Rows in the different sheets have independent ordering.

Supplementary Data 57b (sheet SD57b_external_summary). Primary source for Fig. 1e, f and the abstract. Medians and paired differences, 95% intervals from 10,000 patient resamples, direction counts and two-sided Wilcoxon signed-rank tests.

Supplementary Data 57c (sheet SD57c_external_gene_sets). Gene sets of the external tissue test and the genes removed to avoid overlap between reference and Puram assay features by deposited symbol.

Supplementary Data 57d (sheet SD57d_external_join_report). Join of the GEO count matrices to the authors' spot annotations for each section, with the number of spots, the number analysed and eligibility.

Supplementary Data 57e (sheet SD57e_external_ranking). Ranking of regions within each section: among pairs of regions with a clear difference in the malignant pEMT reference, the share that each score orders the other way, overall and by difference in fibroblast burden.

Supplementary Data 57f (sheet SD57f_external_zones). The per-section model refitted within the authors' edge zone and core zones.

Supplementary Data 58. Head-to-head pEMT comparison in held-out malignant cells.

Summary reports cohort medians, intervals, sign tests and control-panel comparisons. Patients gives within-patient estimates without source identifiers. Matching_balance and Gene_definitions document the controls and target. Each row in Null_patient_correlations gives the cohort medians for the corresponding row of Matched_panels. Excluded_patients summarises exclusions by cohort. Gene_variation identifies constant inputs.

Supplementary Data 59. Paired GeoMx tumour-budding profiles and TCGA histological bud counts.

QC_summary and Core_coverage report segment and gene coverage. Paired_effects and Sensitivity_regression give the paired analyses. Paired_patients and Technical_QC_sensitivity summarise paired differences. TCGA_correlations gives the histological associations. TCGA_pathology reports marginal distributions across 292 cases. Tumour_profiles and Segment_audit summarise region scores and segment retention.

Supplementary Data 60. Head-to-head comparison of the 12-gene malignant core and 28-gene budding signature.

GeoMx_summary gives paired score changes and differences in proportions. GeoMx_Q3 and GeoMx_library summarise scores and contrasts under each normalisation. TCGA_summary reports marginal and partial correlations and secondary discrimination estimates. TCGA_patients gives score and bud-count distributions. Compartment_summary and Compartment_profiles summarise matched tumour and stromal comparisons. Gene_coverage records all assayed genes.

Supplementary Data 61. Comparison of the 12-gene core with the 28-gene budding signature in tissue and malignant cells (Supplementary Fig. 22).

Cell_summary and Cell_patients report correlations in malignant cells. Tissue_summary, Tissue_patients and Absolute_fibroblast give spatial comparisons. Region_ranking records regional errors. Cell_coverage, Cell_references, Tissue_coverage, Tissue_references and Feature_identity document the reference sets. Matched_summary, Matched_panel_medians, TBS_matched_medians, TBS_matched_genes and TBS_match_balance describe the controls. Gene_source reports pooled cell-source shares and Discovery_state reports cell-state contrasts. The revision directory includes the analysis plan and code.
