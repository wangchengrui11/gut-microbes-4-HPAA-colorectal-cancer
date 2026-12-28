# 4-HPAA and colorectal cancer

This repository provides the analysis scripts and selected source data supporting the study “Gut microbiota-associated 4-hydroxyphenylacetic acid increases CA I and CA II expression in colorectal cancer cells”.

The computational analyses include gut microbiome profiling, tissue metabolomics, microbe–metabolite association analysis, molecular target prediction, bulk transcriptomics and single-cell transcriptomics.

## Supplementary results by script

Supplementary tables and selected analysis outputs are organised alongside their corresponding scripts. Tables S1–S4 and S6–S8 are provided in Excel format. The source data underlying Table S5 are provided as two CSV files, which can be linked using UniProt accession numbers.

| Table | Contents | Script | Program output |
| --- | --- | --- | --- |
| [S1](01_Fig1_S1/Species/60_R/source/Table_S1_LEfSe.xlsx) | Species-level LEfSe results for the two cohorts | [draw.R](01_Fig1_S1/Species/60_R/source/draw.R) | `LEfSe.csv` |
| [S2](01_Fig1_S1/Species/60_R/source/Table_S2_Cohort_concordance.xlsx) | Species with concordant enrichment across cohorts | [draw.R](01_Fig1_S1/Species/60_R/source/draw.R) | `cross_cohort.csv` |
| [S3](01_Fig1_S1/Species/60_R/source/Table_S3_gutMGene.xlsx) | Literature records linking gut microbes and metabolites | [draw.R](01_Fig1_S1/Species/60_R/source/draw.R) | `gutMGene_records.csv` |
| [S4A](06_Upstream/scripts/Table_S4A_Tissue_metabolomics_RPLC.xlsx) | Colorectal tumour and adjacent mucosa comparisons by RPLC | [main_integrated_multiomics.R](06_Upstream/scripts/main_integrated_multiomics.R) | `legacy_unverified_MTBLS8090_reverse_phase.csv` |
| [S4B](06_Upstream/scripts/Table_S4B_Tissue_metabolomics_HILIC.xlsx) | Colorectal tumour and adjacent mucosa comparisons by HILIC | [main_integrated_multiomics.R](06_Upstream/scripts/main_integrated_multiomics.R) | `legacy_unverified_MTBLS8090_HILIC.csv` |
| S5A–B | Prediction scores, ranks, assay identifiers and inhibition constants | [draw.R](03_Fig3/Final/60_R/source/draw.R) | [targets18.csv](03_Fig3/Final/60_R/source/targets18.csv) |
| S5A | Tissue expression estimates for the shared targets | [01_F06_05_target_transcriptome.R](04_Fig4_S3_S4/Target_expression/01_F06_05_target_transcriptome.R) | [F06_05_plotted_data.csv](04_Fig4_S3_S4/Target_expression/F06_05_plotted_data.csv) |
| [S6](04_Fig4_S3_S4/Single_cell/60_R/source/Table_S6_Sample_QC.xlsx) | Single-cell quality metrics by sample | [draw.R](04_Fig4_S3_S4/Single_cell/60_R/source/draw.R) | `GSE132465_sample_QC.csv` |
| [S7](04_Fig4_S3_S4/Composition/60_R/source/Table_S7_Epithelial_sampling.xlsx) | Epithelial sampling and detection in paired tissues | [plot_extra.R](04_Fig4_S3_S4/Composition/60_R/source/plot_extra.R) | `paired_individual.csv` |
| [S8](04_Fig4_S3_S4/Single_cell/60_R/source/Table_S8_Epithelial_pairs.xlsx) | Paired epithelial expression measurements | [draw.R](04_Fig4_S3_S4/Single_cell/60_R/source/draw.R) | `GSE132465_epithelial_pairs.csv` |

- S4A and S4B correspond to the historical `legacy_de` export in the upstream script. The ID-based analysis in `50_limma/recalculate.R` produces separate outputs. See the data check under Figure 2.
- For S5, `targets18.csv` contains the prediction and biochemical evidence. `F06_05_plotted_data.csv` supplies the tissue estimates. A blank estimate indicates that the filtered expression table did not provide a value.
- For S6, [extract.py](04_Fig4_S3_S4/Single_cell/60_R/extract.py) computes the sample metrics that the single-cell plotting script exports. S7 and S8 cover sampling and paired expression, respectively.
- The RT-qPCR primer list (S9) and the reported perturbation summary (S10) have no generating script in this archive. The Figure 5 directory documents the method only.

## Public datasets

| Analysis | Data sources |
| --- | --- |
| Faecal metagenomics | [Zeller et al. (PRJEB6070)](https://www.ebi.ac.uk/ena/browser/view/PRJEB6070), [Yu et al. (PRJEB10878)](https://www.ebi.ac.uk/ena/browser/view/PRJEB10878) |
| Tissue metabolomics | [MetaboLights MTBLS8090](https://www.ebi.ac.uk/metabolights/MTBLS8090), 35 matched pairs |
| Bulk transcriptomics | [TCGA-COAD](https://portal.gdc.cancer.gov/projects/TCGA-COAD), [GSE39582](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE39582), [GSE41258](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE41258) |
| Single-cell transcriptomics | [GSE132465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132465) |

## Coverage

| Manuscript items | Code | Contents |
| --- | --- | --- |
| Figure 1, Figure S1, Tables S1–S3 | [01_Fig1_S1](01_Fig1_S1/) | Cohort summaries, species rankings, overlap and gutMGene associations |
| Figure 2, Figure S2, Tables S4A–B | [02_Fig2_S2](02_Fig2_S2/) | Feature-level estimates, matched metabolites, species counts and HILIC plots. See the data check below. |
| Figure 3, Table S5 | [03_Fig3](03_Fig3/) | SwissTargetPrediction and SEA results, shared targets, ChEMBL evidence and target network |
| Figure 4, Figures S3–S4, Tables S5A and S6–S8 | [04_Fig4_S3_S4](04_Fig4_S3_S4/) | Bulk expression, cell types, markers, donor summaries and paired comparisons |
| Figure 5, Table S10 | [05_Fig5_Virtual_Perturbation](05_Fig5_Virtual_Perturbation/) | Methods and source names only. The original model script and gene sets are unavailable. |
| Upstream analyses | [06_Upstream](06_Upstream/scripts/) | Diversity, LEfSe, microbial links, tissue PCA and OPLS-DA, bulk and single-cell workflows |
| Optional data check | [07_QC_only](07_QC_only/) | RPLC feature labels and effect estimates |

## Running the analyses

Use a working copy of the input data. Run each command from the directory containing its script unless otherwise indicated. Several scripts overwrite prior exports. The folder numbers group analyses by figure. There is no single command for the complete study.

R packages depend on the step. Check the imports at the beginning of each script. Packages used across the workflows include data.table, ggplot2, ggrepel, scales, jsonlite, ragg, vegan, lefser, limma, ropls, SummarizedExperiment, sva, ComplexHeatmap, circlize, Matrix, future, Seurat and rhdf5. The Python data extractors require Python 3 and NumPy. The single-cell cache builder also requires h5py. Some plots use Cairo, Arial or Times New Roman.

### Upstream analyses

From `06_Upstream/scripts`, replace `PROJECT_ROOT` with the absolute path to a working copy of the project. The original project layout uses `0.data` for raw data, `results` for earlier analyses and `results_formal_20260628` for exports.

```sh
Rscript --vanilla main_integrated_multiomics.R "PROJECT_ROOT" 01
Rscript --vanilla main_integrated_multiomics.R "PROJECT_ROOT" 02
Rscript --vanilla main_integrated_multiomics.R "PROJECT_ROOT" 03
```

- Step 01 reads cohort abundance and metadata files under `0.data/01_metagenomics`.
- Step 02 reads `results/07_gutmgene_metabolic_axis/gutMGene_differential_taxa_linked_metabolites.csv`. Its record counts can include repeat observations. Use the curated pairs in the Figure 1 workflow for distinct species counts.
- Step 03 reads the two MAF files and sample information under `0.data/02_metabolomics/MetaboLights/MTBLS8090` for PCA and OPLS-DA.
- `main_bulk_transcriptomics.R "PROJECT_ROOT"` requires the external loader `PROJECT_ROOT/scripts/run_crc_formal_steps_06_08.R`. This loader is missing. The archived workflow can relax the differential expression thresholds. Check the exported threshold selection table before interpreting the gene counts.
- `main_single_cell_analysis.R "PROJECT_ROOT"` uses GSE132465 for the two UMAPs and the five genes shown in Figure S4B. Set `CRC_FORMAL_PYTHON` to select the interpreter for the sparse cache.

### Figure 1

In `01_Fig1_S1/Species/60_R/source`, supply `inputs/lda.csv`, `inputs/microbe_metabolite.csv` and `inputs/curated_records.csv`. Run `draw.R` followed by `records.R`. The separate Sankey script `Sankey/02_Draw_Sankey.R` reads `01_gutMGene_pairs.csv`. For cohort summaries, `Cohorts/60_R/source/draw.R` reads `inputs/metadata.csv` and `inputs/lda.csv`.

### Figure 2 and the Table S4 data check

1. Put `s_MTBLS8090.txt` and the two MTBLS8090 MAF files in `02_Fig2_S2/50_limma/source`. Run [recalculate.R](02_Fig2_S2/50_limma/recalculate.R) from `50_limma`. It retains the feature IDs through the limma fit and checks the effect estimates against group means.
2. Supply `02_Matched_metabolites.csv` and `03_gutMGene_pairs.csv` in `Panels`. Run [08_Draw_Figures.R](02_Fig2_S2/Panels/08_Draw_Figures.R) there for Figures 2E–F and S2A–B. It reads the two fits from `50_limma` first. The fallback files are `04_RPLC_limma.csv` and `05_HILIC_limma.csv`. Figure S2 uses HILIC data.
3. For a separate RPLC check, [05_check_features.R](07_QC_only/05_check_features.R) uses `01_samples.txt`, `02_RPLC_MAF.tsv`, `03_original_DE.csv` and `04_checked_DE.csv`.

**Feature labels.** The historical export routine in `main_integrated_multiomics.R` sorted statistics by P value before assigning metabolite names in input order. This can pair a name with another feature's statistics. The optional `legacy_de` mode reproduces this behaviour for auditing and writes separate files prefixed `legacy_unverified_`. The ID-based calculation for 4-HPAA (MEDN0097) differs from the archived Table S4A entry. Check the feature ID against the MAF before interpreting that entry.

### Figures 3 and 4

- For prediction inputs, set `CRC_TARGET_BASE` to the directory containing the original database exports and `CRC_PLOT_OUTPUT` to a working output folder. The scripts in `03_Fig3/Source_processing` also read companion 4-pyridoxic acid exports. Use the 4-HPAA results for Figure 3.
- Run `draw.R` in `03_Fig3/Final/60_R/source` with `A_Swiss_4HPAA_all_single_proteins.csv`, `B_SEA_4-HPAA_all_human.csv`, `C_ChEMBL_human_record_audit.csv`, `prediction_set_membership.csv` and `check18.csv` in that directory.
- Set `CRC_PROJECT` to the prepared project directory. The target reader expects `05_metabolite_target_prediction/自己做的结果/` beneath that directory. Adjust the relative path in `00_read_evidence.R` if your layout differs. Run `04_Fig4_S3_S4/Target_expression/01_F06_05_target_transcriptome.R`. It joins target evidence to a filtered expression table. An absent estimate does not establish a lack of differential expression.
- Run `Final/plot_target_effects.R` for Figure 4C. It reads `Final/60_R/targets18.csv` if present, otherwise `Target_expression/results/F06_05_plotted_data.csv`. To use another results directory, set `CRC_FIGURE_OUT` for both steps. To plot the supplied data without rebuilding the expression table, copy [F06_05_plotted_data.csv](04_Fig4_S3_S4/Target_expression/F06_05_plotted_data.csv) to `04_Fig4_S3_S4/Target_expression/results/`. Figure 3 has a different file named `targets18.csv`.
- From `Single_cell/60_R`, run `python extract.py "GEO_DIRECTORY" source` with the original gzipped GSE132465 annotation and UMI matrix. Run `draw.R` in `source` for marker summaries and paired tests. For co-detection, place one copy of each compressed GEO input under `Single_cell/` and run `extract_epithelial.R` before `dense.R` from `Single_cell/60_R/source/`. The alternate `extract_from_GEO.py` expects the original archive layout. The scripts in `Composition/60_R/source` use the corresponding single-cell summaries for cell proportions and sampling information.
- For Figure 4F, put the two gzipped GEO files under `Donor_medians/raw`. In `Donor_medians`, run `python sc_extract.py` and `Rscript --vanilla figure4.R`. Copy `panels/celltype_dotplot_data.csv` into `Final/60_R/source` and run `celltypes.R` there.

## Validation scope

The eight workbooks were checked against program outputs, allowing for numeric precision in Excel. The two S5 source tables were checked against the 18 shared targets and both reported inhibition constants. These checks cover the tabulated results.

All 29 R scripts and 3 Python scripts passed syntax checks. Eighteen selected runs for Figures 1–4 completed on working copies of project inputs. Some runs started from prepared tables.

Two additional checks covered the upstream scripts. Step 02 ran on a curated species–metabolite table to check the plotting code. Step 03 ran on the two MTBLS8090 MAF files and sample metadata using ropls 1.42.0. It returned 554 RPLC features and 373 HILIC features across 70 specimens, with OPLS-DA Q² values of 0.670 and 0.531, respectively.

On Windows, preserve the system-provided PROCESSOR_ARCHITECTURE variable when launching R from a restricted environment. In the test environment, omitting this variable caused cli 3.6.6 to crash on exit. Both steps exited normally after the variable was restored for the R process.

The full workflow has not been verified end to end. The bulk loader and Figure 5 model listed above remain unavailable.

## Integrity

[SHA256SUMS.txt](SHA256SUMS.txt) covers 32 source files, eight workbooks and two CSV outputs. Run `sha256sum -c SHA256SUMS.txt` from the repository root with GNU coreutils. The checks verify file contents. Reproducing the analyses also requires the inputs and dependencies listed above.
