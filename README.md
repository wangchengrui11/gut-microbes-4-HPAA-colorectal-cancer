# 4-HPAA and colorectal cancer

This repository contains the computational analyses and individual plots for the microbiota, tissue metabolomics, target prediction and transcriptomics results in manuscript version 4. It includes 29 R scripts and 3 Python scripts. Source datasets, curated input tables and rendered figures are supplied separately.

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

R packages depend on the step. Check the imports at the beginning of each script. Key packages include data.table, ggplot2, ragg, vegan, lefser, limma, ropls, Seurat and rhdf5. The Python data extractors require Python 3 and NumPy. The single-cell cache builder also requires h5py. Some plots use Cairo, Arial or Times New Roman.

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
- Set `CRC_PROJECT` to the prepared project directory. Run `04_Fig4_S3_S4/Target_expression/01_F06_05_target_transcriptome.R`. It joins target evidence to a filtered expression table. An absent estimate does not establish a lack of differential expression.
- Run `Final/plot_target_effects.R` for Figure 4C. It reads `Final/60_R/targets18.csv` if present, otherwise `Target_expression/results/F06_05_plotted_data.csv`. To use another results directory, set `CRC_FIGURE_OUT` for both steps. Figure 3 has a different file named `targets18.csv`.
- From `Single_cell/60_R`, run `python extract.py "GEO_DIRECTORY" source` with the original gzipped GSE132465 annotation and UMI matrix. Run `draw.R` in `source` for marker summaries and paired tests. Run `extract_epithelial.R` before `dense.R` for co-detection. The scripts in `Composition/60_R/source` use the corresponding single-cell summaries for cell proportions and sampling information.
- For Figure 4F, put the two gzipped GEO files under `Donor_medians/raw`. In `Donor_medians`, run `python sc_extract.py` and `Rscript --vanilla figure4.R`. Copy `panels/celltype_dotplot_data.csv` into `Final/60_R/source` and run `celltypes.R` there.

## Validation scope

All 29 R scripts and 3 Python scripts passed syntax checks. Eighteen selected runs for Figures 1–4 completed on working copies of project inputs. Some runs started from prepared tables.

Two additional checks covered the upstream scripts. Step 02 ran on a curated species–metabolite table to check the plotting code. Step 03 ran on the two MTBLS8090 MAF files and sample metadata using ropls 1.42.0. It returned 554 RPLC features and 373 HILIC features across 70 specimens, with OPLS-DA Q² values of 0.670 and 0.531, respectively.

On Windows, preserve the system-provided PROCESSOR_ARCHITECTURE variable when launching R from a restricted environment. In the test environment, omitting this variable caused cli 3.6.6 to crash on exit. Both steps exited normally after the variable was restored for the R process.

The full workflow has not been verified end to end. The bulk loader and Figure 5 model listed above remain unavailable.

## Integrity

[SHA256SUMS.txt](SHA256SUMS.txt) covers all 32 R and Python source files. Run `sha256sum -c SHA256SUMS.txt` from the repository root with GNU coreutils. The checks verify file contents. Reproducing the analyses also requires the inputs and dependencies listed above.
