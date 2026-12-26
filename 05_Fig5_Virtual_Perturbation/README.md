# Figure 5 and Table S10 | In silico perturbation of CA1 and CA2

**Documentation only.** The analysis notes name `scripts/run_virtual_perturbation.py` as the program for model fitting, summaries and plotting. The original Python program, gene-set definitions and numerical exports are missing from this archive. The single-cell expression scripts for Figure 4 do not reproduce this model.

## Data and model

The input was the processed raw UMI matrix and cell annotations for [GSE132465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132465). Of 17,469 tumour epithelial cells from 23 patients, 3,959 were selected by deterministic sampling to balance specimens and consensus molecular subtypes (CMS).

The analysis used log1p-transformed counts normalised to 10,000 UMIs per cell. Changes in CA1 and CA2 expression were simulated separately and jointly across six conditions. Knockdown-like states used the 10th percentile in tumour epithelium. Overexpression-like states used the higher of the tumour and matched normal epithelial 90th percentiles, capped at three standard deviations above the mean.

Regression on within-patient expression differences yielded predicted changes in standardised expression and gene set scores. These estimates describe co-expression patterns. They do not establish causal effects of gene perturbation or simulate direct exposure to 4-HPAA.

## Figure and table provenance

The source names below refer to external files described in the analysis notes.

| Manuscript panels | Source name | Summary |
| --- | --- | --- |
| Fig. 5A,B | `Figure2_virtual_perturbation_pathways` | Predicted pathway changes and responses by CMS |
| Fig. 5C–H | `Figure3_downstream_gene_effects` | Predicted gene responses in the six conditions |
| Fig. 5I | `Figure4_patient_consistency` | Patient-level summaries of predicted changes |
| Table S10A,C | `pathway_effects_patient_summary.tsv` | Patient medians and exploratory two-sided Wilcoxon signed-rank P values |
| Table S10B | `top_predicted_gene_effects.tsv` | Gene with the largest absolute mean predicted change in each condition |

Table S10 was transcribed from the supplied report. The TSV filenames identify the underlying outputs described in its companion notes. Reproducing the calculations requires the original program, the matching input files, gene sets and software environment.
