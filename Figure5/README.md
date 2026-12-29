# Figure 5 and Table S10

`run_virtual_perturbation.py` models changes in CA1 and CA2 expression in colorectal tumour epithelial cells from [GSE132465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132465). The model uses within-patient co-expression to predict responses to six individual or joint perturbations. These predictions do not establish causal effects.

## Recreate the panels and tables

Run from the repository root with Python 3.12. The following commands use the three included summary tables and require no GEO download.

```sh
python -m pip install -r Figure5/requirements.txt
python Figure5/run_virtual_perturbation.py --plot-only
```

| Summary file | Contents | Used for |
| --- | --- | --- |
| `pathway_effects_by_subtype.tsv` | Predicted pathway changes by CMS subtype | Figure 5A–B |
| `top_predicted_gene_effects.tsv` | Top 30 genes per condition by absolute mean change | Figure 5C–H (top 12), Table S10B (top gene) |
| `pathway_effects_patient_summary.tsv` | Summary across patients of their mean predicted pathway changes | Figure 5I, Tables S10A and S10C |

## Repeat the full analysis

Download the two processed files below from GEO and place them in `Figure5/data/` without decompressing them.

- `GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz`
- `GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz`

```sh
python Figure5/run_virtual_perturbation.py
```

To use files elsewhere, pass `--matrix` and `--annotation` with their paths. The default sampling cap of 180 cells per sample and seed 132465 select 3,959 of 17,469 tumour epithelial cells from 23 patients. Table S10C reports nominal two-sided Wilcoxon signed-rank P values for the selected comparisons.

Both modes write three panel groups (A–B, C–H and I) as PDF and PNG files and export the three Table S10 CSVs under `Figure5/output/`. The full run also writes the three TSVs and analysis metadata. Use `--outdir` to choose another output directory.
