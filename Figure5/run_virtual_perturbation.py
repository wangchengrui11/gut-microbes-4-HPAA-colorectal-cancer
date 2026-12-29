#!/usr/bin/env python
"""GSE132465: in silico perturbation of CA1 and CA2 (Figure 5 and Table S10).

Run with --plot-only to use the included summary tables, or supply the two GEO
inputs with --matrix and --annotation to fit the model and generate the tables.
The original workflow has been restricted to the manuscript panels. Regression
coefficients describe within-patient co-expression, not causal effects of gene
editing or cellular exposure to 4-HPAA.
"""

from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import wilcoxon

HERE = Path(__file__).resolve().parent
MATRIX = "GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz"
ANNOTATION = "GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz"
SUBTYPE_FILE = "pathway_effects_by_subtype.tsv"
GENE_FILE = "top_predicted_gene_effects.tsv"
PATIENT_FILE = "pathway_effects_patient_summary.tsv"

GENESETS = {
    "Wnt_beta_catenin": ["CTNNB1", "APC", "AXIN1", "LRP6", "TCF7L2", "MYC", "CCND1", "LGR5", "ASCL2", "RNF43", "SOX9"],
    "EMT": ["VIM", "FN1", "COL1A1", "COL3A1", "COL5A1", "SNAI1", "SNAI2", "ZEB1", "ZEB2", "TWIST1", "MMP2", "MMP9"],
    "Hypoxia": ["HIF1A", "VEGFA", "CA9", "LDHA", "PGK1", "ENO1", "HK2", "PDK1", "BNIP3", "SLC2A1"],
    "Glycolysis": ["ALDOA", "ENO1", "GAPDH", "HK2", "LDHA", "PFKP", "PGK1", "PKM", "TPI1"],
    "OxPhos": ["ATP5F", "ATP5MC1", "COX4I1", "NDUFA1", "NDUFB8", "NDUFS1", "SDHA", "UQCRC1", "VDAC1"],
    "Cell_cycle": ["MKI67", "TOP2A", "PCNA", "MCM2", "MCM6", "CCNB1", "CDC20", "UBE2C", "BIRC5", "CDK1"],
    "TGF_beta": ["TGFB1", "TGFBR1", "SMAD2", "SMAD3", "SMAD4", "SERPINE1", "COL1A1", "COL3A1", "CTGF"],
    "TNFa_NFkB": ["NFKB1", "RELA", "NFKBIA", "TNFAIP3", "CXCL8", "IL6", "ICAM1", "BCL2A1"],
    "IFN_gamma": ["IFNG", "STAT1", "IRF1", "CXCL9", "CXCL10", "HLA-B", "HLA-C", "GBP1"],
    "Apoptosis": ["BAX", "BCL2", "CASP3", "CASP8", "FAS", "BBC3", "PMAIP1", "BCL2L11", "TNFRSF10B"],
    "Goblet_mucin": ["MUC2", "SPINK4", "TFF3", "CLCA1", "AGR2", "REG4", "KLF4", "ATOH1"],
    "Stemness": ["LGR5", "ASCL2", "OLFM4", "SMOC2", "PROM1", "EPCAM", "SOX9", "BMI1", "CD44"],
}


CONDITION_ORDER = ["CA1_KD", "CA1_OE", "CA2_KD", "CA2_OE", "CA1_CA2_KD", "CA1_CA2_OE"]
CONDITION_LABELS = {
    "CA1_KD": "CA1 KD-like", "CA1_OE": "CA1 OE-like",
    "CA2_KD": "CA2 KD-like", "CA2_OE": "CA2 OE-like",
    "CA1_CA2_KD": "CA1+CA2 KD-like", "CA1_CA2_OE": "CA1+CA2 OE-like",
}
CONDITION_COLORS = {
    "CA1_KD": "#2166AC", "CA1_OE": "#B2182B",
    "CA2_KD": "#4393C3", "CA2_OE": "#D6604D",
    "CA1_CA2_KD": "#053061", "CA1_CA2_OE": "#67001F",
}
SCORE_LABELS = {
    "Wnt_beta_catenin": "Wnt/β-catenin", "EMT": "EMT", "Hypoxia": "Hypoxia",
    "Glycolysis": "Glycolysis", "OxPhos": "OxPhos", "Cell_cycle": "Cell cycle",
    "TGF_beta": "TGF-β", "TNFa_NFkB": "TNFα/NF-κB", "IFN_gamma": "IFN-γ",
    "Apoptosis": "Apoptosis", "Goblet_mucin": "Goblet/mucin", "Stemness": "Stemness",
}


def set_publication_style() -> None:
    sns.set_theme(style="white", context="paper")
    mpl.rcParams.update({
        "font.family": ["Arial", "DejaVu Sans"],
        "font.size": 8.5,
        "axes.titlesize": 10,
        "axes.labelsize": 9,
        "axes.linewidth": 0.8,
        "axes.titleweight": "bold",
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 7.5,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.dpi": 600,
    })


def panel_label(ax: plt.Axes, label: str) -> None:
    ax.text(-0.12, 1.05, label, transform=ax.transAxes, fontsize=11, fontweight="bold", va="top", ha="left")


def read_header(path: Path) -> list[str]:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        return fh.readline().rstrip("\n\r").split("\t")


def find_gene_rows(path: Path, wanted: set[str] | None = None) -> dict[str, int]:
    rows: dict[str, int] = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        next(fh)
        for line_no, line in enumerate(fh, start=1):
            gene = line.split("\t", 1)[0]
            if wanted is None or gene in wanted:
                rows.setdefault(gene, line_no)
    return rows


def read_rows(path: Path, row_map: dict[str, int], column_positions: list[int]) -> tuple[list[str], np.ndarray]:
    wanted_lines = {line_no: gene for gene, line_no in row_map.items()}
    out_names: list[str] = []
    out_values: list[np.ndarray] = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        next(fh)
        for line_no, line in enumerate(fh, start=1):
            if line_no not in wanted_lines:
                continue
            parts = line.rstrip("\n\r").split("\t")
            vals = np.asarray([parts[pos] for pos in column_positions], dtype=np.float32)
            out_names.append(wanted_lines[line_no])
            out_values.append(vals)
    if not out_values:
        return [], np.empty((0, len(column_positions)), dtype=np.float32)
    return out_names, np.vstack(out_values)


def selected_columns(annotation: pd.DataFrame) -> pd.DataFrame:
    """Return the complete tumor epithelial annotation before balanced sampling."""
    epi = annotation[(annotation["Class"] == "Tumor") & (annotation["Cell_type"] == "Epithelial cells")].copy()
    epi = epi.drop_duplicates("Index").reset_index(drop=True)
    return epi


def balanced_subset(meta: pd.DataFrame, n_per_sample: int = 180, seed: int = 132465) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    picked = []
    for sample, g in meta.groupby("Sample", sort=True):
        if len(g) <= n_per_sample:
            picked.append(g)
            continue
        groups = []
        for _, sg in g.groupby("Cell_subtype", sort=True):
            n = min(len(sg), max(1, int(round(n_per_sample * len(sg) / len(g)))))
            groups.append(sg.sample(n=n, random_state=int(rng.integers(1, 2**31 - 1))))
        h = pd.concat(groups, axis=0).drop_duplicates("Index")
        if len(h) > n_per_sample:
            h = h.sample(n=n_per_sample, random_state=int(rng.integers(1, 2**31 - 1)))
        picked.append(h)
    return pd.concat(picked, axis=0).sort_index().reset_index(drop=True)


def pandas_matrix_chunks(path: Path, positions: list[int], chunksize: int = 250):
    # pandas returns selected columns in file order. Keep them aligned with the annotation.
    usecols = [0] + positions
    # A scalar dtype also applies to the gene-name index in pandas and fails on
    # symbols such as A1BG. Use a positional dtype mapping for numeric columns.
    header = read_header(path)
    numeric_dtype = {header[pos]: np.float32 for pos in positions}
    columns = [header[p] for p in positions]
    with pd.read_csv(path, sep="\t", header=0, index_col=0, usecols=usecols,
                     chunksize=chunksize, dtype=numeric_dtype) as reader:
        for chunk in reader:
            yield chunk if list(chunk.columns) == columns else chunk.loc[:, columns]


def library_sizes(path: Path, positions: list[int]) -> np.ndarray:
    sums = None
    for chunk in pandas_matrix_chunks(path, positions):
        arr = chunk.to_numpy(dtype=np.float64, copy=False)
        part = np.nansum(arr, axis=0)
        if sums is None:
            sums = part
        else:
            sums += part
    if sums is None:
        raise RuntimeError("The count matrix could not be read.")
    return np.maximum(sums, 1.0)


def scan_correlations(path: Path, positions: list[int], libs: np.ndarray, targets: np.ndarray) -> pd.DataFrame:
    """Scan all genes and calculate expression/correlation statistics in chunks."""
    target_z = targets - targets.mean(axis=1, keepdims=True)
    target_norm = np.sqrt(np.sum(target_z * target_z, axis=1))
    rows = []
    for chunk in pandas_matrix_chunks(path, positions):
        raw = chunk.to_numpy(dtype=np.float32, copy=False)
        norm = np.log1p(raw / libs[None, :] * 1.0e4)
        mean = norm.mean(axis=1)
        centered = norm - mean[:, None]
        ss = np.sqrt(np.sum(centered * centered, axis=1))
        corrs = np.column_stack([(centered @ target_z[i]) / np.maximum(ss * target_norm[i], 1e-9) for i in range(targets.shape[0])])
        detection = (raw > 0).mean(axis=1)
        part = pd.DataFrame({"gene": chunk.index.astype(str), "mean_logCP10k": mean, "detection": detection})
        for i, name in enumerate(["CA1", "CA2"]):
            part[f"cor_{name}"] = corrs[:, i]
        rows.append(part)
    return pd.concat(rows, ignore_index=True)


def normalize(raw: np.ndarray, libs: np.ndarray) -> np.ndarray:
    return np.log1p(raw / libs[None, :] * 1.0e4).astype(np.float32)


def pathway_scores(z: np.ndarray, genes: list[str], gene_sets: dict[str, list[str]]) -> pd.DataFrame:
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    scores = {}
    for name, members in gene_sets.items():
        idx = [gene_to_idx[g] for g in members if g in gene_to_idx]
        if len(idx) >= 3:
            scores[name] = z[:, idx].mean(axis=1)
    return pd.DataFrame(scores)


def one_sample_p(values: np.ndarray) -> float:
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if len(values) < 4 or np.allclose(values, 0):
        return 1.0
    return float(wilcoxon(values, alternative="two-sided", zero_method="wilcox", method="auto").pvalue)


def summarize_condition(delta: np.ndarray, condition: str, score_names: list[str], meta: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    long = []
    for j, score in enumerate(score_names):
        vals = delta[:, j]
        for subtype, g in meta.groupby("Cell_subtype", sort=True):
            ii = g.index.to_numpy()
            v = vals[ii]
            if len(v) == 0:
                continue
            long.append({"condition": condition, "subtype": subtype, "score": score, "n_cells": len(v), "mean_delta": float(np.mean(v)), "median_delta": float(np.median(v)), "q025": float(np.quantile(v, .025)), "q975": float(np.quantile(v, .975))})
    patient = []
    for j, score in enumerate(score_names):
        vals = delta[:, j]
        patient_means = meta.assign(_v=vals).groupby("Patient", sort=True)["_v"].mean().to_numpy()
        patient.append({"condition": condition, "score": score, "n_patients": len(patient_means), "mean_patient_delta": float(np.mean(patient_means)), "median_patient_delta": float(np.median(patient_means)), "q025": float(np.quantile(patient_means, .025)), "q975": float(np.quantile(patient_means, .975)), "wilcoxon_p": one_sample_p(patient_means)})
    return pd.DataFrame(long), pd.DataFrame(patient)


def savefig(fig: plt.Figure, outbase: Path) -> None:
    fig.savefig(outbase.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    fig.savefig(outbase.with_suffix(".png"), dpi=600, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def plot_5ab(effect_subtype: pd.DataFrame, outbase: Path) -> None:
    set_publication_style()
    plot = effect_subtype.copy()
    plot["condition"] = pd.Categorical(plot["condition"], categories=CONDITION_ORDER, ordered=True)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.1), gridspec_kw={"width_ratios": [1.4, 1]}, constrained_layout=True)
    heat = (plot
            .groupby(["score", "condition"], observed=False)["mean_delta"]
            .mean().unstack("condition").reindex(columns=CONDITION_ORDER))
    vmax = max(0.1, float(np.nanmax(np.abs(heat.to_numpy()))))
    heat.index = [SCORE_LABELS.get(str(x), str(x)) for x in heat.index]
    heat.columns = [CONDITION_LABELS.get(str(x), str(x)) for x in heat.columns]
    sns.heatmap(heat, cmap="vlag", center=0, vmin=-vmax, vmax=vmax, linewidths=.25, linecolor="white", annot=True, fmt=".2f", annot_kws={"fontsize": 6.5}, ax=axes[0], cbar_kws={"label": "Predicted Δ pathway score (z)"})
    axes[0].set_xlabel("Condition (mean across CMS subtypes)")
    axes[0].set_ylabel("")
    axes[0].set_xticklabels(list(heat.columns), rotation=35, ha="right", fontsize=8)
    axes[0].tick_params(axis="y", labelrotation=0, labelsize=8)
    # Rank pathways by the range of the subtype means across conditions.
    var = plot.groupby("score", observed=False)["mean_delta"].apply(lambda x: float(np.nanmax(x) - np.nanmin(x))).sort_values(ascending=False)
    chosen = list(var.head(min(6, len(var))).index)
    dot = plot[plot["score"].isin(chosen)].copy()
    dot["score_label"] = dot["score"].map(SCORE_LABELS)
    np.random.seed(132465)  # Reproducible display jitter only.
    sns.stripplot(data=dot, x="mean_delta", y="score_label", hue="condition", dodge=False, jitter=0.10, size=5, alpha=.82, ax=axes[1], palette=CONDITION_COLORS)
    axes[1].axvline(0, color="black", lw=.8)
    axes[1].set_xlabel("Mean predicted Δ score")
    axes[1].set_ylabel("")
    handles, labels = axes[1].get_legend_handles_labels()
    axes[1].legend(handles, [CONDITION_LABELS.get(x, x) for x in labels], frameon=False, fontsize=7, title=None, bbox_to_anchor=(1.02, 1), loc="upper left")
    panel_label(axes[0], "A")
    panel_label(axes[1], "B")
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
    savefig(fig, outbase)


def plot_5ch(top_effects: pd.DataFrame, outbase: Path) -> None:
    set_publication_style()
    conds = CONDITION_ORDER
    fig, axes = plt.subplots(2, 3, figsize=(11.3, 7.2), constrained_layout=True, sharex=False)
    for ax, condition in zip(axes.flat, conds):
        d = top_effects[top_effects["condition"] == condition].copy()
        d["abs"] = d["mean_delta"].abs()
        d = d.sort_values("abs", ascending=False).head(12).sort_values("mean_delta")
        ax.barh(d["gene"], d["mean_delta"], color=CONDITION_COLORS[condition], alpha=.88)
        ax.axvline(0, color="black", lw=.7)
        ax.set_title(CONDITION_LABELS[condition], loc="left", fontweight="bold", fontsize=10)
        ax.set_xlabel("Predicted mean Δ z")
        ax.set_ylabel("")
        ax.tick_params(axis="y", labelsize=7)
        ax.spines[["top", "right"]].set_visible(False)
    for label, ax in zip(["C", "D", "E", "F", "G", "H"], axes.flat):
        panel_label(ax, label)
    savefig(fig, outbase)


def plot_5i(patient_summary: pd.DataFrame, outbase: Path) -> None:
    set_publication_style()
    focus = ["Hypoxia", "Glycolysis", "Wnt_beta_catenin", "EMT", "Cell_cycle", "Goblet_mucin"]
    d = patient_summary[patient_summary["score"].isin(focus)].copy()
    d["condition"] = pd.Categorical(d["condition"], categories=CONDITION_ORDER, ordered=True)
    d["score_label"] = d["score"].map(SCORE_LABELS)
    fig, ax = plt.subplots(figsize=(10.6, 5.7), constrained_layout=True)
    score_order = [SCORE_LABELS[x] for x in focus]
    sns.pointplot(data=d, x="condition", y="median_patient_delta", hue="score_label", hue_order=score_order, dodge=.5, linestyle="none", errorbar=None, palette="colorblind", ax=ax)
    ax.axhline(0, color="black", lw=.8)
    ax.set_xlabel("")
    ax.set_ylabel("Median patient-level predicted Δ score")
    ax.set_xticks(np.arange(len(CONDITION_ORDER)))
    ax.set_xticklabels([CONDITION_LABELS[x] for x in CONDITION_ORDER], rotation=35, ha="right")
    ax.legend(frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    panel_label(ax, "I")
    savefig(fig, outbase)


def fit_model(matrix: Path, annotation_path: Path, out: Path, cap: int):
    annotation = pd.read_csv(annotation_path, sep="\t")
    required = {"Index", "Patient", "Sample", "Class", "Cell_type", "Cell_subtype"}
    if not required.issubset(annotation.columns):
        raise ValueError(f"Missing annotation columns: {sorted(required - set(annotation.columns))}")
    if annotation["Index"].duplicated().any():
        raise ValueError("Expected one annotation row per cell.")
    epi_full = selected_columns(annotation)
    # Balance the analysis population by sample and CMS subtype. This retains
    # every patient while preventing high-cell-yield samples from dominating the
    # co-expression model and keeps the very wide GEO text matrix tractable.
    epi = balanced_subset(epi_full, n_per_sample=cap)
    header = read_header(matrix)
    col_to_pos = {name: i for i, name in enumerate(header)}
    missing_cells = sorted(set(epi["Index"]) - set(col_to_pos))
    if missing_cells:
        raise RuntimeError(f"{len(missing_cells)} annotation cell IDs were not found in the matrix; first IDs: {missing_cells[:3]}")
    positions = [col_to_pos[x] for x in epi["Index"]]
    if not positions or min(positions) < 1 or len(col_to_pos) != len(header):
        raise ValueError("Expected unique cell columns after the gene identifier column.")
    if epi[["Patient", "Sample", "Cell_subtype"]].isna().any().any():
        raise ValueError("Missing patient, sample or subtype for a selected cell.")
    print(f"Selected {len(epi):,} of {len(epi_full):,} tumour epithelial cells from "
          f"{epi['Patient'].nunique()} patients.", flush=True)
    print("Reading target genes and library sizes...", flush=True)
    target_rows = find_gene_rows(matrix, {"CA1", "CA2"})
    if not {"CA1", "CA2"}.issubset(target_rows):
        raise RuntimeError(f"CA1/CA2 not found in matrix; found: {sorted(target_rows)}")
    target_names_all, target_all_raw = read_rows(matrix, {"CA1": target_rows["CA1"], "CA2": target_rows["CA2"]}, positions)
    target_all_raw = target_all_raw[[target_names_all.index("CA1"), target_names_all.index("CA2")]]
    libs = library_sizes(matrix, positions)
    target_all = normalize(target_all_raw, libs)

    # Genome-wide co-expression scan to define a reproducible, data-driven panel.
    # Recompute for these inputs instead of reusing an existing scan.
    print("Scanning gene correlations...", flush=True)
    stats = scan_correlations(matrix, positions, libs, target_all)
    available = set(stats["gene"].astype(str))
    panel = set(["CA1", "CA2"])
    for genes in GENESETS.values():
        panel.update(g for g in genes if g in available)
    for col in ["cor_CA1", "cor_CA2"]:
        s = stats[stats["detection"] >= 0.03].sort_values(col, ascending=False)
        panel.update(s.head(250)["gene"].tolist())
        panel.update(s.tail(250)["gene"].tolist())
    panel = sorted(panel.intersection(available))

    gene_to_line = find_gene_rows(matrix, set(panel))
    gene_names, panel_raw = read_rows(matrix, gene_to_line, positions)
    order = [g for g in panel if g in gene_names]
    order_idx = [gene_names.index(g) for g in order]
    panel_raw = panel_raw[order_idx]
    panel_norm = normalize(panel_raw, libs)
    X = panel_norm.T.astype(np.float64)
    gene_names = order
    means = X.mean(axis=0)
    sds = X.std(axis=0, ddof=1)
    sds[sds < 1e-6] = 1.0
    Z = (X - means[None, :]) / sds[None, :]
    gi = {g: i for i, g in enumerate(gene_names)}
    target_ix = [gi["CA1"], gi["CA2"]]

    meta = epi.reset_index(drop=True).copy()

    # Estimate gene response coefficients after subtracting patient-specific means.
    patient_codes = pd.Categorical(meta["Patient"]).codes
    X_res = Z.copy()
    T = Z[:, target_ix]
    T_res = T.copy()
    for code in np.unique(patient_codes):
        ii = patient_codes == code
        X_res[ii] -= X_res[ii].mean(axis=0, keepdims=True)
        T_res[ii] -= T_res[ii].mean(axis=0, keepdims=True)
    reg = (T_res.T @ T_res) / max(len(meta) - 1, 1)
    reg += np.eye(2) * 0.05
    B = ((X_res.T @ T_res) / max(len(meta) - 1, 1)) @ np.linalg.inv(reg)
    B[target_ix, :] = np.eye(2)

    # CA1 is almost completely undetected in the tumor epithelial cells of this
    # cohort. To make the overexpression scenario informative,
    # anchor the high state to the q90 of the pooled normal epithelial cells. Their
    # counts are normalized with the median tumor-epithelial library size; this
    # keeps the scale comparable without introducing a second full matrix pass.
    normal_ids = annotation.loc[(annotation["Class"] == "Normal") & (annotation["Cell_type"] == "Epithelial cells"), "Index"].tolist()
    normal_pos = [col_to_pos[x] for x in normal_ids]
    normal_names, normal_raw = read_rows(matrix, {"CA1": target_rows["CA1"], "CA2": target_rows["CA2"]}, normal_pos)
    if normal_raw.shape[1] == 0:
        raise RuntimeError(f"Matched-normal epithelial target rows were not recovered; n_normal_columns={len(normal_pos)}, rows={normal_names}")
    normal_raw = normal_raw[[normal_names.index("CA1"), normal_names.index("CA2")]]
    normal_norm = normalize(normal_raw, np.repeat(float(np.median(libs)), len(normal_pos)))
    normal_z = (normal_norm.T - means[target_ix][None, :]) / sds[target_ix][None, :]
    high_anchor = np.maximum(np.quantile(T, 0.90, axis=0), np.quantile(normal_z, 0.90, axis=0))
    # Limit the counterfactual to a 3-SD state to avoid unstable extrapolation
    # for a gene with near-complete tumor dropout (especially CA1).
    target_q = {"low": np.quantile(T, 0.10, axis=0), "high": np.minimum(high_anchor, 3.0)}
    conditions = {
        "CA1_KD": ([0], "low"), "CA1_OE": ([0], "high"),
        "CA2_KD": ([1], "low"), "CA2_OE": ([1], "high"),
        "CA1_CA2_KD": ([0, 1], "low"), "CA1_CA2_OE": ([0, 1], "high"),
    }
    counterfactuals: dict[str, np.ndarray] = {}
    deltas: dict[str, np.ndarray] = {}
    for condition, (target_ids, direction) in conditions.items():
        q = target_q[direction][target_ids]
        current = T[:, target_ids]
        delta_t = q[None, :] - current
        cf = Z + delta_t @ B[:, target_ids].T
        cf[:, [target_ix[i] for i in target_ids]] = q[None, :]
        counterfactuals[condition] = cf
        deltas[condition] = cf - Z

    scores_base = pathway_scores(Z, gene_names, GENESETS)
    score_names = list(scores_base.columns)
    score_results = []
    patient_results = []
    for condition, cf in counterfactuals.items():
        scores_cf = pathway_scores(cf, gene_names, GENESETS)
        common = [x for x in score_names if x in scores_cf.columns]
        delta_score = scores_cf[common].to_numpy() - scores_base[common].to_numpy()
        a, b = summarize_condition(delta_score, condition, common, meta)
        score_results.append(a)
        patient_results.append(b)
    effect_subtype = pd.concat(score_results, ignore_index=True)
    patient_summary = pd.concat(patient_results, ignore_index=True)

    # Top predicted downstream genes for each perturbation.
    top_rows = []
    target_set = {"CA1", "CA2"}
    for condition, d in deltas.items():
        mean_d = d.mean(axis=0)
        for idx in np.argsort(np.abs(mean_d))[::-1]:
            gene = gene_names[idx]
            if gene in target_set:
                continue
            top_rows.append({"condition": condition, "gene": gene, "mean_delta": float(mean_d[idx]), "abs_mean_delta": float(abs(mean_d[idx]))})
            if sum(r["condition"] == condition for r in top_rows) >= 30:
                break
    top_effects = pd.DataFrame(top_rows)

    metadata = {
        "seed": 132465,
        "cells_per_sample_cap": cap,
        "dataset": "GSE132465",
        "analysis_population": "Tumor epithelial cells",
        "n_tumor_epithelial_cells_full": int(len(epi_full)),
        "n_tumor_epithelial_cells_analyzed": int(len(meta)),
        "n_patients": int(meta["Patient"].nunique()),
        "subtype_counts": meta["Cell_subtype"].value_counts().to_dict(),
        "model_genes": int(len(gene_names)),
        "perturbation_definition": "CA1/CA2 target expression set to tumor-epithelial q10 (KD-like); OE-like states use the larger of tumor q90 and pooled normal epithelial q90, capped at +3 SD to avoid unstable extrapolation for CA1's near-complete tumor dropout. Downstream change propagated with within-patient gene-target regression.",
        "important_caveat": "These are co-expression-based counterfactuals, not causal experimental estimates.",
    }
    (out / "analysis_metadata.json").write_text(json.dumps(metadata, ensure_ascii=False, indent=2), encoding="utf-8")
    for table, name in [(effect_subtype, SUBTYPE_FILE), (top_effects, GENE_FILE),
                        (patient_summary, PATIENT_FILE)]:
        table.to_csv(out / name, sep="\t", index=False, lineterminator="\n")
    return effect_subtype, top_effects, patient_summary


def export_s10(genes: pd.DataFrame, patients: pd.DataFrame, out: Path) -> None:
    """Export the three manuscript subsets at the precision used in Table S10."""
    by_score = patients.set_index(["condition", "score"], verify_integrity=True)
    pathways = ["Glycolysis", "Hypoxia", "OxPhos", "Apoptosis"]
    medians, leaders, tests = [], [], []

    def rounded(x):
        v = f"{x:.3f}"
        return "0.000" if v == "-0.000" else v

    for condition in CONDITION_ORDER:
        label = CONDITION_LABELS[condition]
        values = [by_score.at[(condition, k), "median_patient_delta"] for k in pathways]
        medians.append([label, *map(rounded, values)])
        group = genes.loc[genes["condition"] == condition]
        top = group.loc[group["mean_delta"].abs().idxmax()]
        leaders.append([label, top["gene"], rounded(top["mean_delta"])])

    for condition in ["CA1_CA2_KD", "CA1_CA2_OE", "CA2_OE"]:
        for score in pathways[:3]:
            row = by_score.loc[(condition, score)]
            tests.append([CONDITION_LABELS[condition], score, rounded(row["median_patient_delta"]),
                          f"{row['wilcoxon_p']:.2e}"])

    for name, rows, fields in [
        ("Table_S10A_pathway_medians.csv", medians, ["Condition", *pathways]),
        ("Table_S10B_top_gene.csv", leaders, ["Condition", "Gene", "Mean_predicted_change_z"]),
        ("Table_S10C_pathway_tests.csv", tests,
         ["Condition", "Pathway", "Median_predicted_change", "Nominal_Wilcoxon_P"]),
    ]:
        pd.DataFrame(rows, columns=fields).to_csv(out / name, index=False, lineterminator="\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", type=Path, default=HERE / "data" / MATRIX)
    parser.add_argument("--annotation", type=Path, default=HERE / "data" / ANNOTATION)
    parser.add_argument("--outdir", type=Path, default=HERE / "output")
    parser.add_argument("--cells-per-sample", "--visual-cells-per-sample", dest="cap", type=int,
                        default=180, help="Maximum number of tumour epithelial cells per sample (default 180).")
    parser.add_argument("--plot-only", action="store_true",
                        help="Recreate the plots and Table S10 from the three supplied TSVs without refitting.")
    args = parser.parse_args()
    out = args.outdir.resolve()
    if out == HERE:
        parser.error("Use a separate output directory to protect the supplied tables.")
    if args.cap <= 0:
        parser.error("--cells-per-sample must be positive.")
    if not args.plot_only:
        for path in (args.matrix, args.annotation):
            if not path.is_file():
                parser.error(f"Missing input {path}. Provide the GSE132465 files or use --plot-only.")
    out.mkdir(parents=True, exist_ok=True)
    if args.plot_only:
        subtype, genes, patients = (
            pd.read_csv(HERE / name, sep="\t", float_precision="round_trip")
            for name in [SUBTYPE_FILE, GENE_FILE, PATIENT_FILE]
        )
    else:
        subtype, genes, patients = fit_model(args.matrix, args.annotation, out, args.cap)

    export_s10(genes, patients, out)
    figures = out / "figures"
    figures.mkdir(exist_ok=True)
    set_publication_style()
    plot_5ab(subtype, figures / "Figure_5A_B")
    plot_5ch(genes, figures / "Figure_5C_H")
    plot_5i(patients, figures / "Figure_5I")
    print(f"Saved Table S10 and Figure 5 panels to {out}")


if __name__ == "__main__":
    main()
