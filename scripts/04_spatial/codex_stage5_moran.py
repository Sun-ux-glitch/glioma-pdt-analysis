#!/usr/bin/env python
"""Independent M_rel spatial rank scoring and Moran's I for GSE237183.

Reproducible entry point: python 03_scripts/04_spatial/codex_stage5_moran.py
Uses in-tissue barcodes with matching Space Ranger positions, raw-count average
midranks across all genes, and six-nearest-neighbor row-standardized weights on
pixel coordinates. Permutation p is two-sided around Moran's randomization
expectation -1/(n-1), with +1 correction (999 permutations by default).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata, pearsonr, spearmanr
from sklearn.neighbors import NearestNeighbors

ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = ROOT / "01_data" / "GSE237183_extracted"
TABLE_DIR = ROOT / "04_results" / "tables"
OUT_CSV = TABLE_DIR / "codex_stage5_moran.csv"
REPORT = ROOT / "05_docs" / "codex_stage5_report.md"
DSH_CSV = TABLE_DIR / "stage5_moran.csv"


def locate_position_file(gsm: str) -> Path:
    matches = list(DATA_DIR.glob(f"{gsm}*_tissue_positions_list.csv.gz"))
    if len(matches) != 1:
        raise FileNotFoundError(f"Expected one positions file for {gsm}; found {len(matches)}")
    return matches[0]


def read_positions(path: Path) -> pd.DataFrame:
    # Files may be headerless Space Ranger output or already have named columns.
    with gzip.open(path, "rt", newline="") as handle:
        first = handle.readline().strip().split(",")
    canonical = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"]
    if first and first[0].strip().lower() == "barcode":
        frame = pd.read_csv(path, compression="gzip")
        # Normalize header spellings while preserving the expected names.
        frame.columns = [str(c).strip() for c in frame.columns]
    else:
        frame = pd.read_csv(path, compression="gzip", header=None, names=canonical)
    missing = set(canonical) - set(frame.columns)
    if missing:
        raise ValueError(f"Positions file {path.name} lacks columns: {sorted(missing)}")
    frame["barcode"] = frame["barcode"].astype(str)
    frame["in_tissue"] = pd.to_numeric(frame["in_tissue"], errors="coerce").fillna(0).astype(int)
    for col in canonical[2:]:
        frame[col] = pd.to_numeric(frame[col], errors="coerce")
    return frame


def module_symbols(path: Path) -> list[str]:
    df = pd.read_csv(path)
    if "human_symbol" not in df.columns:
        raise ValueError(f"{path} has no human_symbol column")
    symbols = df["human_symbol"].dropna().astype(str).str.strip()
    return sorted(set(x for x in symbols if x and x.lower() != "nan"))


def make_knn_weights(coords: np.ndarray, k: int = 6) -> sparse.csr_matrix:
    n = coords.shape[0]
    if n < 3:
        raise ValueError(f"At least 3 spots required for Moran's I; got {n}")
    k = min(k, n - 1)
    nn = NearestNeighbors(n_neighbors=k + 1, algorithm="kd_tree").fit(coords)
    inds = nn.kneighbors(coords, return_distance=False)[:, 1:]
    rows = np.repeat(np.arange(n), k)
    cols = inds.reshape(-1)
    # Symmetrize KNN union, then row-standardize (each row sums to one).
    w = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    w = w.maximum(w.T).tocsr()
    sums = np.asarray(w.sum(axis=1)).ravel()
    return sparse.diags(1.0 / sums) @ w


def moran_permutation(x: np.ndarray, w: sparse.csr_matrix, permutations: int, rng: np.random.Generator):
    n = len(x)
    z = np.asarray(x, dtype=np.float64) - float(np.mean(x))
    denom = float(z @ z)
    if denom <= 0 or not np.isfinite(denom):
        return np.nan, np.nan
    s0 = float(w.sum())
    factor = n / s0
    observed = factor * float(z @ (w @ z)) / denom
    expected = -1.0 / (n - 1)
    extreme = 0
    for _ in range(permutations):
        zp = rng.permutation(z)
        sim = factor * float(zp @ (w @ zp)) / denom
        if abs(sim - expected) >= abs(observed - expected):
            extreme += 1
    return observed, (extreme + 1) / (permutations + 1)


def dsh_comparison(ours: pd.DataFrame):
    if not DSH_CSV.exists():
        return None, "DSH results not generated: 04_results/tables/stage5_moran.csv is absent."
    dsh = pd.read_csv(DSH_CSV)
    sample_candidates = ["GSM", "gsm", "sample", "sample_id", "slice", "library_id"]
    i_candidates = ["moran_i", "Moran_I", "I", "moran", "observed_moran", "I_M_rel"]
    scol = next((c for c in sample_candidates if c in dsh.columns), None)
    icol = next((c for c in i_candidates if c in dsh.columns), None)
    if scol is None or icol is None:
        return None, f"DSH file exists but sample/I columns were not recognized; columns={list(dsh.columns)}."
    pcol = next((c for c in ["p_value", "pval_sim_M_rel", "p_sim", "pvalue", "p"] if c in dsh.columns), None)
    keep = [scol, icol] + ([pcol] if pcol else [])
    dsh = dsh[keep].copy()
    dsh["GSM"] = dsh[scol].astype(str).str.extract(r"(GSM\d+)", expand=False)
    # Also allow bare GSM identifiers and descriptive sample codes.
    dsh["GSM"] = dsh["GSM"].fillna(dsh[scol].astype(str))
    dsh["DSH_I"] = pd.to_numeric(dsh[icol], errors="coerce")
    if pcol:
        dsh["DSH_p_value"] = pd.to_numeric(dsh[pcol], errors="coerce")
    merge_cols = ["GSM", "DSH_I"] + (["DSH_p_value"] if pcol else [])
    merged = ours.merge(dsh[merge_cols].drop_duplicates("GSM"), on="GSM", how="inner")
    if merged.empty:
        return None, f"DSH file exists, but no sample IDs matched. DSH columns={list(dsh.columns)}."
    merged["delta_I_Codex_minus_DSH"] = merged["moran_I"] - merged["DSH_I"]
    merged["Codex_significant_p_lt_0.05"] = merged["p_value"] < .05
    merged["DSH_significant_p_lt_0.05"] = merged["DSH_p_value"] < .05 if "DSH_p_value" in merged else np.nan
    merged["significance_direction_match"] = (merged["Codex_significant_p_lt_0.05"] == merged["DSH_significant_p_lt_0.05"]) if "DSH_p_value" in merged else np.nan
    metrics = []
    if len(merged) >= 2:
        p = pearsonr(merged["moran_I"], merged["DSH_I"])
        s = spearmanr(merged["moran_I"], merged["DSH_I"])
        metrics.append(f"Matched slices n={len(merged)}; Pearson r={p.statistic:.4f} (p={p.pvalue:.4g}); Spearman rho={s.statistic:.4f} (p={s.pvalue:.4g}).")
    else:
        metrics.append(f"Matched slices n={len(merged)}; correlation requires at least 2 matched slices.")
    return merged, " ".join(metrics)


def fmt(x, digits=4):
    return "NA" if pd.isna(x) else f"{x:.{digits}f}"


def write_report(results: pd.DataFrame, module_n: int, dsh_rows, dsh_note: str, permutations: int):
    total_spots = int(results["n_spots"].sum())
    mean_i = results["moran_I"].mean()
    sig_n = int((results["p_value"] < .05).sum())
    lines = [
        "# Stage 5c — GSE237183 M_rel 空间自相关独立复核", "",
        "## 方法", "",
        "仅纳入 `gse237183_sample_table.csv` 中 `main_analysis=yes` 的 IDH-wt 切片。使用 `scanpy.read_10x_h5` 读取原始计数；每片仅保留同时满足 `in_tissue=1` 且存在于 positions 文件的 barcode。空间邻接基于 `pxl_row_in_fullres` 与 `pxl_col_in_fullres` 的六近邻 KNN；像素坐标仅用于构图，不参与基因评分。对每个 spot，在该 spot 全部表达基因间按原始计数计算平均秩（ties 取 midrank），除以总基因数得到百分位；M_rel 分数为模块基因百分位的算术平均。", "",
        f"M_rel 模块去重后 {module_n} 个 human_symbol。每片 Moran's I 使用行标准化、对称化六近邻权重，999 次随机置换；双侧伪 p 值按相对理论期望 `-1/(n-1)` 的绝对偏差计算，采用 `(极端置换数+1)/(999+1)`。随机种子由固定基值与 GSM 数字构成，保证逐片可复现。", "",
        "## 逐切片结果", "",
        "| GSM | 样本 | 患者 | 区域 | spots | 模块覆盖 (found/total) | Moran's I | p |", "|---|---|---|---|---:|---:|---:|---:|"
    ]
    for _, r in results.iterrows():
        lines.append(f"| {r['GSM']} | {r['sample_code']} | {r['patient']} | {r['region']} | {r['n_spots']} | {r['module_genes_found']}/{r['module_genes_total']} | {fmt(r['moran_I'])} | {fmt(r['p_value'], 5)} |")
    lines += ["", "## 与 DSH 交叉核对", "", dsh_note]
    if dsh_rows is not None:
        lines += ["", "| GSM | Codex I | DSH I | 差值 (Codex−DSH) |", "|---|---:|---:|---:|"]
        for _, r in dsh_rows.iterrows():
            lines.append(f"| {r['GSM']} | {fmt(r['moran_I'])} | {fmt(r['DSH_I'])} | {fmt(r['delta_I_Codex_minus_DSH'])} |")
    lines += ["", "## 关键数字、差异与限制", "",
        f"- 纳入 {len(results)} 张 IDH-wt 切片、共 {total_spots:,} 个组织 spots；每片 spots 中位数 {results['n_spots'].median():.0f}。M_rel 平均秩百分位 Moran's I 均值 {mean_i:.4f}；{sig_n}/{len(results)} 张切片在置换 p<0.05。",
        f"- 模块覆盖：每片覆盖 {results['module_genes_found'].min()}–{results['module_genes_found'].max()} / {module_n} 个唯一人类基因符号。",
        f"- DSH：{dsh_note}",
        "- 限制：切片不是独立患者重复（13 张来自 5 位患者）；KNN 图在组织边界/空洞处可能跨越局部缺口；像素坐标尺度/形变影响邻接；rank 评分对零值 ties 与所用基因宇宙敏感；Moran's I 与 p 为切片层面的空间描述，不代表患者层推断。DSH 若采用不同归一化、基因宇宙、邻接图或置换检验约定，数值不可直接视作完全同口径。", "",
        f"复现命令：`{sys.executable} {Path(__file__).resolve()}`（默认 999 permutations；可用 `--permutations N` 调整）。"
    ]
    REPORT.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run(permutations: int = 999, seed: int = 20261206):
    import scanpy as sc
    sample_table = pd.read_csv(TABLE_DIR / "gse237183_sample_table.csv", dtype=str).fillna("")
    chosen = sample_table[(sample_table["main_analysis"].str.lower() == "yes") & (sample_table["idh_status"].str.lower() == "idh-wt")]
    if len(chosen) != 13:
        print(f"Note: expected 13 IDH-wt main-analysis samples, found {len(chosen)}", file=sys.stderr)
    symbols = module_symbols(TABLE_DIR / "module_pdt_relative_human.csv")
    rows = []
    for _, sample in chosen.iterrows():
        gsm = sample["GSM"]
        h5s = list(DATA_DIR.glob(f"{gsm}*_filtered_feature_bc_matrix.h5"))
        if len(h5s) != 1:
            raise FileNotFoundError(f"Expected one 10x H5 for {gsm}, found {len(h5s)}")
        pos = read_positions(locate_position_file(gsm))
        pos = pos[pos["in_tissue"] == 1].copy().drop_duplicates("barcode", keep="first")
        adata = sc.read_10x_h5(str(h5s[0]))
        adata.var_names_make_unique()
        available = set(adata.var_names.astype(str))
        matched_symbols = [g for g in symbols if g in available]
        if not matched_symbols:
            raise ValueError(f"No module symbols matched var_names for {gsm}")
        # Intersect using exact barcodes, retaining positions-file ordering.
        pos = pos[pos["barcode"].isin(adata.obs_names)].copy()
        if pos.empty:
            raise ValueError(f"No in-tissue positions barcodes matched 10x matrix for {gsm}")
        adata = adata[pos["barcode"].tolist(), :].copy()
        # Convert feature matrix to CSR for row-wise access; ranks include every var.
        X = adata.X.tocsr() if sparse.issparse(adata.X) else sparse.csr_matrix(adata.X)
        gene_n = X.shape[1]
        gene_idx = np.array([adata.var_names.get_loc(g) for g in matched_symbols], dtype=int)
        score = np.empty(X.shape[0], dtype=np.float64)
        for i in range(X.shape[0]):
            dense = X.getrow(i).toarray().ravel()
            ranks = rankdata(dense, method="average") / gene_n
            score[i] = float(np.mean(ranks[gene_idx]))
        coords = pos.set_index("barcode").loc[adata.obs_names, ["pxl_row_in_fullres", "pxl_col_in_fullres"]].to_numpy(dtype=float)
        valid = np.isfinite(coords).all(axis=1) & np.isfinite(score)
        score, coords = score[valid], coords[valid]
        pos_final = pos.set_index("barcode").loc[adata.obs_names].iloc[np.flatnonzero(valid)]
        w = make_knn_weights(coords, k=6)
        numeric_seed = seed + int(re.sub(r"\D", "", gsm)[-6:])
        moran_i, p_value = moran_permutation(score, w, permutations, np.random.default_rng(numeric_seed))
        rows.append({"GSM": gsm, "sample_code": sample["sample_code"], "patient": sample["patient"], "region": sample["region"],
                     "n_spots": len(score), "n_genes_total": gene_n, "module_genes_total": len(symbols),
                     "module_genes_found": len(matched_symbols), "module_coverage_fraction": len(matched_symbols)/len(symbols),
                     "moran_I": moran_i, "p_value": p_value, "permutations": permutations,
                     "neighbor_method": "symmetric_union_6NN_pixel_coordinates_row_standardized", "seed": numeric_seed})
        print(f"{gsm}: spots={len(score)}, genes={gene_n}, module={len(matched_symbols)}/{len(symbols)}, I={moran_i:.5f}, p={p_value:.5g}")
    results = pd.DataFrame(rows)
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    results.to_csv(OUT_CSV, index=False, float_format="%.10g")
    dsh_rows, dsh_note = dsh_comparison(results)
    write_report(results, len(symbols), dsh_rows, dsh_note, permutations)
    print(f"Wrote {OUT_CSV} and {REPORT}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--permutations", type=int, default=999)
    parser.add_argument("--seed", type=int, default=20261206)
    args = parser.parse_args()
    if args.permutations < 1:
        parser.error("--permutations must be >= 1")
    run(args.permutations, args.seed)


