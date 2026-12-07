# -*- coding: utf-8 -*-
"""Stage 5a：GSE237183 13 张 IDH-wt 切片 M_rel / M_rel_noNK 空间评分 + Moran's I。

输入：
  01_data/GSE237183_extracted/GSM*_filtered_feature_bc_matrix.h5
                                 GSM*_tissue_positions_list.csv.gz
  04_results/tables/gse237183_sample_table.csv
  04_results/tables/module_pdt_relative_human.csv
  04_results/tables/module_pdt_relative_nonk_human.csv
输出：
  04_results/tables/stage5_spot_scores.csv
  04_results/tables/stage5_moran.csv
  04_results/logs/stage5_moran.json
"""
import glob
import json
import os
import time

import numpy as np
import pandas as pd
import scanpy as sc
import squidpy as sq

BASE = r"E:\glioma_pdt_analysis"
EXTRACT = os.path.join(BASE, r"01_data\GSE237183_extracted")
TABLES = os.path.join(BASE, r"04_results\tables")
LOGS = os.path.join(BASE, r"04_results\logs")
OUT_SPOT = os.path.join(TABLES, "stage5_spot_scores.csv")
OUT_MORAN = os.path.join(TABLES, "stage5_moran.csv")
OUT_JSON = os.path.join(LOGS, "stage5_moran.json")

N_PERMS = 999
SEED = 42
CHUNK = 500


def load_sample_table():
    t = pd.read_csv(os.path.join(TABLES, "gse237183_sample_table.csv"))
    return t[t["idh_status"] == "IDH-wt"].reset_index(drop=True)


def load_module(path):
    d = pd.read_csv(path)
    col = "human_symbol" if "human_symbol" in d.columns else d.columns[0]
    genes = [str(g).upper().strip() for g in d[col].dropna() if str(g).strip()]
    return sorted(set(genes))


def read_slide(gsm):
    h5 = glob.glob(os.path.join(EXTRACT, gsm + "_*filtered_feature_bc_matrix.h5"))
    pos = glob.glob(os.path.join(EXTRACT, gsm + "_*tissue_positions_list.csv.gz"))
    if not h5 or not pos:
        raise FileNotFoundError("%s missing h5/positions" % gsm)
    adata = sc.read_10x_h5(h5[0])
    adata.var_names_make_unique()
    p = pd.read_csv(pos[0], header=None,
                    names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"])
    p = p[p["in_tissue"] == 1].set_index("barcode")
    common = adata.obs_names.intersection(p.index)
    adata = adata[common].copy()
    adata.obsm["spatial"] = p.loc[common, ["pxl_col", "pxl_row"]].values.astype(float)
    adata.obs["array_row"] = p.loc[common, "array_row"].values
    adata.obs["array_col"] = p.loc[common, "array_col"].values
    return adata


def rank_score(adata, genes):
    """平均秩（percentile rank）评分；返回 (score array, matched genes, missing genes)。"""
    var_upper = {}
    for i, g in enumerate(adata.var_names):
        var_upper.setdefault(g.upper(), i)
    matched = [g for g in genes if g in var_upper]
    missing = [g for g in genes if g not in var_upper]
    cols = np.array([var_upper[g] for g in matched], dtype=np.int64)
    n = adata.n_obs
    n_genes = adata.n_vars
    score = np.zeros(n, dtype=np.float64)
    X = adata.X
    for start in range(0, n, CHUNK):
        end = min(n, start + CHUNK)
        block = X[start:end].toarray() if hasattr(X[start:end], "toarray") else np.asarray(X[start:end])
        ranks = np.argsort(np.argsort(block, axis=1), axis=1).astype(np.float64) / (n_genes - 1)
        score[start:end] = ranks[:, cols].mean(axis=1)
    return score, matched, missing


def moran(adata, genes):
    sq.gr.spatial_neighbors_knn(adata, n_neighs=6, spatial_key="spatial")
    res = sq.gr.spatial_autocorr(
        adata, mode="moran", genes=genes, attr="obs", n_perms=N_PERMS,
        rng=SEED, n_jobs=1, corr_method="fdr_bh", copy=True, show_progress_bar=False,
    )
    return res, int(adata.obsp["spatial_connectivities"].nnz)


def main():
    t0 = time.time()
    table = load_sample_table()
    mod = load_module(os.path.join(TABLES, "module_pdt_relative_human.csv"))
    mod_nk = load_module(os.path.join(TABLES, "module_pdt_relative_nonk_human.csv"))
    print("slides:", len(table), "| module genes:", len(mod), "| noNK:", len(mod_nk), flush=True)

    spot_rows = []
    moran_rows = []
    per_slice = []
    for rec in table.itertuples():
        gsm, patient, region, title = rec.GSM, rec.patient, rec.region, rec.sample_title
        ts = time.time()
        adata = read_slide(gsm)
        s_rel, matched, missing = rank_score(adata, mod)
        s_nk, matched_nk, missing_nk = rank_score(adata, mod_nk)
        adata.obs["M_rel"] = s_rel
        adata.obs["M_rel_noNK"] = s_nk
        res, nnz = moran(adata, ["M_rel", "M_rel_noNK"])
        q = pd.qcut(s_rel, 4, labels=["Q1", "Q2", "Q3", "Q4"])
        q4 = int((q == "Q4").sum())
        q1 = int((q == "Q1").sum())
        # spot 级
        df = pd.DataFrame({
            "slice": gsm,
            "patient": patient,
            "region": region,
            "barcode": adata.obs_names,
            "x": adata.obsm["spatial"][:, 0],
            "y": adata.obsm["spatial"][:, 1],
            "array_row": adata.obs["array_row"].values,
            "array_col": adata.obs["array_col"].values,
            "M_rel": s_rel,
            "M_rel_noNK": s_nk,
        })
        spot_rows.append(df)
        row = {"slice": gsm, "sample_title": title, "patient": patient, "region": region,
               "n_spots": int(adata.n_obs), "n_neighbors_edges": nnz,
               "n_module_genes": len(mod), "n_matched": len(matched),
               "n_missing": len(missing), "missing_first10": ";".join(missing[:10]),
               "n_module_genes_noNK": len(mod_nk), "n_matched_noNK": len(matched_nk),
               "M_rel_mean": round(float(s_rel.mean()), 5),
               "M_rel_median": round(float(np.median(s_rel)), 5),
               "Q1_count": q1, "Q4_count": q4}
        for g in ("M_rel", "M_rel_noNK"):
            if g in res.index:
                row["I_" + g] = round(float(res.loc[g, "I"]), 5)
                for c in ("pval_norm", "pval_sim", "pval_norm_fdr_bh", "pval_sim_fdr_bh"):
                    if c in res.columns:
                        row["%s_%s" % (c, g)] = float(res.loc[g, c])
        moran_rows.append(row)
        per_slice.append(row)
        print("%s %-8s %-22s spots=%d matched=%d I_rel=%.3f p_sim=%.3g (%.1fs)" % (
            gsm, patient, region, adata.n_obs, len(matched),
            row.get("I_M_rel", float("nan")), row.get("pval_sim_M_rel", float("nan")),
            time.time() - ts), flush=True)

    spots = pd.concat(spot_rows, ignore_index=True)
    spots.to_csv(OUT_SPOT, index=False, encoding="utf-8-sig")
    moran_df = pd.DataFrame(moran_rows)
    moran_df.to_csv(OUT_MORAN, index=False, encoding="utf-8-sig")

    # ---- 汇总 ----
    def sig(df, col):
        return df[df[col].fillna(1) < 0.05]

    sig_sim = sig(moran_df, "pval_sim_M_rel")
    sig_fdr = sig(moran_df, "pval_sim_fdr_bh_M_rel")
    patient_summary = {}
    for pid, g in spots.groupby("patient"):
        pg = moran_df[moran_df.patient == pid]
        patient_summary[pid] = {
            "n_slices": int(len(pg)),
            "regions": pg.region.tolist(),
            "M_rel_patient_mean": round(float(g["M_rel"].mean()), 5),
            "M_rel_slice_means": [round(float(x), 5) for x in pg["M_rel_mean"].tolist()],
            "I_M_rel_mean": round(float(pg["I_M_rel"].mean()), 5),
            "I_M_rel_slices": [round(float(x), 5) for x in pg["I_M_rel"].tolist()],
            "pval_sim_slices": [float(x) for x in pg["pval_sim_M_rel"].tolist()],
        }
    cohort_mean = float(spots["M_rel"].mean())
    for pid, v in patient_summary.items():
        v["direction_vs_cohort"] = "higher" if v["M_rel_patient_mean"] > cohort_mean else "lower"
        v["delta_vs_cohort"] = round(v["M_rel_patient_mean"] - cohort_mean, 5)

    region_summary = {}
    for region, g in spots.groupby("region"):
        rg = moran_df[moran_df.region == region]
        region_summary[region] = {
            "n_slices": int(len(rg)),
            "n_spots": int(len(g)),
            "M_rel_mean": round(float(g["M_rel"].mean()), 5),
            "I_M_rel_mean": round(float(rg["I_M_rel"].mean()), 5) if len(rg) else None,
        }

    summary = {
        "n_slides": int(len(moran_df)),
        "n_spots_total": int(len(spots)),
        "module_genes": len(mod),
        "module_genes_matched_range": [int(moran_df.n_matched.min()), int(moran_df.n_matched.max())],
        "module_genes_noNK": len(mod_nk),
        "module_genes_noNK_matched_range": [int(moran_df.n_matched_noNK.min()), int(moran_df.n_matched_noNK.max())],
        "I_M_rel_range": [round(float(moran_df["I_M_rel"].min()), 5), round(float(moran_df["I_M_rel"].max()), 5)],
        "I_M_rel_median": round(float(moran_df["I_M_rel"].median()), 5),
        "n_sig_pval_sim_lt_0.05": int(len(sig_sim)),
        "n_sig_pval_sim_fdr_lt_0.05": int(len(sig_fdr)),
        "sig_slices_pval_sim": sig_sim.slice.tolist(),
        "sig_slices_pval_sim_fdr": sig_fdr.slice.tolist(),
        "I_M_rel_noNK_range": [round(float(moran_df["I_M_rel_noNK"].min()), 5), round(float(moran_df["I_M_rel_noNK"].max()), 5)],
        "n_sig_noNK_pval_sim_lt_0.05": int((moran_df["pval_sim_M_rel_noNK"].fillna(1) < 0.05).sum()),
        "patient_summary": patient_summary,
        "region_summary": region_summary,
        "cohort_M_rel_mean": round(cohort_mean, 5),
        "elapsed_sec": round(time.time() - t0, 1),
        "params": {"n_perms": N_PERMS, "seed": SEED, "n_neighs": 6, "scoring": "mean percentile rank"},
    }
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, ensure_ascii=False, indent=1)
    print(json.dumps({k: summary[k] for k in ("n_slides", "n_spots_total", "I_M_rel_range",
                                              "n_sig_pval_sim_lt_0.05", "n_sig_pval_sim_fdr_lt_0.05")},
                     ensure_ascii=False, indent=1))
    print("written", OUT_SPOT, OUT_MORAN, OUT_JSON)


if __name__ == "__main__":
    main()
