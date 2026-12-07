# -*- coding: utf-8 -*-
"""P0-4 空间稳健性：depth-residualized Moran/HH、expression-matched random sets、patient mixed model。"""
import glob
import json
import os
import time

import numpy as np
import pandas as pd
import scanpy as sc
import squidpy as sq
import statsmodels.formula.api as smf

BASE = r"E:\glioma_pdt_analysis"
EXTRACT = os.path.join(BASE, r"01_data\GSE237183_extracted")
TABLES = os.path.join(BASE, r"04_results\tables")
LOGS = os.path.join(BASE, r"04_results\logs")
SPOT = os.path.join(TABLES, "stage5_spot_scores.csv")
OUT = os.path.join(TABLES, "stage13_spatial_robust.csv")
OUT_JSON = os.path.join(LOGS, "stage13_spatial_robust.json")
N_PERMS = 999
SEED = 42
RNG = np.random.RandomState(SEED)
MYELOID = ["CD14", "CD68", "AIF1", "ITGAM", "PTPRC", "LYZ"]


def load_sample_table():
    t = pd.read_csv(os.path.join(TABLES, "gse237183_sample_table.csv"))
    return t[t["idh_status"] == "IDH-wt"].reset_index(drop=True)


def load_module(path):
    d = pd.read_csv(path)
    return sorted(set(str(g).upper().strip() for g in d["human_symbol"].dropna()))


def read_slide(gsm):
    h5 = glob.glob(os.path.join(EXTRACT, gsm + "_*filtered_feature_bc_matrix.h5"))
    pos = glob.glob(os.path.join(EXTRACT, gsm + "_*tissue_positions_list.csv.gz"))
    adata = sc.read_10x_h5(h5[0]); adata.var_names_make_unique()
    p = pd.read_csv(pos[0], header=None, names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"])
    p = p[p["in_tissue"] == 1].set_index("barcode")
    common = adata.obs_names.intersection(p.index)
    adata = adata[common].copy()
    adata.obsm["spatial"] = p.loc[common, ["pxl_col", "pxl_row"]].values.astype(float)
    adata.obs["array_row"] = p.loc[common, "array_row"].values
    adata.obs["array_col"] = p.loc[common, "array_col"].values
    return adata


def rank_matrix(adata):
    X = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
    # percentile rank per spot among all genes
    ranks = np.argsort(np.argsort(X, axis=1), axis=1).astype(np.float32) / (X.shape[1] - 1)
    return ranks, X


def score_from_ranks(ranks, cols):
    if len(cols) == 0:
        return np.zeros(ranks.shape[0])
    return ranks[:, cols].mean(axis=1)


def main():
    t0 = time.time()
    tab = load_sample_table()
    mod = load_module(os.path.join(TABLES, "module_pdt_relative_human.csv"))
    rows = []
    all_spots = []
    for rec in tab.itertuples():
        gsm, patient, region = rec.GSM, rec.patient, rec.region
        adata = read_slide(gsm)
        ranks, X = rank_matrix(adata)
        var = {g.upper(): i for i, g in enumerate(adata.var_names)}
        cols = [var[g] for g in mod if g in var]
        myel = [var[g] for g in MYELOID if g in var]
        mrel = score_from_ranks(ranks, cols)
        myeloid = score_from_ranks(ranks, myel)
        counts = X.sum(axis=1)
        logc = np.log1p(counts)
        # depth residualization
        b, a = np.polyfit(logc, mrel, 1)
        resid = mrel - (a + b * logc)

        # spatial graph
        sq.gr.spatial_neighbors_knn(adata, n_neighs=6, spatial_key="spatial")
        conn = adata.obsp["spatial_connectivities"].tocsr()
        # HH enrichment function
        def hh(score):
            q = pd.qcut(score, 4, labels=False, duplicates="drop")
            high = np.asarray(q == 3)
            iu = np.triu_indices(conn.shape[0], k=1)
            rows_i, cols_i = iu
            edges = np.asarray(conn[rows_i, cols_i]).ravel() > 0
            hh_obs = np.mean(high[rows_i[edges]] & high[cols_i[edges]]) if edges.any() else np.nan
            vals = []
            for _ in range(N_PERMS):
                perm = RNG.permutation(high)
                vals.append(np.mean(perm[rows_i[edges]] & perm[cols_i[edges]]))
            vals = np.array(vals)
            z = (hh_obs - vals.mean()) / (vals.std() + 1e-12)
            p = (np.sum(vals >= hh_obs) + 1) / (len(vals) + 1)
            return float(hh_obs), float(z), float(p)

        hh_raw = hh(mrel)
        hh_res = hh(resid)
        # Moran on residual and raw via squidpy
        adata.obs["M_rel"] = mrel
        adata.obs["M_rel_resid"] = resid
        res = sq.gr.spatial_autocorr(adata, mode="moran", genes=["M_rel", "M_rel_resid"], attr="obs",
                                     n_perms=N_PERMS, rng=SEED, n_jobs=1, corr_method="fdr_bh", copy=True)
        I_raw = float(res.loc["M_rel", "I"]); p_raw = float(res.loc["M_rel", "pval_sim"])
        I_res = float(res.loc["M_rel_resid", "I"]); p_res = float(res.loc["M_rel_resid", "pval_sim"])
        # M_rel vs myeloid correlation + matched random sets
        rho = float(pd.Series(mrel).corr(pd.Series(myeloid), method="spearman"))
        gene_mean = np.asarray(X.mean(axis=0)).ravel()
        decile = pd.qcut(gene_mean, 10, labels=False, duplicates="drop")
        used = set(cols)
        null_rhos = []
        for _ in range(20):
            rcols = []
            for c in cols:
                pool = np.where(decile == decile[c])[0]
                cand = [j for j in pool if j not in used]
                if not cand:
                    cand = [j for j in range(len(gene_mean)) if j not in used]
                j = int(RNG.choice(cand))
                used.add(j); rcols.append(j)
            rscore = score_from_ranks(ranks, rcols)
            null_rhos.append(float(pd.Series(rscore).corr(pd.Series(myeloid), method="spearman")))
        null_rhos = np.array(null_rhos)
        p_match = float((np.sum(null_rhos >= rho) + 1) / (len(null_rhos) + 1))
        rows.append({"slice": gsm, "patient": patient, "region": region, "n_spots": int(adata.n_obs),
                     "I_raw": round(I_raw, 4), "p_raw": p_raw,
                     "I_resid": round(I_res, 4), "p_resid": p_res,
                     "HH_obs_raw": round(hh_raw[0], 4), "HH_z_raw": round(hh_raw[1], 3), "HH_p_raw": hh_raw[2],
                     "HH_obs_resid": round(hh_res[0], 4), "HH_z_resid": round(hh_res[1], 3), "HH_p_resid": hh_res[2],
                     "rho_mrel_myeloid": round(rho, 4), "matched_null_median": round(float(np.median(null_rhos)), 4),
                     "matched_p": p_match})
        all_spots.append(pd.DataFrame({"slice": gsm, "patient": patient, "region": region,
                                       "M_rel": mrel, "M_rel_resid": resid, "log_counts": logc}))
        print("%s %s I_res=%.3f p=%.3g HH_res_z=%.2f rho=%.3f matched_p=%.3f (%.0fs)" % (
            gsm, region, I_res, p_res, hh_res[1], rho, p_match, time.time() - t0), flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(OUT, index=False, encoding="utf-8-sig")
    spots = pd.concat(all_spots, ignore_index=True)
    # patient-level mixed model (region + depth, random patient intercept)
    spots["region"] = spots["region"].astype(str).str.replace(" ", "_")
    try:
        md = smf.mixedlm("M_rel ~ C(region)", spots, groups=spots["patient"]).fit()
        mixed = {"formula": "M_rel ~ C(region)", "groups": "patient",
                 "params": {k: round(float(v), 5) for k, v in md.params.items()},
                 "pvalues": {k: float(v) for k, v in md.pvalues.items()}, "converged": bool(md.converged)}
    except Exception as e:
        mixed = {"error": str(e)}
    json.dump({"rows": df.to_dict(orient="records"), "mixed_model": mixed,
               "n_perms": N_PERMS, "note": "depth residualization within slice; expression-matched random sets 20/slice"},
              open(OUT_JSON, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("written", OUT, df.shape)
    print("mixed", mixed)


if __name__ == "__main__":
    main()

