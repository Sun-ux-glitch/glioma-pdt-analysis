# -*- coding: utf-8 -*-
"""单切片端到端 API 验证：读 h5 + positions 对齐 + 模块评分 + squidpy Moran's I。"""
import glob
import gzip
import os

import numpy as np
import pandas as pd
import scanpy as sc
import squidpy as sq

D = r"E:\glioma_pdt_analysis\01_data\GSE237183_extracted"
T = r"E:\glioma_pdt_analysis\04_results\tables"
GSM = "GSM7596587"

h5 = glob.glob(os.path.join(D, GSM + "_*filtered_feature_bc_matrix.h5"))[0]
pos = glob.glob(os.path.join(D, GSM + "_*tissue_positions_list.csv.gz"))[0]
adata = sc.read_10x_h5(h5)
print("raw shape", adata.shape, "dup var:", adata.var_names.duplicated().sum())
adata.var_names_make_unique()

pos_df = pd.read_csv(pos, header=None,
                     names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"])
pos_df = pos_df[pos_df.in_tissue == 1].set_index("barcode")
print("positions in_tissue:", len(pos_df))
common = adata.obs_names.intersection(pos_df.index)
print("common barcodes:", len(common), "h5-only:", len(adata.obs_names.difference(pos_df.index)))
adata = adata[common].copy()
adata.obsm["spatial"] = pos_df.loc[common, ["pxl_col", "pxl_row"]].values.astype(float)
print("final shape", adata.shape)

mod = pd.read_csv(os.path.join(T, "module_pdt_relative_human.csv"))
genes = [g.upper() for g in mod["human_symbol"].dropna().astype(str)]
varmap = {}
for i, g in enumerate(adata.var_names):
    varmap.setdefault(g.upper(), i)
matched = [g for g in genes if g in varmap]
print("module genes:", len(genes), "matched:", len(matched))

X = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
ranks = np.argsort(np.argsort(X, axis=1), axis=1).astype(np.float64) / (X.shape[1] - 1)
cols = [varmap[g] for g in matched]
score = ranks[:, cols].mean(axis=1)
adata.obs["M_rel"] = score
adata.obs["score_q"] = pd.qcut(score, 4, labels=["Q1", "Q2", "Q3", "Q4"])
print("M_rel mean/median:", round(float(score.mean()), 4), round(float(np.median(score)), 4))

sq.gr.spatial_neighbors(adata, coord_type="generic", n_neighs=6)
print("neighbors conn:", adata.obsp["spatial_connectivities"].nnz)
res = sq.gr.spatial_autocorr(adata, mode="moran", genes=["M_rel"], n_perms=999, n_jobs=1,
                             seed=42, copy=True)
print(res.to_string())
