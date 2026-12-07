# -*- coding: utf-8 -*-
"""GSE218081 快速差异分析 → PDT 相关模块 → 在儿科人胶质瘤 DC 中打分（可行性演练）。

输出：
  04_results/tables/GSE218081_DE_quick.csv
  04_results/tables/module_shared.csv / module_pdt_relative.csv
  04_results/logs/pediatric_module_scoring.json
"""
import gzip
import json

import numpy as np
import pandas as pd
from scipy import stats

BASE = r"E:\glioma_pdt_analysis"
DATA = r"E:\glioma_pdt_public_data"
PED = BASE + r"\01_data\cellxgene\pediatric_hgg_myeloid.h5ad"


def bh_fdr(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for rank, idx in enumerate(order[::-1], start=1):
        val = min(prev, p[idx] * n / (n - rank + 1))
        q[idx] = val
        prev = val
    return q


def main():
    # ---------- 1. 读 GSE218081 ----------
    with gzip.open(DATA + r"\GSE218081\GSE218081_gene_count_matrix.txt.gz", "rt") as fh:
        df = pd.read_csv(fh, sep="\t", index_col=0)
    print("matrix:", df.shape)
    counts = df.astype(float)
    groups = {
        "DC": ["DC1", "DC2", "DC3", "DC4"],
        "PS": ["DC1_PS", "DC2_PS", "DC3_PS", "DC4_PS"],
        "MTX": ["DC1_MTX", "DC2_MTX", "DC3_MTX", "DC4_MTX"],
    }
    cpm = counts / counts.sum(axis=0) * 1e6
    keep = (cpm.mean(axis=1) > 2) & ((counts > 0).sum(axis=1) >= 4)
    counts = counts[keep]
    cpm = cpm[keep]
    logcpm = np.log2(cpm + 1)
    print("after filter:", counts.shape)

    rows = []
    for cname, a, b in [("PS_vs_MTX", "PS", "MTX"), ("PS_vs_DC", "PS", "DC"), ("MTX_vs_DC", "MTX", "DC")]:
        A = logcpm[groups[a]]
        B = logcpm[groups[b]]
        t, p = stats.ttest_ind(A.values, B.values, axis=1, equal_var=False)
        lfc = A.mean(axis=1).values - B.mean(axis=1).values
        q = bh_fdr(p)
        d = pd.DataFrame({"gene": logcpm.index, "log2FC": lfc, "p": p, "q": q})
        d["contrast"] = cname
        rows.append(d)
        print(cname, "n q<0.1:", int((q < 0.1).sum()), "n |lfc|>1:", int((np.abs(lfc) > 1).sum()))
    de = pd.concat(rows)
    de.to_csv(BASE + r"\04_results\tables\GSE218081_DE_quick.csv", index=False)

    def module(contrast, direction, n=120, qcut=0.1):
        d = de[de.contrast == contrast].copy()
        d = d[np.sign(d.log2FC) == direction]
        d = d[d.q < qcut].sort_values("q")
        return list(d.gene.head(n))

    up_ps_dc = module("PS_vs_DC", 1)
    up_mtx_dc = module("MTX_vs_DC", 1)
    shared = sorted(set(up_ps_dc) & set(up_mtx_dc))
    rel = module("PS_vs_MTX", 1) + module("PS_vs_MTX", -1)
    print("M_shared:", len(shared), "M_rel:", len(rel))
    pd.DataFrame({"gene": shared}).to_csv(BASE + r"\04_results\tables\module_shared.csv", index=False)
    pd.DataFrame({"gene": rel}).to_csv(BASE + r"\04_results\tables\module_pdt_relative.csv", index=False)

    # 鼠->人符号（大写近似）
    def humanize(genes):
        out = []
        for g in genes:
            if not isinstance(g, str) or g.startswith("ENS"):
                continue
            h = g.upper()
            if h.isalnum():
                out.append(h)
        return out

    modules = {
        "M_shared": humanize(shared),
        "M_rel": humanize(rel),
        "M_AP": ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "TAP1", "TAP2", "PSMB8", "PSMB9", "B2M"],
        "M_costim": ["CD40", "CD80", "CD86", "CD83", "CCR7", "LAMP3", "ICOSLG", "TNFSF4"],
    }
    json.dump({k: len(v) for k, v in modules.items()}, open(BASE + r"\04_results\logs\modules_size.json", "w"))

    # ---------- 2. 在儿科 h5ad 上打分 ----------
    import h5py
    from scipy import sparse

    def read_col(group, key):
        node = group[key]
        if isinstance(node, h5py.Group):
            cats = [c.decode() if isinstance(c, bytes) else str(c) for c in node["categories"][:]]
            return cats, node["codes"][:]
        arr = node[:]
        vals = [x.decode() if isinstance(x, bytes) else str(x) for x in arr]
        cats = sorted(set(vals))
        lut = {c: i for i, c in enumerate(cats)}
        return cats, np.array([lut[v] for v in vals], dtype=np.int32)

    def read_var(var, key):
        node = var[key]
        if isinstance(node, h5py.Group):
            cats = [c.decode() if isinstance(c, bytes) else str(c) for c in node["categories"][:]]
            codes = node["codes"][:]
            return [cats[int(c)] for c in codes]
        return [s.decode() if isinstance(s, bytes) else str(s) for s in node[:]]

    with h5py.File(PED, "r") as h:
        X = h["X"]
        mat = sparse.csr_matrix((X["data"][:], X["indices"][:], X["indptr"][:]),
                                shape=tuple(int(v) for v in X.attrs["shape"]))
        symbols = read_var(h["var"], "feature_name")
        cats, codes = read_col(h["obs"], "cell_type")
        donors, dcodes = read_col(h["obs"], "donor_id")
    donor_of_cell = np.array(donors)[dcodes]
    name2idx = {}
    for i, s in enumerate(symbols):
        name2idx.setdefault(s.upper(), i)

    lib = np.asarray(mat.sum(axis=1)).ravel()
    lib[lib == 0] = 1
    norm = mat.multiply(1e4 / lib[:, None]).tocsr()
    norm.data = np.log1p(norm.data)

    ct_idx = {c: np.where(codes == i)[0] for i, c in enumerate(cats)}
    result = {"n_dc": int(len(ct_idx.get("dendritic cell", []))), "modules": {}}
    for mname, genes in modules.items():
        present = [g for g in genes if g in name2idx]
        if not present:
            result["modules"][mname] = {"note": "no genes present", "n": 0}
            continue
        sub = norm[:, [name2idx[g] for g in present]]
        score = np.asarray(sub.mean(axis=1)).ravel()
        per = {}
        for ct in ("dendritic cell", "macrophage", "microglial cell", "myeloid cell"):
            idx = ct_idx.get(ct)
            if idx is None or len(idx) == 0:
                continue
            per[ct] = {"n": int(len(idx)), "mean": round(float(score[idx].mean()), 4),
                       "median": round(float(np.median(score[idx])), 4)}
        # 每供体 DC vs 非 DC 髓系均值
        dc = ct_idx.get("dendritic cell")
        others = np.concatenate([ct_idx.get("macrophage", []), ct_idx.get("microglial cell", []), ct_idx.get("myeloid cell", [])])
        per_donor = {}
        if dc is not None and len(dc) and len(others):
            for d in sorted(set(donor_of_cell[dc])):
                di = dc[donor_of_cell[dc] == d]
                oi = others[donor_of_cell[others] == d]
                if len(di) < 3 or len(oi) < 10:
                    continue
                per_donor[str(d)] = {"n_dc": int(len(di)), "dc_mean": round(float(score[di].mean()), 4),
                                     "other_mean": round(float(score[oi].mean()), 4),
                                     "diff": round(float(score[di].mean() - score[oi].mean()), 4)}
        result["modules"][mname] = {"n_genes_requested": len(genes), "n_genes_present": len(present),
                                    "cells": per, "by_donor": per_donor}
    print(json.dumps(result, ensure_ascii=False, indent=1)[:3000])
    json.dump(result, open(BASE + r"\04_results\logs\pediatric_module_scoring.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
