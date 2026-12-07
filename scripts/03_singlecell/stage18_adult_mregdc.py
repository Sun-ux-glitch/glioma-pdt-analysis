# -*- coding: utf-8 -*-
"""M4 升级：held-out DC signature + 100 套表达匹配随机集（atlas 供体级）。"""
import json
import os
import time

import h5py
import numpy as np
import pandas as pd

BASE = r"E:\glioma_pdt_analysis"
H5 = os.path.join(BASE, "01_data", "cellxgene", "diffuse_atlas.h5ad")
TAB = os.path.join(BASE, "04_results", "tables")
LOG = os.path.join(BASE, "04_results", "logs")
SIG = ["LAMP3", "CCR7", "CD83", "CD40", "CD86", "CD80", "IDO1", "IL4I1", "CD274", "FSCN1", "TIMP1"]
DC = "dendritic cell"
COMPS = ["macrophage", "microglial cell", "cycling myeloid cell"]
MIN_DC, MIN_OTHER = 3, 10
N_NULL = 100
RNG = np.random.RandomState(42)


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


def read_var_column(var, key):
    node = var[key]
    if isinstance(node, h5py.Group):
        cats = [c.decode() if isinstance(c, bytes) else str(c) for c in node["categories"][:]]
        codes = node["codes"][:]
        return [cats[int(c)] for c in codes]
    return [s.decode() if isinstance(s, bytes) else str(s) for s in node[:]]


def main():
    t0 = time.time()
    h = h5py.File(H5, "r")
    x = h["X"]
    n_cells, n_genes = [int(v) for v in x.attrs["shape"]]
    data, indices, indptr = x["data"], x["indices"], x["indptr"][:]
    symbols = read_var_column(h["var"], "feature_name")
    sym2i = {}
    for i, s in enumerate(symbols):
        sym2i.setdefault(s.upper(), i)
    obs = h["obs"]
    ct_cats, ct_codes = read_col(obs, "cell_type")
    donor_cats, donor_codes = read_col(obs, "donor_id")
    dis_cats, dis_codes = read_col(obs, "disease")
    ct_i = {c: i for i, c in enumerate(ct_cats)}
    dis_keep = [i for i, c in enumerate(dis_cats) if "IDH-wildtype glioblastoma" in c]
    keep_ct = [ct_i[c] for c in [DC] + COMPS if c in ct_i]
    mask = np.isin(dis_codes, dis_keep) & np.isin(ct_codes, keep_ct)
    rows = np.where(mask)[0]
    pos = np.full(n_cells, -1, dtype=np.int64); pos[rows] = np.arange(len(rows))
    ct_t = ct_codes[rows].astype(np.int16); donor_t = donor_codes[rows].astype(np.int16)
    print("target", len(rows), flush=True)

    # gene mean expression (all cells) for expression matching
    gsum = np.zeros(n_genes, dtype=np.float64)
    for start in range(0, n_cells, 50000):
        end = min(n_cells, start + 50000)
        lo, hi = int(indptr[start]), int(indptr[end])
        np.add.at(gsum, indices[lo:hi], data[lo:hi])
    gmean = gsum / n_cells
    decile = pd.qcut(gmean, 10, labels=False, duplicates="drop")

    sig_cols = [sym2i[g] for g in SIG if g in sym2i]
    print("signature mapped", len(sig_cols), flush=True)
    used = set(sig_cols)
    null_sets = []
    for _ in range(N_NULL):
        cols = []
        for c in sig_cols:
            pool = np.where(decile == decile[c])[0]
            cand = [j for j in pool if j not in used]
            if not cand:
                cand = [j for j in range(n_genes) if j not in used]
            j = int(RNG.choice(cand)); used.add(j); cols.append(j)
        null_sets.append(cols)
    all_sets = [sig_cols] + null_sets
    n_sets = len(all_sets)

    scores = np.zeros((len(rows), n_sets), dtype=np.float32)
    chunk = 20000
    for start in range(0, n_cells, chunk):
        end = min(n_cells, start + chunk)
        lo, hi = int(indptr[start]), int(indptr[end])
        d = data[lo:hi]; ii = indices[lo:hi]
        local = pos[start:end]
        for rl in np.where(local >= 0)[0]:
            gs = int(indptr[start + rl]) - lo; ge = int(indptr[start + rl + 1]) - lo
            v = d[gs:ge].astype(np.float32); ix = ii[gs:ge]
            nz = len(v)
            if nz == 0:
                continue
            order = np.sort(v)
            for k, cols in enumerate(all_sets):
                m = np.isin(ix, cols)
                if not m.any():
                    continue
                mv = v[m]
                left = np.searchsorted(order, mv, side="left"); right = np.searchsorted(order, mv, side="right")
                pct = ((left + 1) + right) / 2.0 / nz
                scores[local[rl], k] = float(pct.sum() / len(cols))
        if start % 100000 == 0:
            print("scan", start, "%.0fs" % (time.time() - t0), flush=True)
    h.close()

    cts = np.array(ct_cats); donors = np.array(donor_cats)
    ct_t = cts[ct_codes[rows]]; donor_t = donors[donor_codes[rows]]
    rows_out = []
    for donor in sorted(set(donor_t.tolist())):
        dc = scores[(donor_t == donor) & (ct_t == DC)]
        if len(dc) < MIN_DC:
            continue
        for comp in COMPS:
            other = scores[(donor_t == donor) & (ct_t == comp)]
            if len(other) < MIN_OTHER:
                continue
            delta = dc.mean(axis=0) - other.mean(axis=0)  # 101 sets
            rows_out.append({"donor": donor, "comparator": comp, "observed_delta": float(delta[0]),
                             "null_median": float(np.median(delta[1:])),
                             "null_p": float((np.sum(delta[1:] >= delta[0]) + 1) / (N_NULL + 1))})
    df = pd.DataFrame(rows_out)
    # aggregate by comparator
    agg = []
    for comp in COMPS:
        s = df[df.comparator == comp]
        if not len(s):
            continue
        agg.append({"comparator": comp, "n_donors": len(s),
                    "median_observed_delta": round(float(s.observed_delta.median()), 4),
                    "n_positive": int((s.observed_delta > 0).sum()),
                    "n_null_above": int((s.null_p < 0.05).sum()),
                    "median_null": round(float(s.null_median.median()), 4)})
    agg = pd.DataFrame(agg)
    df.to_csv(os.path.join(TAB, "stage18_adult_mregdc_donors.csv"), index=False, encoding="utf-8-sig")
    agg.to_csv(os.path.join(TAB, "stage18_adult_mregdc_summary.csv"), index=False, encoding="utf-8-sig")
    json.dump({"signature": SIG, "n_null": N_NULL, "summary": agg.to_dict(orient="records"),
               "donors": df.to_dict(orient="records")}, open(os.path.join(LOG, "stage18_adult_mregdc.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(agg.to_string(index=False))


if __name__ == "__main__":
    main()
