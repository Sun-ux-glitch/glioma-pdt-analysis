# -*- coding: utf-8 -*-
"""T4b：成人图谱 DC vs 髓系 M_rel / M_rel_noNK 评分（供体级）。

方法：流式读取 h5ad 的 CSR X（标准化值）；对每个 IDH-wt 髓系细胞，
计算模块基因在“该细胞非零表达基因”中的平均秩百分位（未检出基因记 0），
得到 per-cell 平均秩评分（AUCell 的简化版）；再按 供体×细胞类型（≥10 细胞）聚合。

输出：
  04_results/tables/stage10_positive_control_scores.csv
  04_results/logs/stage10_positive_control.json
  05_docs/stage10_positive_control.md
"""
import collections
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
DOC = os.path.join(BASE, "05_docs")
CSV_OUT = os.path.join(TAB, "stage10_positive_control_scores.csv")
JSON_OUT = os.path.join(LOG, "stage10_positive_control.json")
MD_OUT = os.path.join(DOC, "stage10_positive_control.md")

MODULE_FILES = {
    "M_rel": os.path.join(TAB, "module_pdt_relative_human.csv"),
    "DC_identity": os.path.join(TAB, "module_dc_identity_human.csv"),
    "DC_activation": os.path.join(TAB, "module_dc_activation_human.csv"),
}
DC = "dendritic cell"
COMPARTMENTS = ["macrophage", "microglial cell", "myeloid cell", "cycling myeloid cell"]
MIN_CELLS = 10
MIN_DC = 3
LODO_EXCLUDE = "donor31"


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


def load_modules(sym2i, ensg2i):
    mods, meta = {}, {}
    for name, path in MODULE_FILES.items():
        df = pd.read_csv(path)
        idx, mapped_sym, mapped_ensg, miss = [], 0, 0, []
        for _, r in df.iterrows():
            s = str(r["human_symbol"]).upper() if pd.notna(r["human_symbol"]) else ""
            e = str(r["human_ensg"]).upper() if pd.notna(r["human_ensg"]) else ""
            if s and s in sym2i:
                idx.append(sym2i[s]); mapped_sym += 1
            elif e and e in ensg2i:
                idx.append(ensg2i[e]); mapped_ensg += 1
            else:
                miss.append(str(r.get("human_symbol")))
        uniq = np.array(sorted(set(idx)), dtype=np.int64)
        mods[name] = uniq
        meta[name] = {"genes_in_file": int(len(df)), "mapped_by_symbol": mapped_sym,
                      "mapped_by_ensg": mapped_ensg, "unique_matrix_genes": int(len(uniq)),
                      "unmapped_examples": miss[:10]}
        print(name, meta[name], flush=True)
    return mods, meta


def main():
    t0 = time.time()
    h = h5py.File(H5, "r")
    x = h["X"]
    shape = tuple(int(v) for v in x.attrs["shape"])
    n_cells, n_genes = shape
    data = x["data"]
    indices = x["indices"]
    indptr = x["indptr"][:]
    symbols = read_var_column(h["var"], "feature_name")
    ensg = read_var_column(h["var"], "_index")
    sym2i = {}
    for i, s in enumerate(symbols):
        sym2i.setdefault(s.upper(), i)
    ensg2i = {}
    for i, s in enumerate(ensg):
        ensg2i.setdefault(s.upper(), i)
    obs = h["obs"]
    ct_cats, ct_codes = read_col(obs, "cell_type")
    donor_cats, donor_codes = read_col(obs, "donor_id")
    dis_cats, dis_codes = read_col(obs, "disease")
    print("h5ad shape", shape, "dtype", data.dtype, flush=True)
    mods, cov = load_modules(sym2i, ensg2i)

    ct_index = {c: i for i, c in enumerate(ct_cats)}
    dis_keep = [i for i, c in enumerate(dis_cats) if "IDH-wildtype glioblastoma" in c]
    valid_cts = [c for c in ([DC] + COMPARTMENTS) if c in ct_index]
    ct_keep = [ct_index[c] for c in valid_cts]
    keep_mask = np.isin(dis_codes, dis_keep) & np.isin(ct_codes, ct_keep)
    target_rows = np.where(keep_mask)[0]
    n_t = len(target_rows)
    tgt_pos = np.full(n_cells, -1, dtype=np.int64)
    tgt_pos[target_rows] = np.arange(n_t)
    print("target myeloid (IDH-wt) cells:", n_t, flush=True)
    ct_of_t = ct_codes[target_rows].astype(np.int16)
    donor_of_t = donor_codes[target_rows].astype(np.int16)
    scores = {name: np.full(n_t, 0.0, dtype=np.float32) for name in mods}

    chunk = 50000
    n_entries = 0
    t1 = time.time()
    for start in range(0, n_cells, chunk):
        end = min(n_cells, start + chunk)
        lo, hi = int(indptr[start]), int(indptr[end])
        d = data[lo:hi]
        ii = indices[lo:hi]
        n_entries += len(d)
        chunk_pos = tgt_pos[start:end]
        rows_local = np.where(chunk_pos >= 0)[0]
        for rl in rows_local:
            g_start = int(indptr[start + rl]) - lo
            g_end = int(indptr[start + rl + 1]) - lo
            v = d[g_start:g_end].astype(np.float32)
            ix = ii[g_start:g_end]
            nz = len(v)
            if nz == 0:
                continue
            order = np.sort(v)
            pos = chunk_pos[rl]
            for name, midx in mods.items():
                mask = np.isin(ix, midx)
                if not mask.any():
                    continue
                mv = v[mask]
                left = np.searchsorted(order, mv, side="left")
                right = np.searchsorted(order, mv, side="right")
                pct = ((left + 1) + right) / 2.0 / nz
                scores[name][pos] = float(pct.sum() / len(midx))
        if start % 200000 == 0:
            print("scanned %d/%d (%.0fs, %.1fM entries)" % (start, n_cells, time.time() - t1, n_entries / 1e6), flush=True)
    print("scan done %.1fs entries %.1fM" % (time.time() - t1, n_entries / 1e6), flush=True)
    h.close()

    cts = np.array(ct_cats)
    donors = np.array(donor_cats)
    ct_t = cts[ct_codes[target_rows]]
    donor_t = donors[donor_codes[target_rows]]
    rows = []
    for donor in sorted(set(donor_t.tolist())):
        for ct in valid_cts:
            m = (donor_t == donor) & (ct_t == ct)
            n = int(m.sum())
            if n == 0:
                continue
            rec = {"donor_id": donor, "cell_type": ct, "n_cells": n}
            for name in mods:
                rec["mean_" + name] = round(float(scores[name][m].mean()), 5)
                rec["median_" + name] = round(float(np.median(scores[name][m])), 5)
            rows.append(rec)
    df = pd.DataFrame(rows).sort_values(["donor_id", "cell_type"])
    df["in_LODO"] = df["donor_id"] != LODO_EXCLUDE
    df.to_csv(CSV_OUT, index=False, encoding="utf-8-sig")
    print("wrote", CSV_OUT, df.shape, flush=True)

    def donor_compare(exclude=None):
        out = {}
        for donor in sorted(set(donor_t.tolist())):
            if exclude and donor == exclude:
                continue
            g = {}
            for ct in [DC] + COMPARTMENTS:
                m = (donor_t == donor) & (ct_t == ct)
                if m.sum() == 0:
                    continue
                g[ct] = {"n": int(m.sum()), **{name: float(scores[name][m].mean()) for name in mods}}
            if DC not in g or g[DC]["n"] < MIN_DC:
                continue
            rec = {"n_dc": g[DC]["n"], "dc": {name: round(g[DC][name], 5) for name in mods}, "deltas": {}}
            for ct in COMPARTMENTS:
                if ct not in g or g[ct]["n"] < MIN_CELLS:
                    continue
                rec["deltas"][ct] = {"n_other": g[ct]["n"],
                                     **{name: round(g[DC][name] - g[ct][name], 5) for name in mods}}
            out[donor] = rec
        return out

    per_donor = donor_compare()
    lodo = donor_compare(exclude=LODO_EXCLUDE)
    summary = {}
    for name in mods:
        summary[name] = {}
        for ct in COMPARTMENTS:
            d_all = [rec["deltas"][ct][name] for rec in per_donor.values() if ct in rec["deltas"]]
            d_l = [rec["deltas"][ct][name] for rec in lodo.values() if ct in rec["deltas"]]
            summary[name][ct] = {
                "n_donors": len(d_all),
                "median_delta_dc_minus_other": round(float(np.median(d_all)), 5) if d_all else None,
                "n_positive": int(sum(1 for d in d_all if d > 0)),
                "n_negative": int(sum(1 for d in d_all if d < 0)),
                "lodo_n_donors": len(d_l),
                "lodo_median_delta": round(float(np.median(d_l)), 5) if d_l else None,
                "lodo_n_positive": int(sum(1 for d in d_l if d > 0)),
                "lodo_n_negative": int(sum(1 for d in d_l if d < 0)),
            }
    dc_mask = ct_t == DC
    other_mask = np.isin(ct_t, COMPARTMENTS)
    keep = donor_t != LODO_EXCLUDE
    pooled, pooled_lodo = {}, {}
    for name in mods:
        pooled[name] = {"dc_mean": round(float(scores[name][dc_mask].mean()), 5),
                        "other_mean": round(float(scores[name][other_mask].mean()), 5),
                        "delta": round(float(scores[name][dc_mask].mean() - scores[name][other_mask].mean()), 5),
                        "n_dc": int(dc_mask.sum()), "n_other": int(other_mask.sum())}
        pooled_lodo[name] = {"dc_mean": round(float(scores[name][dc_mask & keep].mean()), 5),
                             "other_mean": round(float(scores[name][other_mask & keep].mean()), 5),
                             "delta": round(float(scores[name][dc_mask & keep].mean() - scores[name][other_mask & keep].mean()), 5),
                             "n_dc": int((dc_mask & keep).sum()), "n_other": int((other_mask & keep).sum())}
    result = {
        "dataset": "adult_diffuse_glioma_atlas (IDH-wildtype glioblastoma subset)",
        "h5ad_shape": [n_cells, n_genes],
        "score_method": "per-cell mean rank percentile of module genes among non-zero genes (AUCell-like, no top-5% cutoff)",
        "value_note": "X stores normalized values (not raw counts)",
        "n_target_cells": n_t,
        "n_dc": int(dc_mask.sum()),
        "dc_by_donor": dict(sorted(collections.Counter(donor_t[dc_mask].tolist()).items(), key=lambda kv: -kv[1])),
        "modules": cov,
        "cell_type_counts": {c: int((ct_t == c).sum()) for c in valid_cts},
        "per_donor": per_donor,
        "aggregate": summary,
        "pooled": pooled,
        "pooled_lodo": pooled_lodo,
        "lodo": {"exclude": LODO_EXCLUDE, "dc_remaining": int((dc_mask & keep).sum()),
                 "donors_remaining": int(len(set(donor_t[dc_mask & keep].tolist())))},
        "score_file": CSV_OUT,
        "seconds": round(time.time() - t0, 1),
    }
    json.dump(result, open(JSON_OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("wrote", JSON_OUT, flush=True)
    print(json.dumps({"n_dc": result["n_dc"], "pooled": pooled, "pooled_lodo": pooled_lodo,
                      "summary": summary}, ensure_ascii=False)[:1200], flush=True)


if __name__ == "__main__":
    main()

