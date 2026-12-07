# -*- coding: utf-8 -*-
"""T2 图谱 DC 注释质量验证：marker 阳性率/均值、DC vs 其他髓系、LODO 复核。

用法：
  python atlas_dc_marker_audit.py adult   -> 04_results/logs/atlas_dc_markers.json (adult 部分)
  python atlas_dc_marker_audit.py pediatric
脚本按 streaming 方式读取 h5ad 的 X（CSR），只保留目标细胞（DC + 髓系）的 marker 统计。
"""
import collections
import json
import os
import sys
import time

import h5py
import numpy as np

ADULT = r"E:\glioma_pdt_analysis\01_data\cellxgene\diffuse_atlas.h5ad"
PED = r"E:\glioma_pdt_analysis\01_data\cellxgene\pediatric_hgg_myeloid.h5ad"
OUT = r"E:\glioma_pdt_analysis\04_results\logs\atlas_dc_markers.json"

MARKERS = ["CD1C", "CLEC9A", "FCER1A", "ITGAX", "HLA-DRA", "HLA-DPB1",
           "LAMP3", "CD14", "LYZ", "CD68", "MRC1", "CD83"]

TARGET = {
    "adult": {
        "file": ADULT,
        "dataset": "adult_diffuse_glioma_atlas",
        "disease_filter": "IDH-wildtype glioblastoma",
        "cell_types": ["dendritic cell", "macrophage", "microglial cell", "monocyte", "myeloid cell", "cycling myeloid cell"],
        "dc": "dendritic cell",
        "other_myeloid": ["macrophage", "microglial cell", "monocyte", "myeloid cell", "cycling myeloid cell"],
    },
    "pediatric": {
        "file": PED,
        "dataset": "pediatric_hgg_myeloid_atlas",
        "disease_filter": None,
        "cell_types": ["dendritic cell", "macrophage", "microglial cell", "myeloid cell"],
        "dc": "dendritic cell",
        "other_myeloid": ["macrophage", "microglial cell", "myeloid cell"],
    },
}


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
    which = sys.argv[1] if len(sys.argv) > 1 else "adult"
    cfg = TARGET[which]
    path = cfg["file"]
    t0 = time.time()
    with h5py.File(path, "r") as h:
        x = h["X"]
        if not isinstance(x, h5py.Group):
            raise SystemExit("X is dense; not expected for CELLxGENE h5ad")
        enc = str(x.attrs.get("encoding-type"))
        shape = tuple(int(v) for v in x.attrs.get("shape"))
        data = x["data"]
        indices = x["indices"]
        indptr = x["indptr"][:]
        symbols = read_var_column(h["var"], "feature_name")
        obs = h["obs"]
        ct_cats, ct_codes = read_col(obs, "cell_type")
        donor_cats, donor_codes = read_col(obs, "donor_id")
        disease_cats, disease_codes = read_col(obs, "disease") if "disease" in obs else (None, None)
        print("h5ad:", path, "shape", shape, "encoding", enc, "X dtype", data.dtype, flush=True)
        # 判断 counts vs normalized
        sample = data[:200000]
        is_int = bool(np.all(np.mod(sample, 1) == 0)) if sample.size else None
        print("data dtype", data.dtype, "integer-like", is_int, flush=True)
        n_cells, n_genes = shape
        # 疾病子集
        if cfg["disease_filter"]:
            dis_idx = [i for i, c in enumerate(disease_cats) if cfg["disease_filter"] in c]
            disease_mask = np.isin(disease_codes, dis_idx)
        else:
            disease_mask = np.ones(n_cells, dtype=bool)
        # 细胞类型目标
        ct_index = {c: i for i, c in enumerate(ct_cats)}
        target_cts = [c for c in cfg["cell_types"] if c in ct_index]
        target_ct_mask = np.isin(ct_codes, [ct_index[c] for c in target_cts]) & disease_mask
        tgt_rows = np.where(target_ct_mask)[0]
        n_tgt = len(tgt_rows)
        tgt_pos = np.full(n_cells, -1, dtype=np.int64)
        tgt_pos[tgt_rows] = np.arange(n_tgt)
        print("target cells:", n_tgt, "cell types:", {c: int((ct_codes == ct_index[c]).sum()) for c in target_cts}, flush=True)
        # marker -> gene index
        sym2idx = {}
        for i, s in enumerate(symbols):
            sym2idx.setdefault(s.upper(), i)
        marker_gene = [sym2idx.get(m.upper()) for m in MARKERS]
        print("marker genes:", {m: g for m, g in zip(MARKERS, marker_gene)}, flush=True)
        # gene -> marker slot
        gene2slot = {}
        for slot, g in enumerate(marker_gene):
            if g is not None:
                gene2slot[g] = slot
        n_m = len(MARKERS)
        sums = np.zeros((n_tgt, n_m), dtype=np.float64)
        pos = np.zeros((n_tgt, n_m), dtype=bool)
        # streaming
        chunk_cells = 50000
        n_entries = 0
        t1 = time.time()
        for start in range(0, n_cells, chunk_cells):
            end = min(n_cells, start + chunk_cells)
            lo, hi = int(indptr[start]), int(indptr[end])
            d = data[lo:hi]
            ii = indices[lo:hi]
            rows = np.repeat(np.arange(start, end), np.diff(indptr[start:end + 1]))
            n_entries += len(d)
            tp = tgt_pos[rows]
            keep = tp >= 0
            if not keep.any():
                continue
            rows_k = rows[keep]
            tp_k = tp[keep]
            ii_k = ii[keep]
            vals_k = d[keep]
            slot = np.array([gene2slot.get(int(g), -1) for g in ii_k], dtype=np.int64) if False else None
            # 向量化：只有 marker 基因才保留
            slot = np.full(len(ii_k), -1, dtype=np.int64)
            for g, s in gene2slot.items():
                slot[ii_k == g] = s
            mk = slot >= 0
            if not mk.any():
                continue
            tp_m = tp_k[mk]
            slot_m = slot[mk]
            vals_m = vals_k[mk].astype(np.float64)
            flat = tp_m * n_m + slot_m
            np.add.at(sums.reshape(-1), flat, vals_m)
            pos.reshape(-1)[flat] = True
            if start % 200000 == 0:
                print("scanned %d/%d cells (%.0fs, %.1fM entries)" % (start, n_cells, time.time() - t1, n_entries / 1e6), flush=True)
        print("scan done %.1fs, entries %.1fM" % (time.time() - t1, n_entries / 1e6), flush=True)
    # aggregate
    result = {
        "dataset": cfg["dataset"],
        "file": path,
        "h5ad_shape": [n_cells, n_genes],
        "x_encoding": enc,
        "x_dtype": str(data.dtype),
        "x_integer_like": is_int,
        "value_note": "raw counts" if is_int else "normalized values (not raw counts)",
        "disease_filter": cfg["disease_filter"],
        "markers": MARKERS,
        "celltype_counts": {},
        "marker_stats": {},
        "dc_by_donor": {},
    }
    ct_arr = np.array(ct_cats)[ct_codes]
    donor_arr = np.array(donor_cats)[donor_codes]
    ct_tgt = ct_arr[tgt_rows]
    donor_tgt = donor_arr[tgt_rows]
    for c in target_cts:
        m = (ct_tgt == c)
        if m.sum() == 0:
            continue
        result["celltype_counts"][c] = int(m.sum())
        stats = {}
        for slot, mname in enumerate(MARKERS):
            vals = sums[m, slot]
            p = pos[m, slot]
            stats[mname] = {
                "mean": round(float(vals.mean()), 4),
                "pct_positive": round(float(p.mean() * 100), 2),
                "n_positive": int(p.sum()),
            }
        result["marker_stats"][c] = stats
    # DC 供体分布（疾病子集内）
    dc_mask_tgt = (ct_tgt == cfg["dc"])
    dc_rows = tgt_rows[dc_mask_tgt]
    donor_of_dc = donor_tgt[dc_mask_tgt]
    result["dc_by_donor"] = dict(sorted(collections.Counter(donor_of_dc.tolist()).items(), key=lambda kv: -kv[1]))
    result["n_dc_total_in_subset"] = int(len(dc_rows))
    # 供体级 DC vs 其他髓系
    other_mask_tgt = np.isin(ct_tgt, cfg["other_myeloid"])
    key_markers = ["CD1C", "CLEC9A", "FCER1A", "HLA-DRA", "HLA-DPB1", "CD83", "CD14", "LYZ"]
    per_donor = {}
    for d in sorted(set(donor_of_dc.tolist())):
        di = np.where(dc_mask_tgt & (donor_tgt == d))[0]
        oi = np.where(other_mask_tgt & (donor_tgt == d))[0]
        if len(di) < 3 or len(oi) < 10:
            continue
        rec = {"n_dc": int(len(di)), "n_other": int(len(oi)), "markers": {}}
        for mname in key_markers:
            slot = MARKERS.index(mname)
            rec["markers"][mname] = {
                "dc_mean": round(float(sums[di, slot].mean()), 4),
                "other_mean": round(float(sums[oi, slot].mean()), 4),
                "dc_pct": round(float(pos[di, slot].mean() * 100), 2),
                "other_pct": round(float(pos[oi, slot].mean() * 100), 2),
            }
        per_donor[str(d)] = rec
    result["dc_vs_myeloid_by_donor"] = per_donor
    # LODO：排除 donor31（若存在）
    result["lodo"] = {}
    for exclude in (["donor31"] if "donor31" in set(donor_of_dc.tolist()) else []):
        keep_mask = donor_tgt != exclude
        di = np.where(dc_mask_tgt & keep_mask)[0]
        oi = np.where(other_mask_tgt & keep_mask)[0]
        lodo = {"exclude": exclude, "dc_remaining": int(len(di)), "dc_by_donor_remaining": {}, "markers": {}}
        donors_remaining = collections.Counter(donor_tgt[dc_mask_tgt & keep_mask].tolist())
        lodo["dc_by_donor_remaining"] = dict(sorted(donors_remaining.items(), key=lambda kv: -kv[1]))
        for mname in key_markers:
            slot = MARKERS.index(mname)
            lodo["markers"][mname] = {
                "dc_mean": round(float(sums[di, slot].mean()), 4),
                "other_mean": round(float(sums[oi, slot].mean()), 4),
                "dc_pct": round(float(pos[di, slot].mean() * 100), 2),
                "other_pct": round(float(pos[oi, slot].mean() * 100), 2),
            }
        dirs = {}
        for d, rec in per_donor.items():
            if d == exclude:
                continue
            dirs[d] = {mname: (rec["markers"][mname]["dc_mean"] > rec["markers"][mname]["other_mean"])
                       for mname in ("CD1C", "CLEC9A", "FCER1A", "HLA-DRA", "CD83")}
        lodo["per_donor_direction"] = dirs
        result["lodo"][exclude] = lodo
    # 合并已有 JSON
    existing = {}
    if os.path.exists(OUT):
        try:
            existing = json.load(open(OUT, encoding="utf-8"))
        except Exception:  # noqa: BLE001
            existing = {}
    existing[which] = result
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(existing, fh, ensure_ascii=False, indent=1)
    print("written", OUT, "key", which, flush=True)
    print(json.dumps({k: result[k] for k in ("dataset", "n_dc_total_in_subset", "dc_by_donor")}, ensure_ascii=False)[:800], flush=True)


if __name__ == "__main__":
    main()
