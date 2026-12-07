# -*- coding: utf-8 -*-
"""成人 GBM Diffuse atlas：DC 计数、供体覆盖、PDT 模块评分（流式，内存友好）。

输入：E:\\glioma_pdt_analysis\\01_data\\cellxgene\\diffuse_atlas.h5ad
输出：04_results/logs/adult_atlas_dc_analysis.json + 04_results/adult_atlas_dc_summary.md
"""
import collections
import json
import os
import sys
import time

import h5py
import numpy as np
from scipy import sparse

BASE = r"E:\glioma_pdt_analysis"
H5 = BASE + r"\01_data\cellxgene\diffuse_atlas.h5ad"
OUT_JSON = BASE + r"\04_results\logs\adult_atlas_dc_analysis.json"
OUT_MD = BASE + r"\04_results\adult_atlas_dc_summary.md"

MODULE_FILES = {
    "M_shared": BASE + r"\04_results\tables\module_shared.csv",
    "M_rel": BASE + r"\04_results\tables\module_pdt_relative.csv",
    "M_AP": None,
    "M_costim": None,
}
EXTRA_MODULES = {
    "M_AP": ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74", "TAP1", "TAP2", "PSMB8", "PSMB9", "B2M"],
    "M_costim": ["CD40", "CD80", "CD86", "CD83", "CCR7", "LAMP3", "ICOSLG", "TNFSF4"],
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


def read_var(var, key):
    node = var[key]
    if isinstance(node, h5py.Group):
        cats = [c.decode() if isinstance(c, bytes) else str(c) for c in node["categories"][:]]
        codes = node["codes"][:]
        return [cats[int(c)] for c in codes]
    return [s.decode() if isinstance(s, bytes) else str(s) for s in node[:]]


def load_module_genes():
    genes = {}
    for name, path in MODULE_FILES.items():
        if path and os.path.exists(path):
            import csv
            with open(path, encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh))
            genes[name] = [r["gene"].upper() for r in rows if r.get("gene")]
        elif name in EXTRA_MODULES:
            genes[name] = EXTRA_MODULES[name]
    return genes


def main():
    t0 = time.time()
    print("open", H5)
    with h5py.File(H5, "r") as h:
        X = h["X"]
        shape = tuple(int(v) for v in X.attrs["shape"])
        print("X shape:", shape)
        symbols = read_var(h["var"], "feature_name")
        obs = h["obs"]
        print("obs cols:", [k for k in obs.keys()][:20], "...")
        ct_cats, ct_codes = read_col(obs, "cell_type")
        out = {"n_cells": int(shape[0]), "n_genes": int(shape[1])}
        for key in ("donor_id", "disease", "tissue", "assay"):
            if key in obs:
                cats, codes = read_col(obs, key)
                out["columns_" + key] = {c: int((codes == i).sum()) for i, c in enumerate(cats)}
        # DC 专项
        dc_labels = [i for i, c in enumerate(ct_cats) if "dendritic" in c.lower()]
        dc_mask = np.isin(ct_codes, dc_labels)
        out["cell_type_counts"] = {c: int((ct_codes == i).sum()) for i, c in enumerate(ct_cats)}
        out["n_dc"] = int(dc_mask.sum())
        out["pct_dc"] = round(100.0 * out["n_dc"] / shape[0], 3)
        # 疾病子集（IDH-wt GBM）
        if "disease" in obs:
            dis_cats, dis_codes = read_col(obs, "disease")
            gbm = [i for i, c in enumerate(dis_cats) if "IDH-wildtype glioblastoma" in c]
            gbm_mask = np.isin(dis_codes, gbm)
            out["n_idhwt_gbm_cells"] = int(gbm_mask.sum())
            if "donor_id" in obs:
                donor_cats, donor_codes = read_col(obs, "donor_id")
                dc_gbm = dc_mask & gbm_mask
                per = collections.Counter(donor_cats[int(c)] for c in donor_codes[dc_gbm])
                out["dc_in_idhwt_gbm_by_donor"] = dict(sorted(per.items(), key=lambda kv: -kv[1]))
                # GBM 中每种细胞类型的供体数
                ct_donor = {}
                for i, c in enumerate(ct_cats):
                    m = gbm_mask & (ct_codes == i)
                    ct_donor[c] = {"cells": int(m.sum()),
                                   "donors": len(set(donor_cats[int(x)] for x in donor_codes[m]))}
                out["idhwt_gbm_celltypes"] = ct_donor
        # 所有 DC 的供体分布
        if "donor_id" in obs:
            donor_cats, donor_codes = read_col(obs, "donor_id")
            out["dc_by_donor_all"] = dict(sorted(
                collections.Counter(donor_cats[int(c)] for c in donor_codes[dc_mask]).items(),
                key=lambda kv: -kv[1]))
        # ---------- 流式模块打分 ----------
        modules = load_module_genes()
        name2idx = {}
        for i, s in enumerate(symbols):
            name2idx.setdefault(s.upper(), i)
        mod_cols = {}
        for m, genes in modules.items():
            cols = [name2idx[g] for g in genes if g in name2idx]
            if cols:
                mod_cols[m] = np.array(sorted(set(cols)), dtype=np.int64)
        out["module_gene_coverage"] = {m: int(len(c)) for m, c in mod_cols.items()}
        n = shape[0]
        scores = {m: np.full(n, np.nan, dtype=np.float32) for m in mod_cols}
        indptr = X["indptr"][:]
        data = X["data"]
        indices = X["indices"]
        chunk = 20000
        for start in range(0, n, chunk):
            end = min(n, start + chunk)
            d = data[indptr[start]:indptr[end]]
            ii = indices[indptr[start]:indptr[end]]
            local_ptr = indptr[start:end] - indptr[start]
            rows = np.repeat(np.arange(end - start), np.diff(indptr[start:end + 1]))
            # 归一化（CPM-like），再按基因集求均值
            lib = np.bincount(rows, weights=d, minlength=end - start).astype(np.float64)
            lib[lib == 0] = 1
            val = d.astype(np.float64) / lib[rows]
            for m, cols in mod_cols.items():
                mask = np.isin(ii, cols)
                if not mask.any():
                    continue
                sums = np.bincount(rows[mask], weights=val[mask], minlength=end - start)
                cnt = np.bincount(rows[mask], minlength=end - start)
                sc = np.where(cnt > 0, sums / np.maximum(cnt, 1), 0.0)
                # 对数变换的近似（log1p * 1e4 与直接比例略有差异，用于可行性比较足够）
                scores[m][start:end] = np.log1p(sc * 1e4)
            if start % 200000 == 0:
                print("scored", start, "cells", round(time.time() - t0, 1), "s")
        # 聚合
        cells = {}
        for ct_i, ct in enumerate(ct_cats):
            m = ct_codes == ct_i
            if m.sum() == 0:
                continue
            row = {}
            for mod, sc in scores.items():
                v = sc[m]
                v = v[~np.isnan(v)]
                if len(v):
                    row[mod] = round(float(v.mean()), 4)
            cells[ct] = row
        out["module_scores_by_celltype"] = cells
        # DC vs other myeloid，供体级
        if "donor_id" in obs:
            myeloid = [i for i, c in enumerate(ct_cats) if c in ("macrophage", "microglial cell", "monocyte", "myeloid cell")]
            other_mask = np.isin(ct_codes, myeloid)
            by_donor = {}
            dc_all = np.where(dc_mask)[0]
            for dname in sorted(set(donor_cats[int(c)] for c in donor_codes[dc_all])):
                donor_val = int(np.where(np.array(donor_cats) == dname)[0][0])
                di = dc_all[donor_codes[dc_all] == donor_val]
                oi = np.where(other_mask & (donor_codes == donor_val))[0]
                if len(di) < 3 or len(oi) < 10:
                    continue
                rec = {"n_dc": int(len(di)), "n_other": int(len(oi))}
                for mod, sc in scores.items():
                    rec[mod] = {"dc": round(float(np.nanmean(sc[di])), 4),
                                "other": round(float(np.nanmean(sc[oi])), 4)}
                by_donor[str(dname)] = rec
            out["module_dc_vs_myeloid_by_donor"] = by_donor
    out["seconds"] = round(time.time() - t0, 1)
    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    json.dump(out, open(OUT_JSON, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(json.dumps({k: out[k] for k in ("n_cells", "n_dc", "pct_dc", "n_idhwt_gbm_cells") if k in out},
                     ensure_ascii=False, indent=1))
    # 摘要 markdown
    lines = ["# 成人 GBM Diffuse atlas：DC 可行性检查", ""]
    lines.append("- 细胞总数：%d；DC：%d（%.3f%%）" % (out["n_cells"], out["n_dc"], out["pct_dc"]))
    if "n_idhwt_gbm_cells" in out:
        lines.append("- IDH-wt GBM 子集细胞数：%d" % out["n_idhwt_gbm_cells"])
        lines.append("- IDH-wt GBM 中 DC 的供体分布：%s" % json.dumps(out.get("dc_in_idhwt_gbm_by_donor", {}), ensure_ascii=False))
        lines.append("")
        lines.append("## IDH-wt GBM 各细胞类型（细胞数 / 供体数）")
        for ct, v in sorted(out.get("idhwt_gbm_celltypes", {}).items(), key=lambda kv: -kv[1]["cells"]):
            lines.append("- %s: %d 细胞 / %d 供体" % (ct, v["cells"], v["donors"]))
    lines.append("")
    lines.append("## 模块覆盖基因数")
    lines.append(json.dumps(out.get("module_gene_coverage", {}), ensure_ascii=False))
    lines.append("")
    lines.append("## 细胞类型模块均分")
    for ct, v in sorted(out.get("module_scores_by_celltype", {}).items()):
        lines.append("- %s: %s" % (ct, json.dumps(v, ensure_ascii=False)))
    lines.append("")
    lines.append("## 供体级 DC vs 其他髓系")
    for d, v in out.get("module_dc_vs_myeloid_by_donor", {}).items():
        lines.append("- %s: n_dc=%d, %s" % (d, v["n_dc"], json.dumps({m: v[m] for m in v if m not in ("n_dc", "n_other")}, ensure_ascii=False)))
    open(OUT_MD, "w", encoding="utf-8").write("\n".join(lines))
    print("written", OUT_JSON, OUT_MD)


if __name__ == "__main__":
    main()
