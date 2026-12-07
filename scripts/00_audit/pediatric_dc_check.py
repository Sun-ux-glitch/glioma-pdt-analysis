# -*- coding: utf-8 -*-
"""儿科高级别胶质瘤髓系图谱：DC 细胞特征与模块打分可行性验证。

输出：04_results/logs/pediatric_dc_analysis.json
"""
import collections
import json
import sys

import h5py
import numpy as np
from scipy import sparse


def read_col(obs, key):
    node = obs[key]
    if isinstance(node, h5py.Group):
        cats = [c.decode() if isinstance(c, bytes) else str(c) for c in node["categories"][:]]
        return cats, node["codes"][:]
    arr = node[:]
    vals = [x.decode() if isinstance(x, bytes) else str(x) for x in arr]
    cats = sorted(set(vals))
    lut = {c: i for i, c in enumerate(cats)}
    return cats, np.array([lut[v] for v in vals], dtype=np.int32)


def read_var_column(var, key):
    """var 列可能是普通 dataset，也可能是 categorical group。"""
    node = var[key]
    if isinstance(node, h5py.Group):
        cats = [c.decode() if isinstance(c, bytes) else str(c) for c in node["categories"][:]]
        codes = node["codes"][:]
        return [cats[int(c)] for c in codes]
    return [s.decode() if isinstance(s, bytes) else str(s) for s in node[:]]


def main(path):
    out = {}
    with h5py.File(path, "r") as h:
        var = h["var"]
        symbols = read_var_column(var, "feature_name")
        genes = read_var_column(var, "_index")
        X = h["X"]
        mat = sparse.csr_matrix((X["data"][:], X["indices"][:], X["indptr"][:]),
                                shape=tuple(int(v) for v in X.attrs["shape"]))
        obs = h["obs"]
        cats, codes = read_col(obs, "cell_type")
        donors, dcodes = read_col(obs, "donor_id")
        timepoints = read_col(obs, "timepoint")
    names = symbols if symbols else genes
    name2idx = {}
    for i, s in enumerate(names):
        name2idx.setdefault(s, i)
        if s.startswith("ENSG") is False and s.upper() not in name2idx:
            name2idx.setdefault(s.upper(), i)

    # 归一化：CPM-like + log1p
    lib = np.asarray(mat.sum(axis=1)).ravel()
    lib[lib == 0] = 1
    norm = mat.multiply(1e4 / lib[:, None]).tocsr()
    norm.data = np.log1p(norm.data)

    def mean_expr(idxs, gene_list):
        rows = []
        for g in gene_list:
            i = name2idx.get(g)
            if i is None:
                continue
            rows.append((g, i))
        vals = {}
        for g, i in rows:
            col = norm[:, i].toarray().ravel()
            vals[g] = {"mean": round(float(col[idxs].mean()), 4),
                       "pct": round(float((col[idxs] > 0).mean() * 100), 2)}
        return vals

    ct_index = {c: np.where(codes == i)[0] for i, c in enumerate(cats)}
    dc_idx = ct_index.get("dendritic cell", np.array([], dtype=int))
    mac_idx = ct_index.get("macrophage", np.array([], dtype=int))
    mg_idx = ct_index.get("microglial cell", np.array([], dtype=int))
    my_idx = ct_index.get("myeloid cell", np.array([], dtype=int))

    # 1) DC 谱系 marker
    lineage = ["CD1C", "CLEC9A", "FCER1A", "ITGAX", "THBD", "XCR1", "LILRA4", "CLEC4C",
               "HLA-DRA", "HLA-DPB1", "CD14", "FCGR3A", "LYZ", "CD68", "MRC1", "CD83", "CCR7", "LAMP3"]
    out["n_cells"] = int(mat.shape[0])
    out["n_genes"] = int(mat.shape[1])
    out["cell_type_counts"] = {c: int((codes == i).sum()) for i, c in enumerate(cats)}
    out["n_dc"] = int(len(dc_idx))
    out["lineage"] = {
        "DC": mean_expr(dc_idx, lineage),
        "Macrophage": mean_expr(mac_idx, lineage),
        "Microglia": mean_expr(mg_idx, lineage),
        "Myeloid": mean_expr(my_idx, lineage),
    }

    # 2) 抗原呈递 / 共刺激模块（可行性演示）
    module_ap = ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "CD74",
                 "TAP1", "TAP2", "PSMB8", "PSMB9", "B2M"]
    module_costim = ["CD40", "CD80", "CD86", "CD83", "CCR7", "LAMP3", "TNFSF4", "ICOSLG"]
    pdt_genes = ["IL6", "TGFB3", "IL23A", "CFH", "GALNT3", "SMC4", "VAV3", "SOCS3", "CCL5", "CXCL9", "CXCL10"]

    def module_score(idxs, gene_list):
        idx = [name2idx[g] for g in gene_list if g in name2idx]
        if not idx or len(idxs) == 0:
            return None
        sub = norm[idxs][:, idx]
        return {"n_genes": len(idx), "mean": round(float(np.asarray(sub.mean(axis=1)).ravel().mean()), 4)}

    out["module_AP"] = {"DC": module_score(dc_idx, module_ap), "Macrophage": module_score(mac_idx, module_ap),
                        "Microglia": module_score(mg_idx, module_ap)}
    out["module_costim"] = {"DC": module_score(dc_idx, module_costim), "Macrophage": module_score(mac_idx, module_costim),
                            "Microglia": module_score(mg_idx, module_costim)}
    out["module_PDTcandidate"] = {"DC": module_score(dc_idx, pdt_genes), "Macrophage": module_score(mac_idx, pdt_genes),
                                  "Microglia": module_score(mg_idx, pdt_genes)}

    # 3) 每供体 DC 数与前 3 供体的模块分数
    dc_donors = collections.Counter(donors[dcodes[d_idx]] for d_idx in dc_idx)
    out["dc_by_donor"] = dict(sorted(dc_donors.items(), key=lambda kv: -kv[1]))
    print(json.dumps(out, ensure_ascii=False, indent=1)[:4000])
    with open(r"E:\glioma_pdt_analysis\04_results\logs\pediatric_dc_analysis.json", "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main(sys.argv[1])
