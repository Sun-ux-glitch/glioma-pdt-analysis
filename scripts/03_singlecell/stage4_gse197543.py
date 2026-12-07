# -*- coding: utf-8 -*-
"""Stage 4（第 1 部分）：GSE197543 人源髓系定位（患者×区域×细胞类型）。

- 重建 region-aware 伪批量（patient|region|celltype，每格 ≥20 细胞）
- M_rel 评分（ssGSEA + 平均秩；GSVA 作为第三方法）
- 区域比较：center vs periphery（配对 4 人）；tumor vs PBMC（配对 5 人）
- 统计单位：患者；n 小，只报效应量与方向，Wilcoxon 最小 p 仅作参考
输出：
  04_results/tables/gse197543_pseudobulk_region.csv
  04_results/tables/gse197543_region_scores.csv
  04_results/logs/stage4_gse197543_summary.json
"""
import gzip
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
LOG = os.path.join(BASE, "04_results", "logs")
UMI = r"E:\glioma_pdt_public_data\GSE197543\GSE197543_UMIsMatrix.txt.gz"
COLDATA = os.path.join(TAB, "gse197543_colData_corrected.csv")
MIN_CELLS = 20
MYELOID = ["Monocytes", "Macrophages", "Microglia"]


def build_groups():
    cd = pd.read_csv(COLDATA, dtype=str)
    cd["patient_id"] = cd["patient_id"].astype(str)
    cd["region"] = cd["region"].astype(str)
    cd["CellAnnotation"] = cd["CellAnnotation"].astype(str)
    cd["group"] = cd["patient_id"] + "|" + cd["region"] + "|" + cd["CellAnnotation"]
    counts = cd["group"].value_counts()
    keep = counts[counts >= MIN_CELLS].index
    groups = sorted(keep)
    gidx = {g: i for i, g in enumerate(groups)}
    codes = cd["group"].map(gidx)
    codes = codes.fillna(-1).astype(int).values
    meta = pd.DataFrame({"group": groups})
    parts = meta["group"].str.split("|", expand=True)
    meta["patient_id"], meta["region"], meta["cell_type"] = parts[0], parts[1], parts[2]
    meta["n_cells"] = [int((codes == i).sum()) for i in range(len(groups))]
    return cd, codes, groups, meta


def build_pseudobulk(codes, n_groups):
    rows, genes = [], []
    with gzip.open(UMI, "rt", encoding="utf-8", errors="replace") as fh:
        fh.readline()
        for i, line in enumerate(fh):
            tab = line.find("\t")
            g = line[:tab].strip()
            vec = np.fromstring(line[tab + 1:], sep="\t")
            mask = codes >= 0
            rows.append(np.bincount(codes[mask], weights=vec[mask], minlength=n_groups))
            genes.append(g)
            if (i + 1) % 5000 == 0:
                print("streamed", i + 1, flush=True)
    mat = np.vstack(rows)
    for j in range(n_groups):
        mat[:, j] = mat[:, j] / max(1, int((codes == j).sum()))
    return genes, mat


def score(pb, ensg_list):
    import gseapy as gp
    import decoupler as dc
    gset = [e for e in ensg_list if e in pb.columns]
    mat = pb  # samples × genes
    ss = gp.ssgsea(data=mat.T, gene_sets={"M": gset}, min_size=5, max_size=1000,
                   permutation_num=None, no_plot=True, verbose=False)
    ss_s = ss.res2d.set_index("Name")["ES"].astype(float)
    ranks = mat.rank(axis=1, method="average")
    rank = ranks[gset].mean(axis=1)
    rank = (rank - rank.mean()) / max(1e-9, rank.std())
    net = pd.DataFrame({"source": ["M"] * len(gset), "target": gset})
    gs = dc.mt.gsva(data=mat, net=net, tmin=5, verbose=False)[0]["M"].astype(float)
    return pd.DataFrame({"ssgsea": ss_s, "rank": rank, "gsva": gs})


def main():
    cd, codes, groups, meta = build_groups()
    print("groups", len(groups), "cells", len(cd))
    genes, mat = build_pseudobulk(codes, len(groups))
    pb = pd.DataFrame(mat.T, index=groups, columns=genes)
    pb.to_csv(os.path.join(TAB, "gse197543_pseudobulk_region.csv"), encoding="utf-8-sig")
    meta.to_csv(os.path.join(TAB, "gse197543_pseudobulk_region_meta.csv"), index=False, encoding="utf-8-sig")

    modules = {}
    for name, f in [("M_rel", "module_pdt_relative_human.csv"), ("M_rel_noNK", "module_pdt_relative_nonk_human.csv")]:
        df = pd.read_csv(os.path.join(TAB, f))
        modules[name] = list(df["human_ensg"].dropna().unique())
    scores = {}
    for name, ensg in modules.items():
        s = score(pb, ensg)
        s.index.name = "group"
        s.to_csv(os.path.join(TAB, "gse197543_region_scores_%s.csv" % name), encoding="utf-8-sig")
        scores[name] = s

    # 分析
    out = {"groups": len(groups), "cells": int(len(cd)), "comparisons": {}}
    main = scores["M_rel"].join(meta.set_index("group")[["patient_id", "region", "cell_type", "n_cells"]])
    main = main[main["cell_type"].isin(MYELOID)]
    main.to_csv(os.path.join(TAB, "gse197543_region_scores_myeloid.csv"), encoding="utf-8-sig")
    for mod in ["M_rel", "M_rel_noNK"]:
        s = scores[mod].join(meta.set_index("group")[["patient_id", "region", "cell_type", "n_cells"]])
        s = s[s["cell_type"].isin(MYELOID)]
        res = {}
        for ct in MYELOID:
            sub = s[s["cell_type"] == ct]
            # center vs periphery（同一患者配对）
            piv = sub.pivot_table(index="patient_id", columns="region", values="ssgsea", aggfunc="mean")
            if {"center", "periphery"}.issubset(piv.columns):
                pairs = piv[["center", "periphery"]].dropna()
                d = (pairs["periphery"] - pairs["center"])
                res[ct + "_center_vs_periphery"] = {
                    "n_pairs": int(len(pairs)), "median_delta_periphery_minus_center": round(float(d.median()), 4),
                    "direction": "periphery>center" if d.median() > 0 else "periphery<center",
                    "p_wilcoxon": round(float(stats.wilcoxon(pairs["center"], pairs["periphery"]).pvalue), 4) if len(pairs) >= 3 else None,
                }
            # tumor vs PBMC
            t = sub[sub.region.isin(["center", "periphery"])].groupby("patient_id")["ssgsea"].mean()
            p = sub[sub.region == "PBMC"].groupby("patient_id")["ssgsea"].mean()
            pair = pd.concat([t.rename("tumor"), p.rename("PBMC")], axis=1).dropna()
            if len(pair) >= 3:
                d = pair["tumor"] - pair["PBMC"]
                res[ct + "_tumor_vs_PBMC"] = {
                    "n_pairs": int(len(pair)), "median_delta_tumor_minus_PBMC": round(float(d.median()), 4),
                    "direction": "tumor>PBMC" if d.median() > 0 else "tumor<PBMC",
                    "p_wilcoxon": round(float(stats.wilcoxon(pair["tumor"], pair["PBMC"]).pvalue), 4),
                }
        out["comparisons"][mod] = res
    json.dump(out, open(os.path.join(LOG, "stage4_gse197543_summary.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1)[:2500])


if __name__ == "__main__":
    main()
