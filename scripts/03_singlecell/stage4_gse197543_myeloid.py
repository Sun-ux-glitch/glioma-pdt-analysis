# -*- coding: utf-8 -*-
"""Stage 4（第 1 部分修订）：GSE197543 髓系（Monocytes+Macrophages+Microglia 合并）
患者×区域 水平 M_rel 评分与区域比较（配对 n=4 / n=5）。
"""
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
LOG = os.path.join(BASE, "04_results", "logs")
PB = os.path.join(TAB, "gse197543_pseudobulk_region.csv")
META = os.path.join(TAB, "gse197543_pseudobulk_region_meta.csv")
MYELOID = ["Monocytes", "Macrophages", "Microglia"]


def score(pb, ensg_list):
    import gseapy as gp
    import decoupler as dc
    gset = [e for e in ensg_list if e in pb.columns]
    ss = gp.ssgsea(data=pb.T, gene_sets={"M": gset}, min_size=5, max_size=1000,
                   permutation_num=None, no_plot=True, verbose=False)
    ss_s = ss.res2d.set_index("Name")["ES"].astype(float)
    ranks = pb.rank(axis=1, method="average")
    rank = ranks[gset].mean(axis=1)
    rank = (rank - rank.mean()) / max(1e-9, rank.std())
    net = pd.DataFrame({"source": ["M"] * len(gset), "target": gset})
    gs = dc.mt.gsva(data=pb, net=net, tmin=5, verbose=False)[0]["M"].astype(float)
    return pd.DataFrame({"ssgsea": ss_s, "rank": rank, "gsva": gs})


def main():
    pb = pd.read_csv(PB, index_col=0)
    meta = pd.read_csv(META)
    meta = meta[meta.cell_type.isin(MYELOID)]
    assert len(meta) > 0
    # 按患者×区域加权合并髓系
    rows = {}
    for (pid, region), sub in meta.groupby(["patient_id", "region"]):
        if sub.n_cells.sum() < 20:
            continue
        w = sub.n_cells.values / sub.n_cells.sum()
        vec = (pb.loc[sub.group].values * w[:, None]).sum(axis=0)
        rows["%s|%s" % (pid, region)] = vec
    pb_my = pd.DataFrame.from_dict(rows, orient="index", columns=pb.columns)
    pb_my.index.name = "sample"
    pb_my.to_csv(os.path.join(TAB, "gse197543_pseudobulk_myeloid.csv"), encoding="utf-8-sig")
    print("myeloid samples", pb_my.shape)

    modules = {}
    for name, f in [("M_rel", "module_pdt_relative_human.csv"), ("M_rel_noNK", "module_pdt_relative_nonk_human.csv")]:
        df = pd.read_csv(os.path.join(TAB, f))
        modules[name] = list(df["human_ensg"].dropna().unique())

    out = {"samples": int(len(pb_my)), "comparisons": {}}
    for name, ensg in modules.items():
        sc = score(pb_my, ensg)
        sc.index.name = "sample"
        sc["patient_id"] = [i.split("|")[0] for i in sc.index]
        sc["region"] = [i.split("|")[1] for i in sc.index]
        sc.to_csv(os.path.join(TAB, "gse197543_myeloid_scores_%s.csv" % name), encoding="utf-8-sig")
        # z-score（跨样本）用于效应量
        z = sc.copy()
        for c in ["ssgsea", "rank", "gsva"]:
            z[c] = (z[c] - z[c].mean()) / z[c].std(ddof=0)
        res = {}
        # center vs periphery
        piv = z.pivot_table(index="patient_id", columns="region", values="ssgsea", aggfunc="mean")
        if {"center", "periphery"}.issubset(piv.columns):
            p = piv[["center", "periphery"]].dropna()
            d = p["periphery"] - p["center"]
            res["center_vs_periphery"] = {
                "n_pairs": int(len(p)), "median_delta_z_periphery_minus_center": round(float(d.median()), 3),
                "direction": "periphery>center" if d.median() > 0 else "periphery<center",
                "p_wilcoxon": round(float(stats.wilcoxon(p["center"], p["periphery"]).pvalue), 4) if len(p) >= 3 else None,
                "pairs": {k: [round(float(v["center"]), 3), round(float(v["periphery"]), 3)] for k, v in p.iterrows()},
            }
        # tumor vs PBMC
        t = z[z.region.isin(["center", "periphery"])].groupby("patient_id")["ssgsea"].mean()
        pbm = z[z.region == "PBMC"].groupby("patient_id")["ssgsea"].mean()
        pair = pd.concat([t.rename("tumor"), pbm.rename("PBMC")], axis=1).dropna()
        if len(pair) >= 3:
            d = pair["tumor"] - pair["PBMC"]
            res["tumor_vs_PBMC"] = {
                "n_pairs": int(len(pair)), "median_delta_z_tumor_minus_PBMC": round(float(d.median()), 3),
                "direction": "tumor>PBMC" if d.median() > 0 else "tumor<PBMC",
                "p_wilcoxon": round(float(stats.wilcoxon(pair["tumor"], pair["PBMC"]).pvalue), 4),
                "pairs": {k: [round(float(v.iloc[0]), 3), round(float(v.iloc[1]), 3)] for k, v in pair.iterrows()},
            }
        out["comparisons"][name] = res
    json.dump(out, open(os.path.join(LOG, "stage4_gse197543_myeloid_summary.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1)[:2500])


if __name__ == "__main__":
    main()
