# -*- coding: utf-8 -*-
"""T-SCP1 步骤 1：解析 SCP393 四个官方文件，验证 Hierarchy 象限方向。

- Hierarchy.SS2.txt：6,863 malignant 细胞 (NAME, X, Y)
- Metadata.SS2.txt：7,930 细胞 × 15 列（含 8 个模块分数）
- tSNE.SS2.txt：7,930 细胞 (NAME, X, Y, LABELS)
- MetaModules.tsv：8 个 meta-module 基因集

输出（仅诊断到 logs）：04_results/logs/scp393_states_parse_diag.json
"""
import json
import os

import numpy as np
import pandas as pd

WX = r"C:\Users\24439\Documents\xwechat_files\wxid_fzjk5umpxye722_3ab9\msg\file\2026-12"
BASE = r"E:\glioma_pdt_analysis"
LOG = os.path.join(BASE, "04_results", "logs")

F_HIER = os.path.join(WX, "IDHwt.GBM.Hierarchy.SS2.txt")
F_META = os.path.join(WX, "IDHwt.GBM.Metadata.SS2 (1).txt")
F_TSNE = os.path.join(WX, "IDHwtGBM.tSNE.SS2(1).txt")
F_MODS = os.path.join(WX, "IDHwt.GBM.MetaModules.tsv")


def read_scp(path):
    df = pd.read_csv(path, sep="\t", header=0, dtype=str)
    return df[df.iloc[:, 0] != "TYPE"].reset_index(drop=True)


def main():
    hier = read_scp(F_HIER)
    meta = read_scp(F_META)
    tsne = read_scp(F_TSNE)
    mods = pd.read_csv(F_MODS, sep="\t")
    print("hier", hier.shape, "meta", meta.shape, "tsne", tsne.shape, "mods", mods.shape)

    num_cols = ["MESlike2", "MESlike1", "AClike", "OPClike", "NPClike1", "NPClike2", "G1S", "G2M"]
    for c in num_cols:
        meta[c] = pd.to_numeric(meta[c], errors="coerce")
    hier["X"] = pd.to_numeric(hier["X"], errors="coerce")
    hier["Y"] = pd.to_numeric(hier["Y"], errors="coerce")

    # 集合核对
    h_names = set(hier["NAME"])
    m_names = set(meta["NAME"])
    t_names = set(tsne["NAME"])
    print("hier unique", len(h_names), "meta unique", len(m_names), "tsne unique", len(t_names))
    print("hier∩meta", len(h_names & m_names), "meta∩tsne", len(m_names & t_names), "hier-meta", len(h_names - m_names))

    m = hier.merge(meta, on="NAME", how="inner")
    print("merged malicious", len(m), "cellassignment", m["CellAssignment"].value_counts().to_dict())

    # 象限（以 0 为界），先用 4 个符号组合
    m["qx"] = np.where(m["X"] >= 0, "x+", "x-")
    m["qy"] = np.where(m["Y"] >= 0, "y+", "y-")
    m["quadrant"] = m["qx"] + m["qy"]
    # 状态分数
    m["MES"] = m[["MESlike1", "MESlike2"]].mean(axis=1)
    m["NPC"] = m[["NPClike1", "NPClike2"]].mean(axis=1)
    m["AC"] = m["AClike"]
    m["OPC"] = m["OPClike"]

    stat = {}
    for q, sub in m.groupby("quadrant"):
        stat[q] = {
            "n": int(len(sub)),
            "mean_MES": round(float(sub["MES"].mean()), 3),
            "mean_AC": round(float(sub["AC"].mean()), 3),
            "mean_OPC": round(float(sub["OPC"].mean()), 3),
            "mean_NPC": round(float(sub["NPC"].mean()), 3),
        }
    print(json.dumps(stat, ensure_ascii=False, indent=1))

    # 每个状态得分最高的象限
    best = {}
    for s in ["MES", "AC", "OPC", "NPC"]:
        key = "mean_" + s
        best[s] = max(stat, key=lambda q: stat[q][key])
    print("best quadrant per state:", best)

    # 坐标范围
    diag = {
        "shapes": {"hier": list(hier.shape), "meta": list(meta.shape), "tsne": list(tsne.shape), "mods": list(mods.shape)},
        "unique": {"hier": len(h_names), "meta": len(m_names), "tsne": len(t_names)},
        "overlap": {"hier_meta": len(h_names & m_names), "meta_tsne": len(m_names & t_names), "hier_minus_meta": len(h_names - m_names)},
        "cellassignment_in_hier": m["CellAssignment"].value_counts().to_dict(),
        "quadrant_stats": stat,
        "best_quadrant_per_state": best,
        "x_range": [round(float(hier["X"].min()), 3), round(float(hier["X"].max()), 3)],
        "y_range": [round(float(hier["Y"].min()), 3), round(float(hier["Y"].max()), 3)],
    }
    json.dump(diag, open(os.path.join(LOG, "scp393_states_parse_diag.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("written diag")


if __name__ == "__main__":
    main()
