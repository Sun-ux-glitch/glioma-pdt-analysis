# -*- coding: utf-8 -*-
"""T-SCP1：解析 SCP393 官方四文件，生成 Neftel 层级状态标签（v2）。

输入（微信接收）：
  01_data/downloads/scp393_manual/
    IDHwt.GBM.Hierarchy.SS2.txt   (6,863 malignant, NAME X Y)
    IDHwt.GBM.Metadata.SS2 (1).txt (7,930 cells, 15 cols)
    IDHwtGBM.tSNE.SS2(1).txt       (7,930 cells, NAME X Y LABELS)
    IDHwt.GBM.MetaModules.tsv      (8 meta-module gene sets)
输出：
  04_results/tables/scp393_hierarchy_states.csv
  04_results/tables/neftel_cell_states_v2.csv
  04_results/logs/scp393_states_processing.json
"""
import json
import os

import numpy as np
import pandas as pd

WX = os.environ.get("SCP393_DIR", r"E:\glioma_pdt_analysis\01_data\downloads\scp393_manual")
BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
LOG = os.path.join(BASE, "04_results", "logs")

F_HIER = os.path.join(WX, "IDHwt.GBM.Hierarchy.SS2.txt")
F_META = os.path.join(WX, "IDHwt.GBM.Metadata.SS2.txt")
F_TSNE = os.path.join(WX, "IDHwtGBM.tSNE.SS2.txt")
F_MODS = os.path.join(WX, "IDHwt.GBM.MetaModules.tsv")
F_FINAL = os.path.join(BASE, "01_data", "downloads", "neftel_cell_states_final.csv")

# 名称归一化：小写 + BT85→MGH85（官方文件中同一肿瘤的两种写法）
def norm_name(s):
    return s.str.lower().str.replace(r"^bt85", "mgh85", regex=True)


def read_scp(path):
    df = pd.read_csv(path, sep="\t", header=0, dtype=str)
    return df[df.iloc[:, 0] != "TYPE"].reset_index(drop=True)


def main():
    hier = read_scp(F_HIER)
    meta = read_scp(F_META)
    tsne = read_scp(F_TSNE)
    mods = pd.read_csv(F_MODS, sep="\t")
    for c in ["X", "Y"]:
        hier[c] = pd.to_numeric(hier[c], errors="coerce")
    num_cols = ["MESlike2", "MESlike1", "AClike", "OPClike", "NPClike1", "NPClike2", "G1S", "G2M"]
    for c in num_cols:
        meta[c] = pd.to_numeric(meta[c], errors="coerce")

    # 名称对齐（归一化）
    hier["key"] = norm_name(hier["NAME"])
    meta["key"] = norm_name(meta["NAME"])
    tsne["key"] = norm_name(tsne["NAME"])
    assert hier.key.is_unique and meta.key.is_unique and tsne.key.is_unique
    h_keys, m_keys, t_keys = set(hier.key), set(meta.key), set(tsne.key)
    assert h_keys <= m_keys, "hierarchy 细胞未全部匹配 metadata"
    assert m_keys == t_keys, "metadata 与 tSNE 细胞不一致"

    m = hier.merge(meta.drop(columns=["NAME"]), on="key", how="inner", suffixes=("", "_meta"))
    assert len(m) == len(hier) == 6863, (len(m), len(hier))
    assert (m["CellAssignment"] == "Malignant").all()

    # 模块分数 -> 四状态分数
    m["MES"] = m[["MESlike1", "MESlike2"]].mean(axis=1)
    m["AC"] = m["AClike"]
    m["OPC"] = m["OPClike"]
    m["NPC"] = m[["NPClike1", "NPClike2"]].mean(axis=1)

    # 象限（x/y 以 0 为界）
    m["qx"] = np.where(m["X"] >= 0, "x+", "x-")
    m["qy"] = np.where(m["Y"] >= 0, "y+", "y-")
    m["quadrant"] = m["qx"] + m["qy"]

    # 象限方向验证：每个象限的 4 个状态分数均值
    qstats = {}
    for q, sub in m.groupby("quadrant"):
        qstats[q] = {
            "n": int(len(sub)),
            "mean_MES": round(float(sub["MES"].mean()), 3),
            "mean_AC": round(float(sub["AC"].mean()), 3),
            "mean_OPC": round(float(sub["OPC"].mean()), 3),
            "mean_NPC": round(float(sub["NPC"].mean()), 3),
        }
    # 每个状态得分最高的象限
    best = {s: max(qstats, key=lambda q: qstats[q]["mean_" + s]) for s in ["MES", "AC", "OPC", "NPC"]}
    # 固定映射（预期）：AC=bottom-left(x-,y-), MES=bottom-right(x+,y-), OPC=top-left(x-,y+), NPC=top-right(x+,y+)
    expected = {"AC": "x-y-", "MES": "x+y-", "OPC": "x-y+", "NPC": "x+y+"}
    orientation_ok = best == expected
    # 依据得分动态分配：每个状态给其得分最高的象限（若冲突则用 expected 并标记）
    if len(set(best.values())) == 4:
        q2state = {q: s for s, q in best.items()}
    else:
        q2state = {q: s for s, q in expected.items()}

    m["state_hierarchy"] = m["quadrant"].map(q2state)
    state_counts = m["state_hierarchy"].value_counts().to_dict()

    # 写 hierarchy 表
    out_cols = ["NAME", "Sample", "GBMType", "CellAssignment", "X", "Y", "state_hierarchy", "MES", "AC", "OPC", "NPC"]
    hier_out = m[out_cols].copy()
    hier_out["name_key"] = m["key"].values
    hier_out.to_csv(os.path.join(TAB, "scp393_hierarchy_states.csv"), index=False, encoding="utf-8-sig")

    # 组装 v2：Smart-seq2 malignant 用 hierarchy；非恶性用 CellAssignment；10X 用现成 TPM-derived
    final = pd.read_csv(F_FINAL)
    # Smart-seq2 部分（来自 metadata 的 7,930）
    s2 = meta.copy()
    s2_states = m.set_index("key")["state_hierarchy"]
    s2["state"] = np.where(s2["CellAssignment"] == "Malignant",
                           s2["key"].map(s2_states),
                           s2["CellAssignment"])
    s2["state_source"] = np.where(s2["CellAssignment"] == "Malignant",
                                  "SCP393 hierarchy quadrant (derived from official 2D coordinates)", "SCP393 CellAssignment (non-malignant)")
    s2_out = s2[["NAME", "state", "state_source"]].rename(columns={"NAME": "cell_id"})
    s2_out["dataset"] = "Smartseq2"
    # 未匹配到 hierarchy 的恶性细胞（理论应为 0）
    n_unassigned = int(((s2["CellAssignment"] == "Malignant") & (s2["state"].isna())).sum())
    if n_unassigned:
        s2_out = s2_out[s2_out["state"].notna()]

    # 10X 部分
    t = final[final["dataset"] == "10X"].copy()
    t_out = t[["cell_id", "state_final"]].rename(columns={"state_final": "state"})
    t_out["dataset"] = "10X"
    t_out["state_source"] = "copied from neftel_cell_states_final.csv (TPM-derived, Neftel 2019 Table S2 meta-module argmax)"

    v2 = pd.concat([s2_out, t_out], ignore_index=True)
    v2 = v2[["cell_id", "dataset", "state", "state_source"]]
    v2.to_csv(os.path.join(TAB, "neftel_cell_states_v2.csv"), index=False, encoding="utf-8-sig")

    # 与现有 author-argmax 标签比较（Smart-seq2 malignant）
    fs = final[final["dataset"] == "Smartseq2"][["cell_id", "state_author_argmax"]].copy()
    fs["key"] = fs["cell_id"].astype(str).str.lower().str.replace("bt85", "mgh85", regex=False)
    comp = m[["key", "state_hierarchy", "MES", "AC", "OPC", "NPC"]].merge(fs[["key", "state_author_argmax"]], on="key", how="inner")
    comp["state"] = comp["state_hierarchy"]
    agree = float((comp["state"] == comp["state_author_argmax"]).mean()) if len(comp) else None
    scored = comp.dropna(subset=["MES", "AC", "OPC", "NPC"])
    agree_scored = float((scored["state"] == scored["state_author_argmax"]).mean()) if len(scored) else None
    conf = pd.crosstab(comp["state"], comp["state_author_argmax"]).to_dict() if len(comp) else {}
    conf_scored = pd.crosstab(scored["state"], scored["state_author_argmax"]).to_dict() if len(scored) else {}
    missing = comp[comp[["MES", "AC", "OPC", "NPC"]].isna().any(axis=1)]

    summary = {
        "files": {
            "hierarchy": {"rows": int(len(hier)), "unique": int(hier.key.nunique())},
            "metadata": {"rows": int(len(meta)), "unique": int(meta.key.nunique())},
            "tsne": {"rows": int(len(tsne)), "unique": int(tsne.key.nunique())},
            "meta_modules": {"shape": list(mods.shape), "modules": list(mods.columns)},
        },
        "name_alignment": {
            "normalization": "lowercase + BT85→MGH85",
            "hierarchy_in_metadata": int(len(h_keys & m_keys)),
            "hierarchy_not_in_metadata": int(len(h_keys - m_keys)),
            "metadata_vs_tsne_equal": bool(m_keys == t_keys),
        },
        "hierarchy": {
            "n_malignant": int(len(m)),
            "cellassignment": m["CellAssignment"].value_counts().to_dict(),
            "quadrant_stats": qstats,
            "best_quadrant_per_state": best,
            "expected_quadrants": expected,
            "orientation_confirmed": bool(orientation_ok),
            "quadrant_to_state": q2state,
            "state_counts": {k: int(v) for k, v in state_counts.items()},
        },
        "v2": {
            "total_cells": int(len(v2)),
            "by_dataset": v2.groupby("dataset").size().to_dict(),
            "state_counts": v2["state"].value_counts().to_dict(),
            "unassigned_malignant": int(n_unassigned),
        },
        "agreement_with_author_argmax": {
            "orientation": "rows = hierarchy state; columns = author module-score argmax",
            "n": int(len(comp)),
            "agreement_all": None if agree is None else round(agree, 4),
            "n_scored": int(len(scored)),
            "agreement_scored": None if agree_scored is None else round(agree_scored, 4),
            "n_missing_module_scores": int(len(missing)),
            "missing_by_state": {str(k): int(v) for k, v in missing["state_hierarchy"].value_counts().items()},
            "confusion_hierarchy_rows_x_argmax_cols": conf,
            "confusion_scored_only": conf_scored,
        },
        "sources": {
            "hierarchy": str(F_HIER),
            "metadata": str(F_META),
            "tsne": str(F_TSNE),
            "meta_modules": str(F_MODS),
        },
    }
    json.dump(summary, open(os.path.join(LOG, "scp393_states_processing.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False, indent=1)[:3000])
    print("written tables")


if __name__ == "__main__":
    main()
