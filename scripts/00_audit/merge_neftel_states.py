# -*- coding: utf-8 -*-
"""合并 SCP393 作者数值得分（7,930 Smart-seq2）与 TPM 推导标签（10X 16,201），
生成最终 Neftel 状态表：Smart-seq2 用作者分数 argmax，10X 用 TPM 推导。

输出：
  01_data/downloads/neftel_cell_states_final.csv
  04_results/logs/neftel_states_final_summary.json
"""
import json
import os

import numpy as np
import pandas as pd

BASE = r"E:\glioma_pdt_analysis"
DL = os.path.join(BASE, "01_data", "downloads")
LOG = os.path.join(BASE, "04_results", "logs")

annot = pd.read_csv(os.path.join(DL, "neftel_suppl", "scp393_public_annotations.csv"))
der = pd.read_csv(os.path.join(DL, "neftel_cell_states_derived.csv"))

# SCP 作者分数（7,930 Smart-seq2）
author_cols = ["MESlike1", "MESlike2", "AClike", "OPClike", "NPClike1", "NPClike2", "G1S", "G2M"]
annot = annot.rename(columns={"cell_id": "cell_id"})
der = der.merge(annot[["cell_id", "CellAssignment", "Sample", "GBMType", "CrossSection"] + author_cols],
                on="cell_id", how="left")

# 终态：Smart-seq2 用作者分数 argmax；10X 用 TPM 推导 state
mes = der[["MESlike1", "MESlike2"]].mean(axis=1, skipna=True)
npc = der[["NPClike1", "NPClike2"]].mean(axis=1, skipna=True)
mat = np.vstack([mes, der["AClike"], der["OPClike"], npc]).T
labels = np.array(["MES", "AC", "OPC", "NPC"])
arg = labels[np.argmax(mat, axis=1)]
der["state_author_argmax"] = np.where(der["dataset"] == "Smartseq2", arg, None)
der["state_final"] = der["state_author_argmax"].fillna(der["state"])
der["state_source"] = np.where(der["dataset"] == "Smartseq2", "SCP393 author numeric scores (argmax)", "TPM-derived meta-module scores")

out = os.path.join(DL, "neftel_cell_states_final.csv")
der.to_csv(out, index=False, encoding="utf-8-sig")

summary = {
    "total_cells": int(len(der)),
    "by_dataset": {},
    "state_final_counts": {k: int(v) for k, v in der["state_final"].value_counts().items()},
    "state_final_pct": {k: round(100 * v / len(der), 1) for k, v in der["state_final"].value_counts().items()},
    "agreement_author_vs_tpm_smartseq2": None,
    "sources": {
        "author_scores": "SCP393 public API /clusters/tSNE?annotation_type=numeric (MESlike1/2, AClike, OPClike, NPClike1/2, G1S, G2M)",
        "categorical_labels": "not publicly exposed by SCP; argmax of author scores used for Smart-seq2",
        "10X": "TPM-derived meta-module z-score argmax (Table S2 gene lists)",
    },
}
for ds, sub in der.groupby("dataset"):
    summary["by_dataset"][ds] = {
        "n_cells": int(len(sub)),
        "state_final": {k: int(v) for k, v in sub["state_final"].value_counts().items()},
        "source": sub["state_source"].iloc[0],
    }
ss = der[der.dataset == "Smartseq2"]
summary["agreement_author_vs_tpm_smartseq2"] = round(float((ss["state_author_argmax"] == ss["state"]).mean()), 3)
json.dump(summary, open(os.path.join(LOG, "neftel_states_final_summary.json"), "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)
print(json.dumps(summary, ensure_ascii=False, indent=1)[:1500])
print("written", out)
