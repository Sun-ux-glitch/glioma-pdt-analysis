# -*- coding: utf-8 -*-
"""为 GSE131928 细胞推导 Neftel 四状态标签（基于 Table S2 meta-module gene lists）。

方法：对每个细胞计算 8 个 meta-module（MES1/MES2/AC/OPC/NPC1/NPC2/G1S/G2M）的
平均表达（log2 TPM，矩阵已给），在每个数据集内 z-score；状态 = argmax(MES, AC, OPC, NPC)，
其中 MES = mean(zMES1, zMES2)、NPC = mean(zNPC1, zNPC2)。
说明：这是“推导标签”，不是 Neftel 原始 per-cell 标签（原始标签仅在 SCP393 提供）。
输出：
  01_data/downloads/neftel_cell_states_derived.csv
  04_results/logs/neftel_states_derived_summary.json
"""
import gzip
import json
import os

import numpy as np
import pandas as pd

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
LOG = os.path.join(BASE, "04_results", "logs")
S2 = os.path.join(BASE, "01_data", "downloads", "neftel_suppl", "NIHMS1532254-supplement-9.xlsx")
FILES = [
    ("Smartseq2", os.path.join(BASE, "01_data", "downloads", "GSM3828672_Smartseq2_GBM_IDHwt_processed_TPM.tsv.gz")),
    ("10X", os.path.join(BASE, "01_data", "downloads", "GSM3828673_10X_GBM_IDHwt_processed_TPM.tsv.gz")),
]


def load_modules():
    df = pd.read_excel(S2, header=None)
    hdr = 4
    names = [str(x) for x in df.iloc[hdr].tolist()]
    mods = {}
    for j, name in enumerate(names):
        if name == "nan":
            continue
        genes = [str(x).strip().upper() for x in df.iloc[hdr + 1:, j].tolist() if str(x).strip() not in ("", "nan")]
        mods[name] = set(genes)
    return mods


def score_file(path, dataset, mods):
    gene2mods = {}
    for name, genes in mods.items():
        for g in genes:
            gene2mods.setdefault(g, []).append(name)
    with gzip.open(path, "rt", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        cells = header[1:]
        n = len(cells)
        sums = {name: np.zeros(n) for name in mods}
        found = {name: 0 for name in mods}
        total = 0
        for line in fh:
            tab = line.find("\t")
            gene = line[:tab].strip().upper()
            total += 1
            hits = gene2mods.get(gene)
            if not hits:
                continue
            vec = np.fromstring(line[tab + 1:], sep="\t")
            if len(vec) != n:
                continue
            for name in hits:
                sums[name] += vec
                found[name] += 1
    counts = {k: int((v > 0).sum()) for k, v in []}
    scores = {}
    for name in mods:
        scores[name] = sums[name] / max(1, found[name]) if found[name] else np.zeros(n)
    print(dataset, "cells", n, "genes", total, "found", {k: found[k] for k in mods}, flush=True)
    return cells, scores, found, total


def zscore(v):
    sd = np.std(v)
    return (v - np.mean(v)) / sd if sd > 0 else np.zeros_like(v)


def main():
    mods = load_modules()
    all_rows = []
    summary = {"modules": {k: len(v) for k, v in mods.items()}, "datasets": {}}
    for dataset, path in FILES:
        cells, scores, found, total = score_file(path, dataset, mods)
        z = {k: zscore(v) for k, v in scores.items()}
        mes = (z["MES1"] + z["MES2"]) / 2
        npc = (z["NPC1"] + z["NPC2"]) / 2
        ac, opc = z["AC"], z["OPC"]
        mat = np.vstack([mes, ac, opc, npc]).T
        labels = np.array(["MES", "AC", "OPC", "NPC"])
        state = labels[np.argmax(mat, axis=1)]
        # 置信度：最大 z 与次大 z 的差
        srt = np.sort(mat, axis=1)
        margin = srt[:, -1] - srt[:, -2]
        df = pd.DataFrame({
            "cell_id": cells, "dataset": dataset,
            "sample": [c.split("-")[0] if dataset == "Smartseq2" else c.split("_")[0] for c in cells],
            "MES": mes.round(4), "AC": ac.round(4), "OPC": opc.round(4), "NPC": npc.round(4),
            "G1S": z["G1/S"].round(4), "G2M": z["G2/M"].round(4),
            "state": state, "margin": margin.round(4),
            "n_genes_found": [sum(found.values())] * len(cells),
        })
        all_rows.append(df)
        vc = pd.Series(state).value_counts().to_dict()
        summary["datasets"][dataset] = {
            "n_cells": int(len(cells)),
            "genes_in_file": int(total),
            "module_genes_found": found,
            "state_counts": {k: int(v) for k, v in vc.items()},
            "state_pct": {k: round(100 * v / len(cells), 1) for k, v in vc.items()},
            "median_margin": float(np.median(margin)),
        }
        print(dataset, "state counts", vc, flush=True)
    out = pd.concat(all_rows, ignore_index=True)
    out.to_csv(os.path.join(BASE, "01_data", "downloads", "neftel_cell_states_derived.csv"),
               index=False, encoding="utf-8-sig")
    summary["total_cells"] = int(len(out))
    summary["overall_state_pct"] = {k: round(100 * v / len(out), 1) for k, v in out["state"].value_counts().items()}
    summary["source"] = {
        "gene_lists": "Neftel et al. 2019 Table S2 (PMC6703186, NIHMS1532254-supplement-9.xlsx)",
        "expression": "GSE131928 processed TPM (GSM3828672 Smart-seq2, GSM3828673 10X)",
        "note": "derived labels by meta-module z-score argmax; NOT original per-cell Neftel labels",
    }
    json.dump(summary, open(os.path.join(LOG, "neftel_states_derived_summary.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False, indent=1)[:2000])


if __name__ == "__main__":
    main()
