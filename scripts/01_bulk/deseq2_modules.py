# -*- coding: utf-8 -*-
"""Stage 2 差异分析（PyDESeq2）——仅保留 DE 流程。

注意：模块构建已移至 `build_modules_v2.py`（唯一权威脚本）。
本脚本只运行差异分析并输出 DEG 表与火山图，不再写 module_*.csv，
避免旧规则覆盖阶段 2 的正式模块文件。

输出：deseq2_full_{PS_vs_MTX,PS_vs_DC,MTX_vs_DC}.csv、gse218081_volcano_*.png、stage2_deseq2_summary.json
"""
import gzip
import json
import os
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

DATA = r"E:\glioma_pdt_public_data\GSE218081\GSE218081_gene_count_matrix.txt.gz"
BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
LOG = os.path.join(BASE, "04_results", "logs")
FIG = os.path.join(BASE, "04_results", "figures")

MIN_TOTAL = 10
MIN_SAMPLES = 4


def load():
    with gzip.open(DATA, "rt") as fh:
        df = pd.read_csv(fh, sep="\t", index_col=0)
    design = []
    for col in df.columns:
        if col.endswith("_PS"):
            grp = "PS"
        elif col.endswith("_MTX"):
            grp = "MTX"
        else:
            grp = "DC"
        design.append({"sample": col, "condition": grp, "replicate": col})
    meta = pd.DataFrame(design).set_index("sample")
    return df, meta


def run_deseq(counts, meta):
    c = counts[list(meta.index)].T
    keep = (c.sum(axis=0) >= MIN_TOTAL) & ((c > 0).sum(axis=0) >= MIN_SAMPLES)
    c = c.loc[:, keep]
    dds = DeseqDataSet(counts=c.astype(int), metadata=meta, design="~condition", refit_cooks=True)
    dds.deseq2()
    res = {}
    for name, a, b in [("PS_vs_MTX", "PS", "MTX"), ("PS_vs_DC", "PS", "DC"), ("MTX_vs_DC", "MTX", "DC")]:
        ds = DeseqStats(dds, contrast=["condition", a, b])
        ds.summary()
        r = ds.results_df.copy()
        r.index.name = "gene"
        r = r.sort_values("padj", na_position="last")
        r.to_csv(os.path.join(TAB, "deseq2_full_%s.csv" % name))
        res[name] = r
    return res, int(c.shape[1])


def volcano(res, contrast, path):
    r = res[contrast].dropna(subset=["padj"])
    x = r["log2FoldChange"].values
    y = -np.log10(r["padj"].clip(lower=1e-300))
    fig, ax = plt.subplots(figsize=(5.2, 4.4))
    ax.scatter(x, y, s=4, c=np.where(r["padj"] < 0.05, "#d62728", "#bbbbbb"), alpha=0.6, linewidths=0)
    top = r[(r["padj"] < 0.01) & (r["log2FoldChange"].abs() > 2)].head(12)
    for g, row in top.iterrows():
        ax.annotate(str(g), (row["log2FoldChange"], -np.log10(max(row["padj"], 1e-300))), fontsize=6)
    ax.set_xlabel("log2 fold change")
    ax.set_ylabel("-log10 adjusted p")
    ax.set_title(contrast.replace("_", " "))
    ax.axhline(-np.log10(0.05), color="gray", ls="--", lw=0.7)
    ax.axvline(0, color="gray", lw=0.5)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    for d in (TAB, LOG, FIG):
        os.makedirs(d, exist_ok=True)
    counts, meta = load()
    res, n_tested = run_deseq(counts, meta)
    summary = {"n_genes_tested": n_tested, "contrasts": {}}
    for name, r in res.items():
        sig = r[r["padj"] < 0.05]
        summary["contrasts"][name] = {
            "n_padj_lt_0.05": int(len(sig)),
            "n_padj_lt_0.1": int((r["padj"] < 0.1).sum()),
            "n_up_q0.05": int(((r["padj"] < 0.05) & (r["log2FoldChange"] > 0)).sum()),
            "n_down_q0.05": int(((r["padj"] < 0.05) & (r["log2FoldChange"] < 0)).sum()),
        }
        volcano(res, name, os.path.join(FIG, "gse218081_volcano_%s.png" % name))
    summary["note"] = "模块构建见 03_scripts/01_bulk/build_modules_v2.py（本脚本不写模块文件）"
    json.dump(summary, open(os.path.join(LOG, "stage2_deseq2_summary.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
