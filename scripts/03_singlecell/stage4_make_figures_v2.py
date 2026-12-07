# -*- coding: utf-8 -*-
"""Stage 4 图 1（v2，审查后）：样本级点图替代细胞级箱线图。"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
FIG = os.path.join(BASE, "04_results", "figures")
plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9})

s = pd.read_csv(os.path.join(TAB, "stage4_gse131928_state_scores.csv"))
states = ["MES", "AC", "OPC", "NPC"]
rng = np.random.RandomState(0)

fig, axes = plt.subplots(1, 2, figsize=(9.8, 4.2), sharey=True)
for ax, ds in zip(axes, ["Smartseq2", "10X"]):
    sub = s[(s.dataset == ds) & (s.state.isin(states))]
    grp = sub.groupby(["sample", "state"])["M_rel_rank"].agg(["mean", "count"]).reset_index()
    grp = grp[grp["count"] >= 5]
    for i, st in enumerate(states):
        vals = grp.loc[grp.state == st, "mean"].values
        x = np.full(len(vals), i) + rng.uniform(-0.12, 0.12, len(vals))
        ax.scatter(x, vals, s=26, alpha=0.85, color="#1f77b4", edgecolor="white", linewidth=0.4)
        if len(vals):
            ax.hlines(np.median(vals), i - 0.24, i + 0.24, color="black", lw=1.8)
        ax.text(i, 0.995, "n=%d" % len(vals), ha="center", va="top", fontsize=7, color="gray")
    ax.set_xticks(range(len(states)))
    ax.set_xticklabels(states)
    ax.set_title("GSE131928 %s — sample-level M_rel (mean-rank)" % ds)
    ax.set_ylabel("M_rel score (per sample × state mean)")
    ax.set_ylim(0.78, 1.01)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "stage4_gse131928_state_scores.png"), dpi=160)
plt.close(fig)
print("figure 1 v2 written")
