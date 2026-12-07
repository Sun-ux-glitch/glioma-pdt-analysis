# -*- coding: utf-8 -*-
"""Stage 4 图与汇总表（T4d）。"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
FIG = os.path.join(BASE, "04_results", "figures")
LOG = os.path.join(BASE, "04_results", "logs")
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9})
order = ["MES", "AC", "OPC", "NPC"]

# ---- Figure 1: GSE131928 state scores (sample-level) ----
s = pd.read_csv(os.path.join(TAB, "stage4_gse131928_state_scores.csv"))
states = ["MES", "AC", "OPC", "NPC"]
fig, axes = plt.subplots(1, 2, figsize=(9.8, 4.2), sharey=True)
for ax, ds in zip(axes, ["Smartseq2", "10X"]):
    sub = s[(s.dataset == ds) & (s.state.isin(states))]
    grp = sub.groupby(["sample", "state"])["M_rel_rank"].agg(["mean", "count"]).reset_index()
    grp = grp[grp["count"] >= 5]
    for i, st in enumerate(states):
        vals = grp.loc[grp.state == st, "mean"].values
        x = np.full(len(vals), i) + np.random.RandomState(0).uniform(-0.12, 0.12, len(vals))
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

# ---- Figure 2: atlas DC vs myeloid (donor deltas) ----
a = pd.read_csv(os.path.join(TAB, "stage4_atlas_dc_scores.csv"))
print(a.columns.tolist())
# 长表 -> 每供体 DC 与其他髓系均值差
comp = ["macrophage", "microglial cell", "cycling myeloid cell"]
piv = a.pivot_table(index="donor_id", columns="cell_type", values="mean_M_rel", aggfunc="mean")
deltas = {}
for c in comp:
    if "dendritic cell" in piv.columns and c in piv.columns:
        deltas[c] = (piv["dendritic cell"] - piv[c]).dropna()
fig, ax = plt.subplots(figsize=(5.6, 3.8))
for i, (c, d) in enumerate(deltas.items()):
    x = np.full(len(d), i) + np.random.RandomState(0).uniform(-0.08, 0.08, len(d))
    ax.scatter(x, d.values, s=26, alpha=0.85, color="#d62728")
    ax.hlines(d.median(), i - 0.22, i + 0.22, color="black", lw=2)
ax.axhline(0, color="gray", ls="--", lw=0.8)
ax.set_xticks(range(len(deltas)))
ax.set_xticklabels([c.replace(" cell", "") for c in deltas], rotation=15)
ax.set_ylabel("DC − comparator (M_rel score, donor level)")
ax.set_title("Adult atlas: DC M_rel is not enriched")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "stage4_atlas_dc_delta.png"), dpi=160)
plt.close(fig)

# ---- Figure 3: GSE197543 region pairs ----
j = json.load(open(os.path.join(LOG, "stage4_gse197543_myeloid_summary.json"), encoding="utf-8"))
pairs = j["comparisons"]["M_rel"]
fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.8))
for ax, key, title in [(axes[0], "center_vs_periphery", "GSE197543 myeloid: center vs periphery"),
                       (axes[1], "tumor_vs_PBMC", "GSE197543 myeloid: tumor vs PBMC")]:
    rec = pairs.get(key, {})
    pr = rec.get("pairs", {})
    for i, (pid, v) in enumerate(pr.items()):
        ax.plot([0, 1], [v[0], v[1]], marker="o", color="#1f77b4", alpha=0.8)
        ax.annotate(pid.replace("GBM_", ""), (1.02, v[1]), fontsize=6)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["center" if key == "center_vs_periphery" else "tumor", "periphery" if key == "center_vs_periphery" else "PBMC"])
    ax.set_title(title)
    ax.set_ylabel("M_rel z-score (myeloid pseudobulk)")
    ax.axhline(0, color="gray", ls="--", lw=0.7)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "stage4_gse197543_region_pairs.png"), dpi=160)
plt.close(fig)

# ---- 汇总表 ----
summ = []
for ds in ["Smartseq2", "10X"]:
    sub = s[s.dataset == ds]
    for st in order:
        summ.append({"dataset": ds, "state": st, "n_cells": int((sub.state == st).sum()),
                     "median_M_rel_rank": round(float(sub.loc[sub.state == st, "M_rel_rank"].median()), 4)})
pd.DataFrame(summ).to_csv(os.path.join(TAB, "stage4_summary_state_scores.csv"), index=False, encoding="utf-8-sig")
print("figures + summary written")
