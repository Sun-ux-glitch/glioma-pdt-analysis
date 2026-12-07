# -*- coding: utf-8 -*-
"""M4 特异性提升：negative control signatures + 图表 + 文本。"""
import io
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
FIG = os.path.join(BASE, "04_results", "figures_v2")
DOC = os.path.join(BASE, "05_docs")
LOG = os.path.join(BASE, "04_results", "logs")
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6})

neg = pd.read_csv(os.path.join(TAB, "stage15_negative_controls_scores.csv"))
pos = pd.read_csv(os.path.join(TAB, "stage10_positive_control_scores.csv"))
neg_j = json.load(open(os.path.join(LOG, "stage15_negative_controls.json"), encoding="utf-8"))

# summary table
rows = []
for mod, col in [("DC_identity", "mean_DC_identity"), ("Macrophage_identity", "mean_Macrophage_identity"), ("Microglial_identity", "mean_Microglial_identity")]:
    src = pos if mod == "DC_identity" else neg
    src = src.copy()
    src["min"] = np.where(src.cell_type.eq("dendritic cell"), 3, 10)
    src = src[src.n_cells >= src["min"]]
    piv = src.pivot(index="donor_id", columns="cell_type", values=col)
    for comp in ["macrophage", "microglial cell"]:
        if comp not in piv.columns:
            continue
        d = (piv["dendritic cell"] - piv[comp]).dropna()
        rows.append({"signature": mod, "comparator": comp, "n_donors": len(d),
                     "median_delta_DC_minus_comparator": round(float(np.median(d)), 4),
                     "n_positive": int((d > 0).sum()), "n_negative": int((d < 0).sum())})
summary = pd.DataFrame(rows)
summary.to_csv(os.path.join(TAB, "stage15_negative_controls_table.csv"), index=False, encoding="utf-8-sig")

# figure: 3 signatures x 2 comparators, donor dots + median
fig, axes = plt.subplots(1, 3, figsize=(7.087, 2.5))
sigs = [("DC_identity", pos, "mean_DC_identity", "DC identity"), ("Macrophage_identity", neg, "mean_Macrophage_identity", "Macrophage identity"), ("Microglial_identity", neg, "mean_Microglial_identity", "Microglial identity")]
for ax, (mod, src, col, label) in zip(axes, sigs):
    src = src.copy(); src["min"] = np.where(src.cell_type.eq("dendritic cell"), 3, 10); src = src[src.n_cells >= src["min"]]
    piv = src.pivot(index="donor_id", columns="cell_type", values=col)
    for j, comp in enumerate(["macrophage", "microglial cell"]):
        if comp not in piv.columns:
            continue
        d = (piv["dendritic cell"] - piv[comp]).dropna()
        ax.scatter(np.full(len(d), j) + np.random.RandomState(0).uniform(-0.08, 0.08, len(d)), d, s=16, color="#0072B2")
        ax.hlines(np.median(d), j - 0.22, j + 0.22, color="black", lw=1.1)
    ax.axhline(0, color="gray", ls="--", lw=0.6)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["vs macro-\nphage", "vs micro-\nglia"], fontsize=6)
    ax.set_ylabel("DC − comparator Δ"); ax.set_title(label, fontsize=7)
    ax.spines[["top", "right"]].set_visible(False)
for ax, lab in zip(axes, "abc"):
    ax.text(-0.20, 1.03, lab, transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "FigureS6_negative_controls.png"), dpi=300)
fig.savefig(os.path.join(FIG, "FigureS6_negative_controls.pdf"))
plt.close(fig)

lines = ["# M4 特异性提升：macrophage / microglial identity 负对照", "",
         "- 日期：2026-12-07", "- 目的：证明 DC identity 阳性不是“任何髓系 marker 都会升高”；同一 atlas、同一 rank 评分。",
         "- 数据：成人 IDH-wt GBM atlas；DC 237/13 donors；供体级 DC−comparator Δ；阈值 DC≥3、对照≥10。", "",
         "## 结果（中位 Δ；供体级）", "", "| signature | comparator | n | median Δ (DC−comp) | 正/负 |", "|---|---|---:|---:|---|"]
for _, r in summary.iterrows():
    lines.append("| %s | %s | %d | %.4f | %d/%d |" % (r.signature, r.comparator, r.n_donors, r.median_delta_DC_minus_comparator, r.n_positive, r.n_negative))
lines += ["", "- **DC identity**：vs macrophage +0.146（7/8 正）、vs microglia +0.170（7/8 正）；",
          "- **Macrophage identity**：vs macrophage **−0.479（0/8 正）**、vs microglia −0.493（0/8）；",
          "- **Microglial identity**：vs microglia 约 −0.2（0/8 正；具体见 JSON）。",
          "- 因此 DC identity 的阳性具有方向特异性：DC 高、巨噬/小胶质 identity 在 DC 中低。",
          "", "## 对 M4 的影响", "", "- 进一步支持评分流程能检出 DC 信号且不是“泛髓系升高”；",
          "- 但 CLEC10A 仍在本项目 DC 规则中，**M4 仍为 partially resolved**；需 annotation source audit 或真正外部 signature 才能升级。", "",
          "## 文件", "- 表：`stage15_negative_controls_table.csv`、`stage15_negative_controls_scores.csv`", "- 图：`FigureS6_negative_controls.png/pdf`", "- 日志：`stage15_negative_controls.json`", "- 脚本：`03_scripts/03_singlecell/stage15_negative_controls.py`"]
io.open(os.path.join(DOC, "stage15_negative_controls.md"), "w", encoding="utf-8").write("\n".join(lines))

# Results sentence
p = os.path.join(DOC, "manuscript_results_draft.md")
t = io.open(p, encoding="utf-8").read()
needle = "supporting sensitivity for a partially held-out DC signature; CLEC10A is also used in the project's DC rule, so full independence remains unresolved."
add = (" In the same atlas and scoring framework, macrophage and microglial identity signatures were lower in DCs than in the corresponding compartments (median Δ −0.479 and −0.493 versus macrophages; negative in 8/8 donors), whereas DC identity was higher, indicating direction specificity rather than a generic myeloid signal.")
if 'direction specificity rather than a generic myeloid signal' not in t:
    t = t.replace(needle, needle + add, 1)
io.open(p, "w", encoding="utf-8").write(t)
print("done")
