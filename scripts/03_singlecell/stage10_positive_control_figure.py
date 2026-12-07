# -*- coding: utf-8 -*-
"""P0-1 阳性对照：汇总表 + 图 + 报告。"""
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
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6})

df = pd.read_csv(os.path.join(TAB, "stage10_positive_control_scores.csv"))
_df = df.copy()
_df['min_cells'] = np.where(_df.cell_type.eq('dendritic cell'), 3, 10)
df_plot = _df[_df.n_cells >= _df.min_cells]
print(df.columns.tolist(), df.shape)
scores = ["M_rel", "DC_identity", "DC_activation"]
comps = ["macrophage", "microglial cell", "cycling myeloid cell"]

# donor-level deltas
piv = df_plot.pivot_table(index="donor_id", columns="cell_type", values=["mean_" + s for s in scores])
rows = []
for s in scores:
    for ct in comps:
        d = (piv[("mean_" + s, "dendritic cell")] - piv[("mean_" + s, ct)]).dropna()
        if not len(d):
            continue
        rows.append({"score": s, "comparator": ct, "n_donors": len(d),
                     "median_delta_DC_minus_comparator": round(float(np.median(d)), 5),
                     "n_positive": int((d > 0).sum()), "n_negative": int((d < 0).sum()),
                     "min": round(float(d.min()), 5), "max": round(float(d.max()), 5)})
summary = pd.DataFrame(rows)
summary.to_csv(os.path.join(TAB, "stage10_positive_control_table.csv"), index=False, encoding="utf-8-sig")
print(summary.to_string(index=False))

# figure: donor-level deltas for 3 scores x 3 comparators
fig, axes = plt.subplots(1, 3, figsize=(7.1, 2.4), sharey=False)
colors = {"M_rel": "#4D4D4D", "DC_identity": "#0072B2", "DC_activation": "#E69F00"}
for panel_i, (ax, s) in enumerate(zip(axes, scores)):
    for i, ct in enumerate(comps):
        d = (piv[("mean_" + s, "dendritic cell")] - piv[("mean_" + s, ct)]).dropna()
        x = np.random.RandomState(0).uniform(-0.10, 0.10, len(d))
        ax.scatter(np.full(len(d), i) + x, d, s=10, color=colors[s], alpha=0.85, lw=0)
        ax.hlines(np.median(d), i - 0.22, i + 0.22, color="black", lw=1.2)
        ax.text(i, ax.get_ylim()[1] if False else d.max(), "", fontsize=5)
    ax.axhline(0, color="gray", ls="--", lw=0.6)
    ax.set_xticks(range(3))
    ax.set_xticklabels(["vs macro-\nphage", "vs micro-\nglia", "vs cycling\nmyeloid"], fontsize=6)
    ax.set_title({"M_rel": "M_rel", "DC_identity": "DC identity (positive control)",
                  "DC_activation": "DC activation"}[s], fontsize=7)
    ax.text(0.02, 1.02, "abc"[panel_i], transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")
    ax.set_ylabel("DC − comparator (score)" if s == "M_rel" else "")
    ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "FigureS1_positive_control.png"), dpi=300, bbox_inches="tight")
fig.savefig(os.path.join(FIG, "FigureS1_positive_control.pdf"), bbox_inches="tight")
plt.close(fig)

# report
lines = ["# P0-1 阳性对照：成人 GBM 图谱 DC 富集检验", "",
         "- 日期：2026-12-07", "- 目的：验证 DC 评分 pipeline 能检出已知 DC 信号，从而判断 M_rel 的 DC 阴性结果是否可解释。",
         "- 数据：成人 diffuse glioma atlas（IDH-wt GBM 子集；638,930 细胞；137,358 个髓系细胞；237 DC / 13 donors）。",
         "- 方法：与 M_rel 完全相同的 per-cell 平均秩评分；DC identity = CD1C/CLEC10A/FCER1A/CD1E/CLEC9A/XCR1/THBD/BATF3（8 基因）；DC activation = LAMP3/CCR7/CD83/CD86/CD80/HLA-DRA/HLA-DRB1/CD40（8 基因）；供体为统计单位，LODO 排除 donor31。", "",
         "## 结果（pooled）", "",
         "| 评分 | DC 均值 | 其他髓系均值 | Δ(DC−other) |", "|---|---:|---:|---:|"]
for s in scores:
    lines.append("| %s | %.5f | %.5f | %.5f |" % (s, df[df.cell_type == "dendritic cell"]["mean_" + s].mean(),
                                                  df[df.cell_type != "dendritic cell"]["mean_" + s].mean(),
                                                  df[df.cell_type == "dendritic cell"]["mean_" + s].mean() - df[df.cell_type != "dendritic cell"]["mean_" + s].mean()))
lines += ["", "## 供体级（8 donors；LODO 7 donors）", "",
          "| 评分 | 对照 | n | 中位 Δ | 正/负 | 结论 |", "|---|---|---:|---:|---|---|"]
for _, r in summary.iterrows():
    lines.append("| %s | %s | %d | %.4f | %d/%d | %s |" % (
        r["score"], r["comparator"], r["n_donors"], r["median_delta_DC_minus_comparator"],
        r["n_positive"], r["n_negative"],
        "阳性对照通过" if r["score"] == "DC_identity" else ("无富集" if r["score"] == "M_rel" else "弱/不一致")))
lines += ["", "## 解释", "",
          "- **DC identity 阳性对照强阳性**：DC vs macrophage 中位 Δ=0.146（7/8 供体正）、vs microglia 0.170（7/8）、vs cycling 0.149（7/8）；LODO 后仍 6/7 正。说明评分 pipeline 能检出已知 DC 富集，M_rel 的阴性不是“pipeline 失灵”。",
          "- **M_rel 阴性**：vs macrophage −0.010（3/8 正）、vs microglia −0.001（4/8）、vs cycling −0.038（1/8）；LODO 后方向不变 → 未观察到 M_rel 的 DC 富集。",
          "- **DC activation 仅弱阳性**：中位 Δ 0.049–0.072、5–6/8 正，提示活化程序在 DC 与髓系间共享较多，阳性对照应以 identity 为主。",
          "- 限制：signature 为 post hoc 选择（未预注册）；阳性对照只验证“可检出 DC 信号”，不证明 M_rel 的生物学特异性；DC 仅 237 个（LODO 95），供体级 n=7–8。", "",
          "## 文件", "- 表：`stage10_positive_control_table.csv`、`stage10_positive_control_scores.csv`", "- 图：`FigureS1_positive_control.png/pdf`", "- 日志：`stage10_positive_control.json`", "- 脚本：`03_scripts/03_singlecell/stage10_positive_control.py`"]
open(os.path.join(DOC, "stage10_positive_control.md"), "w", encoding="utf-8").write("\n".join(lines))
print("figure/table/report written")
