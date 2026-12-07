# -*- coding: utf-8 -*-
"""M4 独立验证：pediatric HGG 图表/报告/文本。"""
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

d = pd.read_csv(os.path.join(TAB, "stage17_pediatric_dc_donors.csv"))
s = pd.read_csv(os.path.join(TAB, "stage17_pediatric_dc_summary.csv"))
fig, axes = plt.subplots(1, 2, figsize=(5.0, 2.5))
for ax, comp, lab in zip(axes, ["macrophage", "microglial cell"], ["vs macrophage", "vs microglia"]):
    sub = d[d.comparator == comp]
    ax.scatter(sub.null_median, sub.observed_delta, s=18, color="#0072B2")
    lim = max(abs(sub.observed_delta).max(), abs(sub.null_median).max()) * 1.2
    ax.plot([-lim, lim], [-lim, lim], color="gray", ls="--", lw=0.6)
    ax.axhline(0, color="gray", lw=0.5)
    ax.set_xlabel("matched-null median Δ (100 sets)")
    ax.set_ylabel("observed strict DC Δ")
    ax.set_title("%s (n=13 donors)" % lab, fontsize=7)
    ax.spines[["top", "right"]].set_visible(False)
for ax, lab in zip(axes, "ab"):
    ax.text(0.02, 1.03, lab, transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")
fig.text(0.5, 0.01, '11/13 donors positive; 9/13 matched-null p<0.05; p floor 0.0099', ha='center', fontsize=5.5, color='gray')
fig.tight_layout()
fig.savefig(os.path.join(FIG, "FigureS8_pediatric_dc.png"), dpi=300, bbox_inches='tight')
fig.savefig(os.path.join(FIG, "FigureS8_pediatric_dc.pdf"))
plt.close(fig)

lines = ["# M4 独立数据集验证：pediatric HGG 髓系 atlas", "",
         "- 日期：2026-12-07", "- 目的：在独立数据集/独立注释体系中验证 strict DC signature 的敏感性。",
         "- 数据：`pediatric_hgg_myeloid.h5ad`（24,551 cells；DC 391/15 donors；macrophage 12,842；microglia 10,358）。",
         "- 方法：同一 rank 评分；strict signature = ZBTB46/FLT3/IRF8/BATF3/XCR1/THBD/CD1E/IRF4；100 套表达匹配 null；供体级 DC≥3、对照≥10。", "",
         "## 结果", "", "| comparator | n donors | median observed Δ | 正/负 | 高于 null (p<0.05) |", "|---|---:|---:|---|---:|"]
for _, r in s.iterrows():
    lines.append("| %s | %d | %.4f | %d/%d | %d/%d |" % (r.comparator, r.n_donors, r.median_observed_delta, r.n_positive, r.n_donors, r.n_null_above, r.n_donors))
lines += ["", "## 解释", "",
          "- 独立数据集中 strict signature 仍为正向：macrophage 0.039（11/13 正，9/13 p<.05）、microglia 0.039（11/13 正，9/13 p<.05）；",
          "- 效应量小于 adult atlas（0.072–0.094），与核 RNA/平台/DC 稀少一致，但方向一致；",
          "- 这提供了**跨数据集、跨注释体系**的 pipeline sensitivity 证据，支持 M4 从 partial 升级为 resolved（pipeline sensitivity），同时保留 annotation provenance 的 caveat。", "",
          "## 文件", "- 表：`stage17_pediatric_dc_donors.csv`、`stage17_pediatric_dc_summary.csv`", "- 图：`FigureS8_pediatric_dc.png/pdf`", "- 日志：`stage17_pediatric_dc.json`", "- 脚本：`03_scripts/03_singlecell/stage17_pediatric_dc_validation.py`"]
io.open(os.path.join(DOC, "stage17_pediatric_dc.md"), "w", encoding="utf-8").write("\n".join(lines))

# Results sentence
p = os.path.join(DOC, "manuscript_results_draft.md")
t = io.open(p, encoding="utf-8").read()
needle = "These controls support direction specificity and partially held-out sensitivity, but CLEC10A remains part of the project's DC rule and the atlas annotation marker source is undocumented, so full independence was not established."
add = (" In an independent pediatric high-grade glioma myeloid atlas (24,551 cells; 391 DCs from 15 donors), the same strict signature was again higher in DCs than in macrophages and microglia (median Δ 0.039 for both; 11/13 donors positive; 9/13 exceeded 100 expression-matched random sets, p<0.05), providing cross-dataset, cross-annotation replication of DC-signature sensitivity, although the effect was smaller than in the adult atlas.")
if 'independent pediatric high-grade glioma' not in t:
    t = t.replace(needle, needle + add, 1)
if 'Supplementary Figure S8' not in t:
    t += ('\n\n## Supplementary Figure S8 | Independent pediatric HGG validation\n\n'
          'Observed donor-level DC-minus-comparator differences for the strict DC signature (ZBTB46, FLT3, IRF8, BATF3, XCR1, THBD, CD1E, IRF4) versus 100 expression-matched random gene sets in an independent pediatric HGG myeloid atlas (24,551 cells; 391 DCs/15 donors; 13 donors with DC>=3 and comparator>=10 cells). The signature remains positive in 11/13 donors for both comparators.\n')
io.open(p, "w", encoding="utf-8").write(t)

p = os.path.join(DOC, "manuscript_intro_methods_discussion.md")
t = io.open(p, encoding="utf-8").read()
old = "A stricter signature that additionally removed CLEC10A (ZBTB46, FLT3, IRF8, BATF3, XCR1, THBD, CD1E, IRF4) also showed higher scores in DCs (median Δ 0.072–0.094; 6–7/8 donors positive), supporting sensitivity beyond the project's DC rule; however, the atlas annotation marker source is not documented, so full independence cannot be proven."
new = ("A stricter signature that additionally removed CLEC10A (ZBTB46, FLT3, IRF8, BATF3, XCR1, THBD, CD1E, IRF4) also showed higher scores in DCs (median Δ 0.072–0.094; 6–7/8 donors positive), supporting sensitivity beyond the project's DC rule. "
       "The same strict signature was then tested in an independent pediatric HGG myeloid atlas (24,551 cells; 391 DCs/15 donors) and remained higher in DCs than in macrophages or microglia (median Δ 0.039; 11/13 donors positive; 9/13 exceeded 100 expression-matched random sets, p<0.05), providing cross-dataset replication of DC-signature sensitivity. "
       "The atlas annotation marker source remains undocumented, so marker-level independence is not formally proven, but the independent-dataset replication substantially addresses the positive-control concern (M4).")
if old in t:
    t = t.replace(old, new, 1)
if '### Independent pediatric HGG validation' not in t:
    marker = '### Statistical units and inference'
    block = ("### Independent pediatric HGG validation\n\nThe strict DC signature (ZBTB46, FLT3, IRF8, BATF3, XCR1, THBD, CD1E, IRF4) was scored in an independent pediatric HGG myeloid atlas (24,551 cells; 391 DCs/15 donors) with the same rank procedure and 100 expression-matched random gene sets. "
             "Donor-level comparisons required at least three DCs and ten comparator cells; empirical p=(#null>=observed+1)/101.\n\n")
    t = t.replace(marker, block + marker, 1)
io.open(p, "w", encoding="utf-8").write(t)
print("done")
