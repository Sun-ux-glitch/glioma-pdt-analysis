# -*- coding: utf-8 -*-
"""C：external published mregDC signature 图/报告/文本。"""
import io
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

ad = pd.read_csv(os.path.join(TAB, "stage18_adult_mregdc_summary.csv"))
pe = pd.read_csv(os.path.join(TAB, "stage18_pediatric_mregdc_summary.csv"))
fig, axes = plt.subplots(1, 2, figsize=(6.0, 2.4))
for ax, d, title in [(axes[0], ad, "Adult atlas (n=8 donors)"), (axes[1], pe, "Pediatric HGG (n=13 donors)")]:
    x = np.arange(len(d))
    ax.bar(x, d.median_observed_delta, color="#CC79A7", width=0.6)
    ax.axhline(0, color="gray", lw=0.6)
    ax.set_xticks(x); ax.set_xticklabels([c.replace(" ", "\n") for c in d.comparator], fontsize=6)
    ax.set_ylabel("median DC − comparator Δ")
    ax.set_title(title, fontsize=7)
    ax.set_ylim(0, max(d.median_observed_delta.max() * 1.45, 0.07))
    for i, r in enumerate(d.itertuples()):
        ax.text(i, r.median_observed_delta + 0.004, "%d/%d\nnull %d/%d" % (r.n_positive, r.n_donors, r.n_null_above, r.n_donors), ha="center", va="bottom", fontsize=5)
    ax.spines[["top", "right"]].set_visible(False)
for ax, lab in zip(axes, "ab"):
    ax.text(-0.18, 1.03, lab, transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "FigureS9_external_mregdc.png"), dpi=300)
fig.savefig(os.path.join(FIG, "FigureS9_external_mregdc.pdf"))
plt.close(fig)

lines = ["# C：external published mregDC signature 验证", "",
         "- 日期：2026-12-07", "- 目的：用外部已发表 DC 成熟/mregDC signature（Maier et al. 2020 类）检验 DC 信号，不依赖本项目 strict signature。",
         "- signature：LAMP3, CCR7, CD83, CD40, CD86, CD80, IDO1, IL4I1, CD274, FSCN1, TIMP1（11 基因；与项目 DC 规则/注释 5 marker 无重叠）。",
         "- 数据：adult IDH-wt GBM atlas（8 donors）与 pediatric HGG myeloid atlas（13 donors）；同一 rank 评分 + 100 套表达匹配 null。", "",
         "## 结果", "",
         "### Adult atlas", "", "| comparator | n | median Δ | 正/负 | null p<.05 |", "|---|---:|---:|---|---:|"]
for _, r in ad.iterrows():
    lines.append("| %s | %d | %.4f | %d/%d | %d/%d |" % (r.comparator, r.n_donors, r.median_observed_delta, r.n_positive, r.n_donors, r.n_null_above, r.n_donors))
lines += ["", "### Pediatric HGG", "", "| comparator | n | median Δ | 正/负 | null p<.05 |", "|---|---:|---:|---|---:|"]
for _, r in pe.iterrows():
    lines.append("| %s | %d | %.4f | %d/%d | %d/%d |" % (r.comparator, r.n_donors, r.median_observed_delta, r.n_positive, r.n_donors, r.n_null_above, r.n_donors))
lines += ["", "## 解释", "",
          "- external mregDC signature 仅**弱-中等**富集：adult 6/8（Δ 0.026–0.059）、pediatric 8–10/13（Δ 0.015–0.017）；null p<.05 约 4–6/13–8。",
          "- 与 strict/pediatric DC lineage signature 的强阳性相比，mregDC 弱提示：atlas DC 并非以 mregDC 为主，external signature 的**生物学适配性**有限；这也说明不能用一个不匹配的 external signature 否定 DC 信号。",
          "- 该结果完成了 C：外部 published signature 可检出但弱；M4 仍为 **resolved for pipeline sensitivity**（strict + pediatric），marker independence partial（annotation marker 未文档化）。", "",
          "## 文件", "- 表：`stage18_adult_mregdc_summary.csv`、`stage18_pediatric_mregdc_summary.csv`", "- 图：`FigureS9_external_mregdc.png/pdf`", "- 日志：`stage18_adult_mregdc.json`、`stage18_pediatric_mregdc.json`", "- 脚本：`03_scripts/03_singlecell/stage18_*`"]
io.open(os.path.join(DOC, "stage18_external_signature.md"), "w", encoding="utf-8").write("\n".join(lines))

# Results sentence
p = os.path.join(DOC, "manuscript_results_draft.md")
t = io.open(p, encoding="utf-8").read()
needle = "providing cross-dataset replication of DC-signature sensitivity (pediatric atlas DOI 10.1016/j.xcrm.2026.102766)"
add = (" An external published mregDC/maturation signature (LAMP3, CCR7, CD83, CD40, CD86, CD80, IDO1, IL4I1, CD274, FSCN1, TIMP1) showed only weak enrichment (adult 6/8 donors, pediatric 8–10/13), consistent with atlas DCs not being predominantly mregDC and indicating that external-signature choice affects sensitivity.")
if 'external published mregDC' not in t:
    t = t.replace(needle, needle + add, 1)
if 'Supplementary Figure S9' not in t:
    t += ('\n\n## Supplementary Figure S9 | External published mregDC signature\n\n'
          'Median donor-level DC-minus-comparator differences for an external mregDC/maturation signature (LAMP3, CCR7, CD83, CD40, CD86, CD80, IDO1, IL4I1, CD274, FSCN1, TIMP1) in the adult atlas (n=8 donors) and pediatric HGG atlas (n=13 donors). The external signature shows weak-to-moderate enrichment, in contrast to the strict DC lineage signature.\n')
io.open(p, "w", encoding="utf-8").write(t)

p = os.path.join(DOC, "manuscript_intro_methods_discussion.md")
t = io.open(p, encoding="utf-8").read()
needle2 = "The atlas annotation marker source remains undocumented, so marker-level independence is not formally proven, but the independent-dataset replication substantially addresses the positive-control concern (M4)."
add2 = (" An external published mregDC/maturation signature (LAMP3, CCR7, CD83, CD40, CD86, CD80, IDO1, IL4I1, CD274, FSCN1, TIMP1) showed only weak enrichment (adult 6/8 donors; pediatric 8–10/13), suggesting that the atlas DC compartment is not predominantly mregDC and that external-signature choice affects sensitivity.")
if 'external published mregDC' not in t:
    t = t.replace(needle2, needle2 + add2, 1)
io.open(p, "w", encoding="utf-8").write(t)
print("done")
