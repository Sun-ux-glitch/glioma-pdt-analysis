# -*- coding: utf-8 -*-
"""M4 strict signature：图/报告/文本。"""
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

d = pd.read_csv(os.path.join(TAB, "stage16_strict_dc_donors.csv"))
s = pd.read_csv(os.path.join(TAB, "stage16_strict_dc_summary.csv"))
comps = ["macrophage", "microglial cell", "cycling myeloid cell"]
labels = ["vs macrophage", "vs microglia", "vs cycling myeloid"]
fig, axes = plt.subplots(1, 3, figsize=(7.087, 2.5))
for ax, comp, lab in zip(axes, comps, labels):
    sub = d[d.comparator == comp]
    ax.scatter(sub.null_median, sub.observed_delta, s=18, color="#0072B2")
    lim = max(abs(sub.observed_delta).max(), abs(sub.null_median).max()) * 1.15
    ax.plot([-lim, lim], [-lim, lim], color="gray", ls="--", lw=0.6)
    ax.axhline(0, color="gray", lw=0.5)
    ax.set_xlabel("matched-null median Δ (100 sets)")
    ax.set_ylabel("observed strict DC Δ")
    ax.set_title("%s (n=8 donors)" % lab, fontsize=7)
    ax.spines[["top", "right"]].set_visible(False)
for ax, lab in zip(axes, "abc"):
    ax.text(-0.20, 1.03, lab, transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "FigureS7_strict_dc.png"), dpi=300)
fig.savefig(os.path.join(FIG, "FigureS7_strict_dc.pdf"))
plt.close(fig)

lines = ["# M4 严格 held-out DC signature：ZBTB46/FLT3/IRF8/BATF3/XCR1/THBD/CD1E/IRF4", "",
         "- 日期：2026-12-07", "- 目的：完全移除 CLEC10A（项目 DC 规则）及 CD1C/FCER1A/CLEC9A/HLA-DRA/HLA-DPB1 后，DC 信号是否仍可检出。",
         "- 数据：成人 IDH-wt GBM atlas；132,720 髓系细胞；237 DC/13 donors；同一 rank 评分；供体级阈值 DC≥3/对照≥10。",
         "- 方法：100 套表达匹配随机集（mean-expression decile + size）；empirical p=(#null≥obs+1)/101。", "",
         "## 结果", "", "| comparator | n donors | median observed Δ | 正/负 | 高于 null (p<0.05) |", "|---|---:|---:|---|---:|"]
for _, r in s.iterrows():
    lines.append("| %s | %d | %.4f | %d/%d | %d/%d |" % (r.comparator, r.n_donors, r.median_observed_delta, r.n_positive, r.n_donors, r.n_null_above, r.n_donors))
lines += ["", "## Annotation source audit", "",
          "- h5ad `uns/citation`：DOI 10.1002/mco2.71022（CZ CELLxGENE collection 384e373e-4db1-4605-812f-d9da7cfd246f；66 samples）；`obs` 有 `Author_Cell_Type`/`Author_Cell_Subtype`/`seurat_clusters`，无 marker 规则文档。",
          "- `cell_type` DC = 237；`Author_Cell_Type` = Dendritic cells 242（5 例差异）；`Author_Cell_Subtype` 对 DC 细胞显示 “Proliferative lymphocytes”（242），提示作者亚型字段与 cell_type 不对应/不可靠，**不能用于 marker 审计**。",
          "- 结论：atlas DC 标签为作者提供，h5ad 未记录注释 marker；无法证明 XCR1/THBD/BATF3 是否参与注释。严格 signature 排除了 CLEC10A，但仍含 canonical DC marker。", "",
          "## 对 M4 的影响", "",
          "- 严格 signature 仍阳性：macrophage 0.081（7/8）、microglia 0.094（7/8）、cycling 0.072（6/8）；null p<0.05 分别 6/8、7/8、6/8。",
          "- 结合 canonical、partially held-out、strict、negative controls，M4 已从 partial 明显提升；**最终是否写 resolved，取决于期刊对 “annotation marker 未文档化” 的容忍度**；建议在论文中写 “sensitivity to a strict DC signature; annotation provenance limits full independence”。", "",
          "## 文件", "- 表：`stage16_strict_dc_donors.csv`、`stage16_strict_dc_summary.csv`", "- 图：`FigureS7_strict_dc.png/pdf`", "- 日志：`stage16_strict_dc.json`", "- 脚本：`03_scripts/03_singlecell/stage16_strict_dc_signature.py`"]
io.open(os.path.join(DOC, "stage16_strict_dc.md"), "w", encoding="utf-8").write("\n".join(lines))

# manuscript text
p = os.path.join(DOC, "manuscript_results_draft.md")
t = io.open(p, encoding="utf-8").read()
needle = "indicating direction specificity rather than a generic myeloid signal."
add = (" A stricter DC signature that additionally removed CLEC10A and retained only ZBTB46, FLT3, IRF8, BATF3, XCR1, THBD, CD1E and IRF4 also separated DCs from macrophages, microglia and cycling myeloid cells (median Δ 0.072–0.094; 7/8, 7/8 and 6/8 donors positive; 6–7/8 exceeded 100 expression-matched random sets, p<0.05), although the atlas annotation marker source is not documented in the distributed file.")
if 'stricter DC signature' not in t:
    t = t.replace(needle, needle + add, 1)
if 'Supplementary Figure S7' not in t:
    t += ('\n\n## Supplementary Figure S7 | Strict held-out DC signature\n\n'
          'Observed donor-level DC-minus-comparator differences for a strict DC signature (ZBTB46, FLT3, IRF8, BATF3, XCR1, THBD, CD1E, IRF4) versus the median of 100 expression-matched random gene sets (n=8 donors). '
          'The signature excludes CLEC10A and the five atlas-annotation markers used in this project, and remains positive in 6–7/8 donors.\n')
io.open(p, "w", encoding="utf-8").write(t)

p = os.path.join(DOC, "manuscript_intro_methods_discussion.md")
t = io.open(p, encoding="utf-8").read()
needle2 = "This substantially addresses the positive-control concern (M4), although marker selection remains post hoc."
add2 = (" A stricter signature that additionally removed CLEC10A (ZBTB46, FLT3, IRF8, BATF3, XCR1, THBD, CD1E, IRF4) also showed higher scores in DCs (median Δ 0.072–0.094; 6–7/8 donors positive), supporting sensitivity beyond the project's DC rule; however, the atlas annotation marker source is not documented, so full independence cannot be proven.")
if 'stricter signature that additionally removed CLEC10A' not in t:
    t = t.replace(needle2, needle2 + add2, 1)
io.open(p, "w", encoding="utf-8").write(t)
print("done")
