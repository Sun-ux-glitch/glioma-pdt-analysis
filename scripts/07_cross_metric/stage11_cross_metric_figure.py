# -*- coding: utf-8 -*-
"""P0-2：跨评分口径矩阵图与报告。"""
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

m = pd.read_csv(os.path.join(TAB, "stage11_cross_metric_matrix.csv"))
cox = pd.read_csv(os.path.join(TAB, "stage6_survival_cox.csv"))
# append rank/gene-z clinical rows
add = []
for _, r in cox[(cox.module == "M_rel") & (cox.model == "univariable")].iterrows():
    add.append({"analysis": "Clinical survival (%s)" % r.cohort, "comparison": "OS per SD",
                "metric": "mean-rank", "n": int(r.n), "effect": round(float(r.HR_per_SD), 3),
                "p": float(r.p), "direction": "positive" if r.HR_per_SD > 1 else "negative"})
for _, r in cox[(cox.module == "M_rel_genez") & (cox.model == "univariable")].iterrows():
    add.append({"analysis": "Clinical survival (%s)" % r.cohort, "comparison": "OS per SD",
                "metric": "gene-z", "n": int(r.n), "effect": round(float(r.HR_per_SD), 3),
                "p": float(r.p), "direction": "positive" if r.HR_per_SD > 1 else "negative"})
m = pd.concat([m, pd.DataFrame(add)], ignore_index=True)
m.to_csv(os.path.join(TAB, "stage11_cross_metric_matrix_full.csv"), index=False, encoding="utf-8-sig")

# summary: per analysis/comparison, metrics, effect range, sign concordance
rows = []
for (a, c), g in m.groupby(["analysis", "comparison"]):
    signs = set(g.direction)
    rows.append({"analysis": a, "comparison": c, "n_metrics": len(g),
                 "metrics": ";".join(g.metric), "effect_range": "%.4g to %.4g" % (g.effect.min(), g.effect.max()),
                 "sign_concordant": len(signs) == 1,
                 "significant_metrics": int((g.p < 0.05).sum()) if g.p.notna().any() else 0})
summ = pd.DataFrame(rows)
summ.to_csv(os.path.join(TAB, "stage11_cross_metric_summary.csv"), index=False, encoding="utf-8-sig")

# figure
fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6))
metcol = {"ssGSEA": "#0072B2", "mean-rank": "#4D4D4D", "GSVA": "#E69F00", "AUCell": "#009E73", "gene-z": "#CC79A7"}
# a GSE197543
a = axes[0]
d = m[m.analysis == "GSE197543 myeloid"]
comps = ["periphery − center", "tumor − PBMC"]
for j, comp in enumerate(comps):
    sub = d[d.comparison == comp]
    for k, (metric, g) in enumerate(sub.groupby("metric")):
        a.scatter(g.effect.iloc[0], j + (k - 1) * 0.12, color=metcol.get(metric, "gray"), s=22, label=metric if j == 0 else None)
a.axvline(0, color="gray", ls="--", lw=0.6)
a.set_yticks([0, 1]); a.set_yticklabels(["periphery −\ncenter", "tumor −\nPBMC"], fontsize=6)
a.set_xlabel("Standardized effect (median paired Δ)")
a.set_title("GSE197543 (n=4–5 patients)", fontsize=7)
a.legend(fontsize=5, frameon=False, loc="lower right")
a.spines[["top", "right"]].set_visible(False)

# b GSE131928
b = axes[1]
d = m[m.analysis.str.startswith("GSE131928")]
labels = [("Smartseq2", "NPC − AC"), ("Smartseq2", "NPC − OPC"), ("10X", "MES − AC")]
for j, (ds, comp) in enumerate(labels):
    sub = d[(d.analysis.str.endswith(ds)) & (d.comparison == comp)]
    for k, (metric, g) in enumerate(sub.groupby("metric")):
        b.scatter(g.effect.iloc[0], j + (k - 1) * 0.12, color=metcol.get(metric, "gray"), s=22)
b.axvline(0, color="gray", ls="--", lw=0.6)
b.set_yticks(range(3)); b.set_yticklabels(["S2 NPC−AC", "S2 NPC−OPC", "10X MES−AC"], fontsize=6)
b.set_xlabel("Median paired Δ (state score)")
b.set_title("GSE131928 (samples)", fontsize=7)
b.spines[["top", "right"]].set_visible(False)

# c clinical HR
c = axes[2]
d = m[m.analysis.str.startswith("Clinical")]
cohorts = ["TCGA", "TCGA-LGG", "TCGA-GBM", "CGGA-693", "CGGA-325"]
for j, co in enumerate(cohorts):
    sub = d[d.analysis == "Clinical survival (%s)" % co]
    for k, (metric, g) in enumerate(sub.groupby("metric")):
        c.scatter(g.effect.iloc[0], j + (k - 1) * 0.12, color=metcol.get(metric, "gray"), s=20)
c.axvline(1, color="gray", ls="--", lw=0.6)
c.set_yticks(range(len(cohorts))); c.set_yticklabels(cohorts, fontsize=6)
c.set_xlabel("HR per SD (univariable)")
c.set_title("TCGA / CGGA (patients)", fontsize=7)
c.spines[["top", "right"]].set_visible(False)
for ax, lab in zip(axes, "abc"):
    ax.text(-0.18, 1.02, lab, transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")
handles=[plt.Line2D([],[],marker="o",ls="",color=c,label=k) for k,c in metcol.items()]
fig.legend(handles=handles, loc="upper center", ncol=5, fontsize=6, frameon=False, bbox_to_anchor=(0.5, 1.04))
fig.tight_layout()
fig.savefig(os.path.join(FIG, "FigureS2_cross_metric.png"), dpi=300)
fig.savefig(os.path.join(FIG, "FigureS2_cross_metric.pdf"))
plt.close(fig)

# report
lines = ["# P0-2 跨评分口径敏感性矩阵", "",
         "- 日期：2026-12-07", "- 目的：检验关键结论是否依赖单一评分口径（mean-rank / ssGSEA / GSVA / AUCell / gene-z）。",
         "- 数据：GSE197543 髓系（n=4–5 患者）；GSE131928 状态（S2/10X 样本级）；TCGA/CGGA 生存（患者级）。",
         "- 方法：各评分在分析集内标准化后，计算同一比较的效应方向/中位差或 HR；供体/患者为统计单位；只作方向与效应量比较，不作跨 metric 的显著性宣称。", "",
         "## 结果", "",
         "### GSE197543（方向一致，幅度不同）", "",
         "| 比较 | ssGSEA | mean-rank | GSVA | 方向 |", "|---|---:|---:|---:|---|"]
for comp in ["periphery − center", "tumor − PBMC"]:
    sub = m[(m.analysis == "GSE197543 myeloid") & (m.comparison == comp)]
    vals = {r.metric: r.effect for _, r in sub.iterrows()}
    dirs = set(sub.direction)
    lines.append("| %s | %.3f | %.3f | %.3f | %s |" % (comp, vals.get("ssGSEA", np.nan), vals.get("mean-rank", np.nan), vals.get("GSVA", np.nan), "一致" if len(dirs) == 1 else "不一致"))
lines += ["", "### GSE131928（方向一致，显著性依赖 metric）", "",
          "| 比较 | mean-rank Δ (p) | AUCell Δ (p) |", "|---|---:|---:|"]
for ds, comp in [("Smartseq2", "NPC − AC"), ("Smartseq2", "NPC − OPC"), ("10X", "MES − AC")]:
    sub = m[(m.analysis.str.endswith(ds)) & (m.comparison == comp)]
    r = sub[sub.metric == "mean-rank"].iloc[0]; a = sub[sub.metric == "AUCell"].iloc[0]
    lines.append("| %s %s | %.4f (%.3g) | %.4f (%.3g) |" % (ds, comp, r.effect, r.p, a.effect, a.p))
lines += ["", "### 临床生存（方向一致）", "",
          "| 队列 | mean-rank HR | gene-z HR | ssGSEA HR |", "|---|---:|---:|---:|"]
for co in ["TCGA", "TCGA-LGG", "TCGA-GBM", "CGGA-693", "CGGA-325"]:
    sub = m[m.analysis == "Clinical survival (%s)" % co]
    v = {r.metric: r.effect for _, r in sub.iterrows()}
    lines.append("| %s | %.3f | %.3f | %.3f |" % (co, v.get("mean-rank", np.nan), v.get("gene-z", np.nan), v.get("ssGSEA", np.nan)))
lines += ["", "## 结论", "",
          "- **方向稳健**：GSE197543 的 center/periphery 在 3 种 metric 下均为负；临床 HR 在 3 种 metric 下均 >1；GSE131928 状态方向一致（但效应小）。",
          "- **幅度/显著性 metric-dependent**：GSE197543 tumor−PBMC 的 rank 为正、ssGSEA/GSVA 为负；GSE131928 的显著性在 rank/AUCell 间不一致（S2 NPC−OPC AUCell 显著、rank 不显著；10X MES−AC AUCell 显著、rank 不显著）。",
          "- **单一 metric 的分析**：atlas DC、空间 Moran/HH 只用 rank（atlas 无 ssGSEA/GSVA；空间未重跑 ssGSEA），不能宣称 metric-independent。",
          "- 因此论文应写“direction consistent but metric-dependent magnitude/significance”，不应写“robust across all metrics”。", "",
          "## 文件", "- 表：`stage11_cross_metric_matrix_full.csv`、`stage11_cross_metric_summary.csv`", "- 图：`FigureS2_cross_metric.png/pdf`", "- 脚本：`03_scripts/07_cross_metric/stage11_cross_metric_matrix.py`"]
open(os.path.join(DOC, "stage11_cross_metric.md"), "w", encoding="utf-8").write("\n".join(lines))
print("matrix/figure/report written")
