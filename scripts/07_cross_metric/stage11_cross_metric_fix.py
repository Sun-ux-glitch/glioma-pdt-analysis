# -*- coding: utf-8 -*-
"""修复 P0-2 审查：矩阵补 CI/events/complete-case；报告更正；图例/图注；Methods。"""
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
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6})

m = pd.read_csv(os.path.join(TAB, "stage11_cross_metric_matrix_full.csv"))
cc = pd.read_csv(os.path.join(TAB, "stage11_clinical_completecase.csv"))
# drop old clinical rows; append complete-case rows
m = m[~m.analysis.str.startswith("Clinical")].copy()
for c in ["events", "ci_low", "ci_high"]:
    m[c] = np.nan
for _, r in cc.iterrows():
    m = pd.concat([m, pd.DataFrame([{"analysis": r.analysis, "comparison": r.comparison, "metric": r.metric,
                                    "n": r.n, "effect": r.effect, "p": r.p, "direction": r.direction,
                                    "events": r.events, "ci_low": r.ci_low, "ci_high": r.ci_high}])], ignore_index=True)
m.to_csv(os.path.join(TAB, "stage11_cross_metric_matrix_full.csv"), index=False, encoding="utf-8-sig")

# summary
rows = []
for (a, c), g in m.groupby(["analysis", "comparison"]):
    rows.append({"analysis": a, "comparison": c, "n_metrics": len(g),
                 "metrics": ";".join(g.metric),
                 "effect_range": "%.4g to %.4g" % (g.effect.min(), g.effect.max()),
                 "sign_concordant": len(set(g.direction)) == 1,
                 "significant_metrics": int((g.p < 0.05).sum()) if g.p.notna().any() else 0})
pd.DataFrame(rows).to_csv(os.path.join(TAB, "stage11_cross_metric_summary.csv"), index=False, encoding="utf-8-sig")

# figure
metcol = {"ssGSEA": "#0072B2", "mean-rank": "#4D4D4D", "GSVA": "#E69F00", "AUCell": "#009E73", "gene-z": "#CC79A7"}
fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.9))
a = axes[0]
d = m[m.analysis == "GSE197543 myeloid"]
for j, comp in enumerate(["periphery − center", "tumor − PBMC"]):
    for k, (metric, g) in enumerate(d[d.comparison == comp].groupby("metric")):
        a.scatter(g.effect.iloc[0], j + (k - 1) * 0.12, color=metcol.get(metric, "gray"), s=22)
a.axvline(0, color="gray", ls="--", lw=0.6); a.set_yticks([0, 1])
a.set_yticklabels(["periphery −\ncenter", "tumor −\nPBMC"], fontsize=6)
a.set_xlabel("Standardized median paired Δ"); a.set_title("GSE197543 (n=4–5 patients)", fontsize=7)
a.spines[["top", "right"]].set_visible(False)

b = axes[1]
d = m[m.analysis.str.startswith("GSE131928")]
for j, (ds, comp) in enumerate([("Smartseq2", "NPC − AC"), ("Smartseq2", "NPC − OPC"), ("10X", "MES − AC")]):
    sub = d[(d.analysis.str.endswith(ds)) & (d.comparison == comp)]
    for k, (metric, g) in enumerate(sub.groupby("metric")):
        b.scatter(g.effect.iloc[0], j + (k - 1) * 0.12, color=metcol.get(metric, "gray"), s=22)
b.axvline(0, color="gray", ls="--", lw=0.6); b.set_yticks(range(3))
b.set_yticklabels(["S2 NPC−AC", "S2 NPC−OPC", "10X MES−AC"], fontsize=6)
b.set_xlabel("Median paired Δ (state score)"); b.set_title("GSE131928 (selected comparisons)", fontsize=7)
b.spines[["top", "right"]].set_visible(False)

c = axes[2]
d = m[m.analysis.str.startswith("Clinical")]
cohorts = ["TCGA", "TCGA-LGG", "TCGA-GBM", "CGGA-693", "CGGA-325"]
for j, co in enumerate(cohorts):
    sub = d[d.analysis == "Clinical survival (%s)" % co]
    for k, (metric, g) in enumerate(sub.groupby("metric")):
        c.scatter(g.effect.iloc[0], j + (k - 1) * 0.12, color=metcol.get(metric, "gray"), s=20)
c.axvline(1, color="gray", ls="--", lw=0.6); c.set_yticks(range(len(cohorts)))
c.set_yticklabels(cohorts, fontsize=6); c.set_xlabel("HR per SD (univariable)")
c.set_title("TCGA / CGGA (patients)", fontsize=7); c.spines[["top", "right"]].set_visible(False)
for ax, lab in zip(axes, "abc"):
    ax.text(-0.20, 1.03, lab, transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")
handles = [plt.Line2D([], [], marker="o", ls="", color=col, label=k) for k, col in metcol.items()]
fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=6, frameon=False, bbox_to_anchor=(0.5, -0.10))
fig.tight_layout(rect=[0, 0.06, 1, 1])
fig.savefig(os.path.join(FIG, "FigureS2_cross_metric.png"), dpi=300, bbox_inches="tight")
fig.savefig(os.path.join(FIG, "FigureS2_cross_metric.pdf"), bbox_inches="tight")
plt.close(fig)

# report
lines = ["# P0-2 跨评分口径敏感性矩阵", "",
         "- 日期：2026-12-07（审查后修订）",
         "- 目的：检验关键结论是否依赖单一评分口径（mean-rank / ssGSEA / GSVA / AUCell / gene-z）。",
         "- 数据：GSE197543 髓系（n=4–5 患者）；GSE131928 状态（S2/10X 样本级）；TCGA/CGGA 生存（患者级）。",
         "- 方法：各 metric 在分析集内标准化；GSE197543 的 tumor = center/periphery 均值；Wilcoxon 描述性；临床为 Cox per SD（complete-case）；只作方向/效应量比较，不作跨 metric 显著性宣称。", "",
         "## 结果", "",
         "### GSE197543（方向一致，幅度不同）", "",
         "| 比较 | ssGSEA | mean-rank | GSVA | 方向 |", "|---|---:|---:|---:|---|"]
for comp in ["periphery − center", "tumor − PBMC"]:
    sub = m[(m.analysis == "GSE197543 myeloid") & (m.comparison == comp)]
    vals = {r.metric: r.effect for _, r in sub.iterrows()}
    lines.append("| %s | %.3f | %.3f | %.3f | %s |" % (comp, vals.get("ssGSEA", np.nan), vals.get("mean-rank", np.nan), vals.get("GSVA", np.nan), "一致" if len(set(sub.direction)) == 1 else "不一致"))
lines += ["", "### GSE131928（三例分别陈述）", "",
          "| 比较 | mean-rank Δ (p) | AUCell Δ (p) | 判读 |", "|---|---:|---:|---|"]
for ds, comp, note in [("Smartseq2", "NPC − AC", "rank-only"),
                       ("Smartseq2", "NPC − OPC", "both significant"),
                       ("10X", "MES − AC", "AUCell-only")]:
    sub = m[(m.analysis.str.endswith(ds)) & (m.comparison == comp)]
    r = sub[sub.metric == "mean-rank"].iloc[0]; a_ = sub[sub.metric == "AUCell"].iloc[0]
    lines.append("| %s %s | %.4f (%.3g) | %.4f (%.3g) | %s |" % (ds, comp, r.effect, r.p, a_.effect, a_.p, note))
lines += ["", "### 临床生存（complete-case；n/events/95%CI）", "",
          "| 队列 | metric | n/events | HR (95%CI) | p |", "|---|---|---:|---|---:|"]
for co in ["TCGA", "TCGA-LGG", "TCGA-GBM", "CGGA-693", "CGGA-325"]:
    sub = m[m.analysis == "Clinical survival (%s)" % co]
    for _, r in sub.iterrows():
        lines.append("| %s | %s | %d/%d | %.3f (%.3f–%.3f) | %.2g |" % (co, r.metric, r.n, r.events, r.effect, r.ci_low, r.ci_high, r.p))
lines += ["", "> TCGA ssGSEA 670 vs rank 673（LGG 511 vs 514）：3 例因 ssGSEA 分数缺失被 complete-case 排除；在同一 complete-case 中 rank HR 为 1.419（1.267–1.589），与 ssGSEA 1.395（1.245–1.563）方向/量级一致。p 值下溢记为 <1e-300 或显示为极小值。",
          "", "## 结论", "",
          "- **方向稳健**：GSE197543 periphery−center 三 metric 均负；临床 HR 三 metric 均 >1；GSE131928 方向一致（但效应小）。",
          "- **幅度/显著性 metric-dependent**：GSE197543 tumor−PBMC rank 为正、ssGSEA/GSVA 为负；GSE131928 的 S2 NPC−AC rank-only 显著、S2 NPC−OPC 两法均显著、10X MES−AC AUCell-only 显著。",
          "- **单 metric 分析**：atlas DC、空间 Moran/HH 只用 rank，不能宣称 metric-independent。",
          "- 论文写法：“direction largely consistent but magnitude/significance metric-dependent; single-metric analyses are metric-limited”。", "",
          "## 文件", "- 表：`stage11_cross_metric_matrix_full.csv`、`stage11_cross_metric_summary.csv`、`stage11_clinical_completecase.csv`", "- 图：`FigureS2_cross_metric.png/pdf`", "- 脚本：`03_scripts/07_cross_metric/`"]
io.open(os.path.join(DOC, "stage11_cross_metric.md"), "w", encoding="utf-8").write("\n".join(lines))
print("matrix/report/figure updated")
