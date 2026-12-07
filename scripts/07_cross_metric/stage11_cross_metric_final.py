# -*- coding: utf-8 -*-
"""P0-2 最终修正：临床只保留 ssGSEA/mean-rank；FigureS2 180 mm + n。"""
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

m = pd.read_csv(os.path.join(TAB, "stage11_cross_metric_matrix_full.csv"))
metcol = {"ssGSEA": "#0072B2", "mean-rank": "#4D4D4D", "GSVA": "#E69F00", "AUCell": "#009E73"}
fig, axes = plt.subplots(1, 3, figsize=(7.087, 2.9))  # 180 mm
a = axes[0]
d = m[m.analysis == "GSE197543 myeloid"]
for j, comp in enumerate(["periphery − center", "tumor − PBMC"]):
    for k, (metric, g) in enumerate(d[d.comparison == comp].groupby("metric")):
        a.scatter(g.effect.iloc[0], j + (k - 1) * 0.12, color=metcol.get(metric, "gray"), s=20)
a.axvline(0, color="gray", ls="--", lw=0.6); a.set_yticks([0, 1])
a.set_yticklabels(["periphery −\ncenter", "tumor −\nPBMC"], fontsize=6)
a.set_xlabel("Standardized median paired Δ"); a.set_title("GSE197543 (n=4–5 patients)", fontsize=7)
a.spines[["top", "right"]].set_visible(False)

b = axes[1]
d = m[m.analysis.str.startswith("GSE131928")]
for j, (ds, comp) in enumerate([("Smartseq2", "NPC − AC"), ("Smartseq2", "NPC − OPC"), ("10X", "MES − AC")]):
    sub = d[(d.analysis.str.endswith(ds)) & (d.comparison == comp)]
    for k, (metric, g) in enumerate(sub.groupby("metric")):
        b.scatter(g.effect.iloc[0], j + (k - 1) * 0.12, color=metcol.get(metric, "gray"), s=20)
b.axvline(0, color="gray", ls="--", lw=0.6); b.set_yticks(range(3))
b.set_yticklabels(["S2 NPC−AC\n(n=18)", "S2 NPC−OPC\n(n=18)", "10X MES−AC\n(n=9)"], fontsize=6)
b.set_xlabel("Median paired Δ (state score)"); b.set_title("GSE131928 (selected comparisons)", fontsize=7)
b.spines[["top", "right"]].set_visible(False)

c = axes[2]
d = m[m.analysis.str.startswith("Clinical")]
labels = [("TCGA", 670), ("TCGA-LGG", 511), ("TCGA-GBM", 159), ("CGGA-693", 657), ("CGGA-325", 313)]
for j, (co, n) in enumerate(labels):
    sub = d[d.analysis == "Clinical survival (%s)" % co]
    for k, (metric, g) in enumerate(sub.groupby("metric")):
        c.scatter(g.effect.iloc[0], j + (k - 1) * 0.12, color=metcol.get(metric, "gray"), s=18)
c.axvline(1, color="gray", ls="--", lw=0.6); c.set_yticks(range(len(labels)))
c.set_yticklabels(["%s (%d)" % (co, n) for co, n in labels], fontsize=6)
c.set_xlabel("HR per SD (univariable)"); c.set_title("TCGA / CGGA (patients)", fontsize=7)
c.spines[["top", "right"]].set_visible(False)
for ax, lab in zip(axes, "abc"):
    ax.text(-0.20, 1.03, lab, transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")
handles = [plt.Line2D([], [], marker="o", ls="", color=col, label=k) for k, col in metcol.items()]
fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=6, frameon=False, bbox_to_anchor=(0.5, -0.10))
fig.tight_layout(rect=[0, 0.06, 1, 1])
fig.savefig(os.path.join(FIG, "FigureS2_cross_metric.png"), dpi=300, bbox_inches="tight")
fig.savefig(os.path.join(FIG, "FigureS2_cross_metric.pdf"), bbox_inches="tight")
plt.close(fig)

# docs
p = os.path.join(DOC, "stage11_cross_metric.md")
t = io.open(p, encoding="utf-8").read()
t = t.replace("临床 HR 三 metric 均 >1", "临床 HR 两 metric（ssGSEA / mean-rank）均 >1")
t = t.replace("### 临床生存（complete-case；n/events/95%CI）", "### 临床生存（complete-case；ssGSEA 与 mean-rank 两 metric；n/events/95%CI）")
t = t.replace("TCGA ssGSEA 670 vs rank 673（LGG 511 vs 514）", "TCGA ssGSEA/rank 均 670（LGG 511；原 full-cohort rank 673/514）")
io.open(p, "w", encoding="utf-8").write(t)

p = os.path.join(DOC, "manuscript_results_draft.md")
t = io.open(p, encoding="utf-8").read()
t = t.replace("clinical HR>1 in all three metrics", "clinical HR>1 in both ssGSEA and mean-rank metrics")
t = t.replace("Mean-rank, ssGSEA, GSVA, AUCell and gene-z where available", "Mean-rank, ssGSEA, GSVA and AUCell where available")
t = t.replace("mean-rank, ssGSEA, GSVA, AUCell and gene-z where available", "mean-rank, ssGSEA, GSVA and AUCell where available")
io.open(p, "w", encoding="utf-8").write(t)
print("figure/docs updated")
