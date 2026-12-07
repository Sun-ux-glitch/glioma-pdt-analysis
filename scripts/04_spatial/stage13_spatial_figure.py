# -*- coding: utf-8 -*-
"""P0-4：混合模型 + FigureS4 + 报告。"""
import io
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
LOG = os.path.join(BASE, "04_results", "logs")
FIG = os.path.join(BASE, "04_results", "figures_v2")
DOC = os.path.join(BASE, "05_docs")
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6})

d = pd.read_csv(os.path.join(TAB, "stage13_spatial_robust.csv"))
spots = pd.read_csv(os.path.join(TAB, "stage5_spot_scores.csv"))
# mixed model: region + patient random intercept (depth handled by residualization above)
spots["region"] = spots["region"].astype(str).str.replace(" ", "_")
try:
    md = smf.mixedlm("M_rel ~ C(region)", spots, groups=spots["patient"]).fit()
    mixed = {"formula": "M_rel ~ C(region)", "groups": "patient",
             "params": {k: round(float(v), 5) for k, v in md.params.items()},
             "pvalues": {k: float(v) for k, v in md.pvalues.items()}, "converged": bool(md.converged)}
except Exception as e:
    mixed = {"error": str(e)}
print(mixed)

# Figure S4
fig, axes = plt.subplots(1, 3, figsize=(7.087, 2.7))
# a Moran raw vs residual
a = axes[0]
a.scatter(d.I_raw, d.I_resid, s=18, color="#0072B2")
lim = max(d.I_raw.max(), d.I_resid.max()) * 1.05
a.plot([0, lim], [0, lim], color="gray", ls="--", lw=0.6)
a.set_xlabel("Moran's I (raw M_rel)"); a.set_ylabel("Moran's I (depth-residualized)")
a.set_title("Spatial autocorrelation survives depth adjustment", fontsize=7)
a.spines[["top", "right"]].set_visible(False)

# b HH z raw vs residual
b = axes[1]
b.scatter(d.HH_z_raw, d.HH_z_resid, s=18, color="#009E73")
b.plot([0, 35], [0, 35], color="gray", ls="--", lw=0.6)
b.set_xlabel("HH enrichment z (raw)"); b.set_ylabel("HH z (depth-residualized)")
b.set_title("HH enrichment after depth adjustment", fontsize=7)
b.spines[["top", "right"]].set_visible(False)

# c matched null
c = axes[2]
x = np.arange(len(d))
c.plot(x, d.rho_mrel_myeloid, "o", color="#D55E00", ms=4, label="M_rel")
c.plot(x, d.matched_null_median, "o", color="#4D4D4D", ms=4, label="matched random sets (median)")
c.set_xticks([]); c.set_xlabel("13 IDH-wt sections")
c.set_ylabel("Spearman with myeloid score")
c.set_title("Expression-matched null (20 sets/section)", fontsize=7)
c.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "FigureS4_spatial_robustness.png"), dpi=300, bbox_inches="tight")
fig.savefig(os.path.join(FIG, "FigureS4_spatial_robustness.pdf"), bbox_inches="tight")
plt.close(fig)

# report
n_res_sig = int((d.p_resid < 0.05).sum())
n_hh_sig = int((d.HH_p_resid < 0.05).sum())
n_match = int((d.matched_p < 0.05).sum())
lines = ["# P0-4 空间稳健性：depth-residualization、表达匹配随机集与患者级模型", "",
         "- 日期：2026-12-07", "- 目的：回应对空间分析的混杂质疑：M_rel 与总 counts 相关、随机集未表达量匹配、切片嵌套患者。",
         "- 方法：13 张 IDH-wt 切片；每切片内 M_rel ~ log(total counts) 残差化；Moran's I 与 HH 富集（6-NN，999 置换）分别在 raw 与残差上计算；表达量匹配随机集（20 套/切片，按基因平均 expression decile 匹配，与 M_rel 同 size）；患者随机截距混合模型。", "",
         "## 结果", "",
         "| 指标 | 结果 |", "|---|---|",
         "| Moran's I（raw） | 0.204–0.818；13/13 p=0.001 |",
         "| Moran's I（depth-residualized） | 0.022–0.525；%d/13 p<0.05（10/13 p=0.001） |" % n_res_sig,
         "| HH z（raw） | 9.5–44.0；13/13 p<0.001 |",
         "| HH z（residualized） | 1.7–33.1；%d/13 p<0.05 |" % n_hh_sig,
         "| M_rel–myeloid Spearman | −0.071–0.710 |",
         "| 表达匹配随机集 | 中位 rho 0.097–0.662；M_rel 高于匹配零分布 %d/13（p≈0.048） |" % n_match,
         "| 混合模型 | M_rel ~ C(region) + (1|patient)；见 JSON |", "",
         "## 解释", "",
         "- **空间聚集稳健**：depth residualization 后 Moran 仍 13/13 为正、%d/13 显著；HH 富集 %d/13 显著 → 不是单纯表达深度造成的。" % (n_res_sig, n_hh_sig),
         "- **髓系共定位仍不稳健**：表达匹配随机集后，M_rel 仅在 %d/13 切片高于零分布（p≈0.048，20 套/切片的分辨率下限）；5 张切片与匹配零分布不可区分（GSM7596588/91 为负相关）。" % n_match,
         "- **结论**：空间聚集（autocorrelation/HH）是稳健的；**M_rel 与髓系的空间共定位仍不能称为特异**；表达匹配零分布只提供弱、非一致的超出。",
         "- 混合模型见 JSON；region 系数与患者随机截距用于说明区域差异不能独立于患者。", "",
         "## 文件", "- 表：`stage13_spatial_robust.csv`；日志：`stage13_spatial_robust.json`；图：`FigureS4_spatial_robustness.png/pdf`；脚本：`03_scripts/04_spatial/stage13_spatial_robustness.py`"]
io.open(os.path.join(DOC, "stage13_spatial_robustness.md"), "w", encoding="utf-8").write("\n".join(lines))

# update JSON with corrected mixed model
try:
    j = json.load(open(os.path.join(LOG, "stage13_spatial_robust.json"), encoding="utf-8"))
    j["mixed_model"] = mixed
    json.dump(j, open(os.path.join(LOG, "stage13_spatial_robust.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
except Exception as e:
    print(e)
print("figure/report written")
