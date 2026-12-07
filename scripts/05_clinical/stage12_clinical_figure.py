# -*- coding: utf-8 -*-
"""P0-3：校正森林图 + 报告 + 论文文本。"""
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

d = pd.read_csv(os.path.join(TAB, "stage12_clinical_adjusted.csv"))
core = d[d.model == "core-adjusted"].copy()
order = ["TCGA", "TCGA-LGG", "TCGA-GBM", "CGGA-693", "CGGA-325"]
core["cohort"] = pd.Categorical(core.cohort, order, ordered=True)
core = core.sort_values("cohort")

fig, ax = plt.subplots(figsize=(3.6, 2.6))
for i, (_, r) in enumerate(core.iterrows()):
    ax.plot([r.ci_low, r.ci_high], [i, i], color="#1f77b4", lw=1.4)
    ax.plot(r.HR, i, "o", color="#1f77b4", ms=5)
ax.axvline(1, color="gray", ls="--", lw=0.6)
ax.set_yticks(range(len(core)))
ax.set_yticklabels([str(x) for x in core.cohort], fontsize=6)
ax.set_xscale("log")
ax.set_xlabel("Adjusted HR per SD (95% CI)")
ax.set_title("Covariate-adjusted survival associations", fontsize=7)
ax.set_xlim(0.8, 2.1)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "FigureS3_adjusted_forest.png"), dpi=300, bbox_inches="tight")
fig.savefig(os.path.join(FIG, "FigureS3_adjusted_forest.pdf"), bbox_inches="tight")
plt.close(fig)

# report
lines = ["# P0-3 临床校正重跑：complete-covariate、原发/复发与多重比较", "",
         "- 日期：2026-12-07", "- 目的：修正“校正后仅 CGGA-325 存活”的错误表述；按 complete-case、原发/复发与跨队列 BH 重跑。",
         "- 数据：TCGA-GBM/LGG、CGGA-693/325；M_rel mean-rank 主评分；患者为统计单位。", "",
         "## 模型", "- TCGA pooled：age + cohort(GBM/LGG)；TCGA-LGG/GBM：age；CGGA-693/325：age + IDH + MGMT + grade；",
         "- 敏感性：CGGA 再加 PRS（primary/recurrent）；并按 primary/recurrent 分层。",
         "- 多重比较：5 个 core-adjusted 队列模型内 BH（q_BH）。", "",
         "## 结果", "",
         "| cohort | model | n/events | HR (95%CI) | p | q_BH |", "|---|---|---:|---|---:|---:|"]
for _, r in d.iterrows():
    lines.append("| %s | %s | %d/%d | %.3f (%.3f–%.3f) | %.2g | %s |" % (
        r.cohort, r.model, r.n, r.events, r.HR, r.ci_low, r.ci_high, r.p,
        "" if pd.isna(r.q_BH) else "%.2g" % r.q_BH))
lines += ["", "## 关键更正", "",
          "- **TCGA pooled 与 TCGA-LGG 校正后仍显著**：TCGA HR 1.382（1.227–1.557，q=2.5e-7）、LGG 1.709（1.484–1.968，q=4.6e-13）；",
          "- TCGA-GBM 校正后 null（1.055，p=0.56）；",
          "- CGGA-693 core-adjusted 1.079（p=0.21，q=0.26）；加 PRS 后 1.017（p=0.79），原发 1.051、复发 1.000；",
          "- CGGA-325 core-adjusted 1.202（1.024–1.411，p=0.024，q=0.040）；加 PRS 后 1.190（p=0.031）；原发 1.223（p=0.064）；复发事件数不足，未单独建模。",
          "- 因此正确表述是：**TCGA/LGG 校正后仍显著，但缺少 IDH/MGMT；CGGA-693 校正后消失，CGGA-325 弱；不存在“仅 CGGA-325 存活”**。",
          "", "## 限制", "- TCGA 无完整 IDH/MGMT；CGGA complete-case 与 PRS 缺失；复发 325 事件不足；观察性关联，非因果/独立预后因子。", "",
          "## 文件", "- 表：`stage12_clinical_adjusted.csv`；图：`FigureS3_adjusted_forest.png/pdf`；日志：`stage12_clinical_adjusted.json`；脚本：`03_scripts/05_clinical/stage12_clinical_adjusted.py`"]
io.open(os.path.join(DOC, "stage12_clinical_adjusted.md"), "w", encoding="utf-8").write("\n".join(lines))

# manuscript patch
p = os.path.join(DOC, "manuscript_results_draft.md")
t = io.open(p, encoding="utf-8").read()
old = "The pooled TCGA association was driven principally by LGG, as the GBM-only analysis was not significant."
new = ("The pooled TCGA association was driven principally by LGG, as the GBM-only analysis was not significant. "
       "In complete-case models, adjusted HRs were 1.382 (1.227–1.557; n=670/247; BH q=2.5×10⁻⁷) for TCGA, 1.709 (1.484–1.968; n=511/125; q=4.6×10⁻¹³) for TCGA-LGG, 1.055 (0.879–1.266; n=159/122) for TCGA-GBM, 1.079 (0.958–1.216; n=476/306; q=0.26) for CGGA-693 and 1.202 (1.024–1.411; n=290/205; q=0.040) for CGGA-325. "
       "Adding primary/recurrent status in CGGA attenuated CGGA-693 to 1.017 (0.901–1.147) and gave 1.190 (1.016–1.393) in CGGA-325; primary and recurrent strata in CGGA-693 were 1.051 and 1.000, and the recurrent CGGA-325 stratum had too few events for a separate model. "
       "Thus the adjusted association persisted in TCGA/LGG (which lack IDH/MGMT covariates) but not in CGGA-693, and was weak in CGGA-325; the statement that only CGGA-325 survived adjustment is incorrect.")
if old in t:
    t = t.replace(old, new, 1)
if 'Supplementary Figure S3' not in t:
    t += ('\n\n## Supplementary Figure S3 | Covariate-adjusted survival associations\n\n'
          'Adjusted Cox HR per SD for M_rel in complete-case cohort models (TCGA age+cohort; TCGA-LGG/GBM age; CGGA age+IDH+MGMT+grade); '
          'n/events and BH q values are in `stage12_clinical_adjusted.md`. The pooled TCGA and TCGA-LGG associations persisted after adjustment, whereas CGGA-693 attenuated to null.\n')
io.open(p, "w", encoding="utf-8").write(t)
print("done")
