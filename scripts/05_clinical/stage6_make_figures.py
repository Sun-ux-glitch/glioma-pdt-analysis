# -*- coding: utf-8 -*-
"""Stage 6 汇总图：森林图、IDH/Grade 箱线、KM 中位 OS 摘要。"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
FIG = os.path.join(BASE, "04_results", "figures")
plt.rcParams.update({"font.size": 8})

cox = pd.read_csv(os.path.join(TAB, "stage6_survival_cox.csv"))
sco = pd.read_csv(os.path.join(TAB, "stage6_scores.csv"))
grp = pd.read_csv(os.path.join(TAB, "stage6_clinical_groups.csv"))
km = pd.read_csv(os.path.join(TAB, "stage6_survival_km.csv"))

# ---- 1) Forest plot ----
d = cox[(cox.module == "M_rel") & (cox.model.isin(["univariable", "multivariable"]))].copy()
order = ["TCGA", "TCGA-LGG", "TCGA-GBM", "CGGA-693", "CGGA-325"]
d["cohort"] = pd.Categorical(d["cohort"], order, ordered=True)
d = d.sort_values(["cohort", "model"])
fig, ax = plt.subplots(figsize=(6.4, 4.0))
y = 0
ylabels = []
for _, r in d.iterrows():
    ax.plot([r.CI_low, r.CI_high], [y, y], color="#1f77b4" if r.model == "univariable" else "#d62728", lw=1.6)
    ax.plot(r.HR_per_SD, y, "o", color="#1f77b4" if r.model == "univariable" else "#d62728", ms=5)
    ylabels.append("%s\n%s (n=%d)" % (r.cohort, "uni" if r.model == "univariable" else "multi", r.n))
    y += 1
ax.axvline(1, color="gray", ls="--", lw=0.8)
ax.set_yticks(range(len(d)))
ax.set_yticklabels(ylabels, fontsize=6)
ax.set_xscale("log")
ax.set_xlabel("HR per SD of M_rel (95% CI)")
ax.set_title("M_rel and overall survival (cohort-specific Cox; HR>1 = worse OS)")
ax.legend(handles=[plt.Line2D([], [], color="#1f77b4", marker="o", lw=1.4, label="univariable"),
                   plt.Line2D([], [], color="#d62728", marker="o", lw=1.4, label="multivariable")], fontsize=6, loc="lower right")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "stage6_forest_survival.png"), dpi=170)
plt.close(fig)

# ---- 2) IDH / Grade boxplots（患者级） ----
pat = sco.copy()
pat["patient_key"] = pat["patient"].astype(str).str[:12]
pat = pat.groupby(["cohort", "patient_key"], as_index=False).agg(
    z=("z_rank_M_rel", "mean"), idh=("idh_status", "first"), grade=("grade", "first"),
    grade_proxy=("grade_proxy", "first"))
sel = [("CGGA-693", "idh"), ("CGGA-325", "idh"), ("TCGA-LGG", "idh"), ("TCGA-GBM", "idh")]
fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.8))
for i, (cohort, var) in enumerate(sel):
    sub = pat[(pat.cohort == cohort) & pat[var].isin(["Mutant", "Wildtype"])]
    vals = [sub.loc[sub[var] == "Mutant", "z"].values, sub.loc[sub[var] == "Wildtype", "z"].values]
    bp = axes[0].boxplot(vals, tick_labels=["Mutant", "Wildtype"], showfliers=False, patch_artist=True, widths=0.55,
                         positions=[i * 3 + 1, i * 3 + 2])
    for patch, col in zip(bp["boxes"], ["#d62728", "#1f77b4"]):
        patch.set_facecolor(col)
        patch.set_alpha(0.6)
    axes[0].text(i * 3 + 1.5, 1.45, cohort, ha="center", fontsize=7)
    axes[0].text(i * 3 + 1, -1.55, "n=%d" % len(vals[0]), ha="center", fontsize=5)
    axes[0].text(i * 3 + 2, -1.55, "n=%d" % len(vals[1]), ha="center", fontsize=5)
axes[0].set_ylabel("M_rel z (patient level)")
axes[0].set_title("M_rel by IDH status")
axes[0].axhline(0, color="gray", ls="--", lw=0.7)

sel_g = [("CGGA-693", "grade"), ("CGGA-325", "grade")]
for i, (cohort, var) in enumerate(sel_g):
    sub = pat[(pat.cohort == cohort) & pat[var].isin(["II", "III", "IV"])]
    vals = [sub.loc[sub[var] == g, "z"].values for g in ["II", "III", "IV"]]
    bp = axes[1].boxplot(vals, tick_labels=["II", "III", "IV"], showfliers=False, patch_artist=True, widths=0.55,
                         positions=[i * 4 + 1, i * 4 + 2, i * 4 + 3])
    for patch in bp["boxes"]:
        patch.set_facecolor("#2ca02c")
        patch.set_alpha(0.5)
    axes[1].text(i * 4 + 2, 1.45, cohort, ha="center", fontsize=7)
    for k, vv in enumerate(vals):
        axes[1].text(i * 4 + 1 + k, -1.55, "n=%d" % len(vv), ha="center", fontsize=5)
axes[1].set_ylabel("M_rel z (patient level)")
axes[1].set_title("M_rel by WHO grade (CGGA)")
axes[1].axhline(0, color="gray", ls="--", lw=0.7)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "stage6_idh_grade.png"), dpi=170)
plt.close(fig)

# ---- 3) KM summary（中位 OS by tertile） ----
d = km[(km.module == "M_rel") & km.median_OS_days.notna()]
cohorts = [c for c in ["TCGA", "TCGA-LGG", "CGGA-693", "CGGA-325"] if c in set(d.cohort)]
fig, ax = plt.subplots(figsize=(6.8, 3.8))
width = 0.25
colors = {"low": "#9ecae1", "mid": "#4292c6", "high": "#08519c"}
for i, c in enumerate(cohorts):
    sub = d[d.cohort == c]
    for j, tert in enumerate(["low", "mid", "high"]):
        v = sub[sub.tertile == tert]["median_OS_days"].values
        if len(v):
            ax.bar(i + (j - 1) * width, float(v[0]), width=width, color=colors[tert],
                   label=tert if i == 0 else None)
    lr = sub["logrank_p"].iloc[0]
    ax.text(i, max(sub["median_OS_days"].max() * 1.02, 100), "log-rank p=%.1e" % lr, ha="center", fontsize=6)
    ntot = int(sub["n"].sum()); ev = int(sub["events"].sum())
    ax.text(i, max(sub["median_OS_days"].max() * 0.55, 60), "n=%d\nevents=%d" % (ntot, ev), ha="center", fontsize=5)
ax.set_xticks(range(len(cohorts)))
ax.set_xticklabels(cohorts)
ax.set_ylabel("Median OS (days)")
ax.set_title("Median OS by M_rel tertile (KM; >50% censored = not estimable)")
ax.legend(fontsize=6)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "stage6_km_median.png"), dpi=170)
plt.close(fig)
print("figures written")
