# -*- coding: utf-8 -*-
"""Stage 5 汇总图（修正列名/透视后）。"""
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

spots = pd.read_csv(os.path.join(TAB, "stage5_spot_scores.csv"))
moran = pd.read_csv(os.path.join(TAB, "stage5_moran.csv"))
nb = pd.read_csv(os.path.join(TAB, "stage5_neighborhood.csv"))
coloc = pd.read_csv(os.path.join(TAB, "stage5_colocalization.csv"))

# 透视邻域 z 与共定位 excess
nbz = nb.pivot_table(index="slice", columns="version", values="z_HH")
nbz = nbz.rename(columns={"raw": "HH_z_raw", "count_adjusted": "HH_z_adj"})
co = coloc.pivot_table(index="slice", columns="version", values=["excess_neighbor", "delta_myeloid_highMrel"])
co.columns = ["%s_%s" % (a, b) for a, b in co.columns]
m = moran.merge(nbz, left_on="slice", right_index=True, how="left").merge(co, left_on="slice", right_index=True, how="left")

# ---- Spatial maps ----
sel = ["GSM7596590", "GSM7596596", "GSM7596588"]  # bulk, T1, infiltrating
fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.8))
for ax, gsm in zip(axes, sel):
    d = spots[spots.slice == gsm]
    sc = ax.scatter(d["array_col"], -d["array_row"], c=d["M_rel"], s=5, cmap="viridis", vmin=0.35, vmax=0.75)
    row = moran[moran.slice == gsm].iloc[0]
    ax.set_title("%s\n%s | I=%.2f" % (gsm, row["region"], row["I_M_rel"]), fontsize=8)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
fig.colorbar(sc, ax=axes, fraction=0.025, pad=0.02, label="M_rel mean-rank score (0-1)")
fig.suptitle("GSE237183: M_rel spatial score (13 IDH-wt slides, 5 patients; 955-2,792 spots/slide)", fontsize=8)
fig.savefig(os.path.join(FIG, "stage5_spatial_maps.png"), dpi=170, bbox_inches="tight")
plt.close(fig)

# ---- Moran by slice ----
m = m.sort_values(["patient", "region"])
fig, ax = plt.subplots(figsize=(7.8, 4.3))
colors = {"bulk": "#1f77b4", "T1 contrast-enhancing": "#d62728", "infiltrating": "#2ca02c",
          "necrotic": "#9467bd", "unannotated": "gray"}
for i, (_, r) in enumerate(m.iterrows()):
    ax.scatter(r["I_M_rel"], i, color=colors.get(r["region"], "gray"), s=38, zorder=3)
    ax.hlines(i, 0, r["I_M_rel"], color="#cccccc", lw=1, zorder=1)
ax.set_yticks(range(len(m)))
ax.set_yticklabels([("%s %s" % (r["patient"], r["region"][:10])) for _, r in m.iterrows()], fontsize=6)
ax.set_xlabel("Moran's I (M_rel)")
ax.set_title("Spatial autocorrelation of M_rel (n=13 slides, 5 patients; all p_sim=0.001)")
ax.set_xlim(0, 1)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "stage5_moran_by_slice.png"), dpi=170)
plt.close(fig)

# ---- HH enrichment ----
if "HH_z_raw" in m.columns:
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.8))
    b = m.sort_values("HH_z_raw")
    axes[0].barh(range(len(b)), b["HH_z_raw"], color="#1f77b4")
    axes[0].set_yticks(range(len(b)))
    axes[0].set_yticklabels(b["slice"].str.replace("GSM7596", "G"), fontsize=5)
    axes[0].set_xlabel("HH enrichment z (raw; 999 perms)")
    axes[0].set_title("M_rel high-high neighborhood enrichment")
    if "HH_z_adj" in b.columns:
        axes[1].barh(range(len(b)), b["HH_z_adj"], color="#ff7f0e")
        axes[1].set_yticks(range(len(b)))
        axes[1].set_yticklabels(b["slice"].str.replace("GSM7596", "G"), fontsize=5)
        axes[1].set_xlabel("HH enrichment z (count-adjusted; 999 perms)")
        axes[1].set_title("After count adjustment")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "stage5_neighborhood.png"), dpi=170)
    plt.close(fig)

# ---- Summary table ----
summ = m[["slice", "patient", "region", "n_spots", "I_M_rel", "pval_sim_M_rel", "I_M_rel_noNK"]].copy()
for c in ["HH_z_raw", "HH_z_adj", "excess_neighbor_raw", "delta_myeloid_highMrel_raw"]:
    if c in m.columns:
        summ[c] = m[c]
summ.to_csv(os.path.join(TAB, "stage5_summary_metrics.csv"), index=False, encoding="utf-8-sig")
print("figures + summary written")
