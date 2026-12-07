# -*- coding: utf-8 -*-
"""Stage7 缺图：Figure 1 设计图、Figure 2c 模块热图、2d KEGG、Figure 5d 髓系共定位。"""
import gzip
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
FIG = os.path.join(BASE, "04_results", "figures")
DATA = r"E:\glioma_pdt_public_data\GSE218081\GSE218081_gene_count_matrix.txt.gz"
plt.rcParams.update({"font.size": 8})

# ---------- Figure 1: design flow ----------
fig, ax = plt.subplots(figsize=(9.2, 3.4))
ax.set_xlim(0, 10); ax.set_ylim(0, 3.6); ax.axis("off")


def box(x, y, w, h, text, fc="#e7f0fa"):
    ax.add_patch(plt.Rectangle((x, y), w, h, fc=fc, ec="#2c3e50", lw=1.2))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=7)


def arrow(x1, y1, x2, y2):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="->", lw=1.2, color="#2c3e50"))


box(0.2, 1.4, 2.2, 1.2, "Mouse GSE218081\nDC ± PS-PDT / MTX\n4 mice/group", "#fde0dd")
box(2.8, 1.4, 2.0, 1.2, "Modules\nM_shared (69)\nM_rel (240)", "#f7f7f7")
box(5.2, 1.4, 2.3, 1.2, "Human orthologs\n188 symbols / 174 genes\n146 in GSE197543", "#e5f5e0")
box(7.9, 2.1, 1.9, 1.0, "GSE197543\nmyeloid (5 pts)", "#deebf7")
box(7.9, 0.3, 1.9, 1.0, "Adult atlas\nDC (13 donors)", "#deebf7")
box(5.2, 3.0, 2.3, 0.5, "GSE131928 states (24,131 cells)", "#fff7bc")
box(5.2, -0.1, 2.3, 0.5, "GSE237183 spatial (13 slides)", "#fff7bc")
box(0.2, 0.0, 2.2, 0.9, "TCGA / CGGA\nclinical + OS", "#f1eef6")
arrow(2.4, 2.0, 2.8, 2.0); arrow(4.8, 2.0, 5.2, 2.0)
arrow(7.5, 2.4, 7.9, 2.6); arrow(7.5, 1.7, 7.9, 0.8)
arrow(7.5, 2.0, 7.5, 3.0); arrow(7.5, 1.5, 7.5, 0.4)
ax.text(5.0, 3.5, "Study design and analysis flow", ha="center", fontsize=9)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "stage7_fig1_design.png"), dpi=170, bbox_inches="tight")
plt.close(fig)

# ---------- Figure 2c: module heatmap ----------
counts = pd.read_csv(gzip.open(DATA, "rt"), sep="\t", index_col=0)
logcpm = np.log2(counts / counts.sum(axis=0) * 1e6 + 1)
ms = pd.read_csv(os.path.join(TAB, "module_shared.csv"))["mouse_gene"].tolist()
mr = pd.read_csv(os.path.join(TAB, "module_pdt_relative.csv"))["mouse_gene"].tolist()
top = []
for g in ms[:10] + [x for x in mr if x not in ms][:10]:
    if g in logcpm.index:
        top.append(g)
mat = logcpm.loc[top]
z = mat.sub(mat.mean(axis=1), axis=0).div(mat.std(axis=1).replace(0, 1), axis=0)
fig, ax = plt.subplots(figsize=(5.6, 4.2))
im = ax.imshow(z.values, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2)
ax.set_xticks(range(len(z.columns)))
ax.set_xticklabels(z.columns, rotation=90, fontsize=5)
ax.set_yticks(range(len(z.index)))
ax.set_yticklabels(z.index, fontsize=5)
ax.set_title("Module genes across GSE218081 samples\n(row z-score of log2 CPM)")
fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "stage2_module_heatmap.png"), dpi=170)
plt.close(fig)

# ---------- Figure 2d: KEGG ORA ----------
fig, axes = plt.subplots(1, 2, figsize=(10.2, 3.6))
for ax, name, title in [(axes[0], "M_shared", "M_shared KEGG ORA"), (axes[1], "M_rel", "M_rel KEGG ORA")]:
    p = os.path.join(TAB, "gsea_kegg_ORA_%s.csv" % name)
    d = pd.read_csv(p).head(8)
    ax.barh(range(len(d)), -np.log10(d["fdr"].clip(lower=1e-12)), color="#4292c6")
    ax.set_yticks(range(len(d)))
    ax.set_yticklabels(d["pathway"].str.slice(0, 46), fontsize=5)
    ax.set_xlabel("-log10 FDR")
    ax.set_title(title)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "stage2_kegg_bar.png"), dpi=170)
plt.close(fig)

# ---------- Figure 5d: myeloid colocalization ----------
co = pd.read_csv(os.path.join(TAB, "stage5_colocalization.csv"))
p = co.pivot_table(index="slice", columns="version", values="excess_neighbor")
q = co.pivot_table(index="slice", columns="version", values="delta_myeloid_highMrel")
fig, ax = plt.subplots(figsize=(7.4, 3.4))
x = np.arange(len(p))
ax.bar(x - 0.2, p["raw"], 0.4, color="#1f77b4", label="excess vs random set (raw)")
ax.bar(x + 0.2, p["count_adjusted"], 0.4, color="#ff7f0e", label="excess (count-adjusted)")
ax.axhline(0, color="gray", lw=0.8)
ax.set_xticks(x)
ax.set_xticklabels([s.replace("GSM", "") for s in p.index], rotation=90, fontsize=5)
ax.set_ylabel("M_rel excess over random gene set")
ax.set_title("Myeloid co-localization is not specific to M_rel (13 sections; 999 permutations; excess = M_rel − random set)")
ax.legend(fontsize=6)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "stage5_myeloid_coloc.png"), dpi=170)
plt.close(fig)
print("figures written")
