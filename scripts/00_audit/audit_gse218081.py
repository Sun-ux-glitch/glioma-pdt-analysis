# -*- coding: utf-8 -*-
"""T3：GSE218081 审计（设计表、QC、PCA、样本相关性）。"""
import gzip
import json
import os

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA

DATA = r"E:\glioma_pdt_public_data\GSE218081\GSE218081_gene_count_matrix.txt.gz"
OUT_T = r"E:\glioma_pdt_analysis\04_results\tables"
OUT_L = r"E:\glioma_pdt_analysis\04_results\logs"
OUT_F = r"E:\glioma_pdt_analysis\04_results\figures"


def main():
    os.makedirs(OUT_T, exist_ok=True)
    os.makedirs(OUT_L, exist_ok=True)
    os.makedirs(OUT_F, exist_ok=True)
    with gzip.open(DATA, "rt") as fh:
        df = pd.read_csv(fh, sep="\t", index_col=0)
    design = []
    for col in df.columns:
        if col.startswith("DC") and col.endswith("_PS"):
            grp, rep = "DC+PS-PDT", col.replace("DC", "").replace("_PS", "")
        elif col.endswith("_MTX"):
            grp, rep = "DC+MTX", col.replace("DC", "").replace("_MTX", "")
        else:
            grp, rep = "DC", col.replace("DC", "")
        design.append({"matrix_column": col, "group": grp, "replicate": rep})
    design = pd.DataFrame(design)
    design.to_csv(os.path.join(OUT_T, "gse218081_sample_design.csv"), index=False, encoding="utf-8-sig")

    counts = df.astype(float)
    qc = pd.DataFrame({
        "sample": counts.columns,
        "library_size": counts.sum(axis=0).astype("int64").values,
        "genes_detected": (counts > 0).sum(axis=0).values,
        "zero_fraction": (counts == 0).mean(axis=0).round(4).values,
        "negative_values": (counts < 0).sum(axis=0).values,
        "non_integer_values": ((counts % 1) != 0).sum(axis=0).values,
    })
    qc.to_csv(os.path.join(OUT_T, "gse218081_qc.csv"), index=False, encoding="utf-8-sig")

    cpm = counts / counts.sum(axis=0) * 1e6
    logcpm = np.log2(cpm + 1)
    var = logcpm.var(axis=1)
    top = var.sort_values(ascending=False).head(2000).index
    X = logcpm.loc[top].T.values
    pca = PCA(n_components=3, random_state=42)
    scores = pca.fit_transform(X - X.mean(axis=0))
    pca_df = pd.DataFrame(scores, columns=["PC1", "PC2", "PC3"])
    pca_df.insert(0, "sample", logcpm.columns)
    pca_df.to_csv(os.path.join(OUT_T, "gse218081_pca.csv"), index=False, encoding="utf-8-sig")

    corr = np.corrcoef(logcpm.loc[top].T.values)
    corr_df = pd.DataFrame(corr, index=logcpm.columns, columns=logcpm.columns)
    corr_df.to_csv(os.path.join(OUT_T, "gse218081_correlation.csv"), encoding="utf-8-sig")

    # 图：PCA + 相关性
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    colors = {"DC": "#1f77b4", "DC+PS-PDT": "#d62728", "DC+MTX": "#2ca02c"}
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    for grp, sub in pca_df.groupby(design.set_index("matrix_column").loc[pca_df["sample"], "group"].values):
        axes[0].scatter(sub["PC1"], sub["PC2"], label=grp, color=colors.get(grp, "gray"), s=60)
    axes[0].set_xlabel("PC1 (%.1f%%)" % (100 * pca.explained_variance_ratio_[0]))
    axes[0].set_ylabel("PC2 (%.1f%%)" % (100 * pca.explained_variance_ratio_[1]))
    axes[0].set_title("GSE218081 samples (top 2000 variable genes)")
    axes[0].legend(frameon=False, fontsize=8)
    im = axes[1].imshow(corr, cmap="RdBu_r", vmin=0.9, vmax=1.0)
    axes[1].set_xticks(range(len(corr_df.columns)))
    axes[1].set_xticklabels(corr_df.columns, rotation=90, fontsize=7)
    axes[1].set_yticks(range(len(corr_df.index)))
    axes[1].set_yticklabels(corr_df.index, fontsize=7)
    axes[1].set_title("Sample correlation (log2 CPM)")
    fig.colorbar(im, ax=axes[1], fraction=0.046)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_F, "gse218081_qc_pca.png"), dpi=150)
    plt.close(fig)

    summary = {
        "n_genes": int(counts.shape[0]),
        "n_samples": int(counts.shape[1]),
        "columns": list(counts.columns),
        "duplicated_gene_names": int(counts.index.duplicated().sum()),
        "groups": design.groupby("group")["replicate"].count().to_dict(),
        "library_size_range": [int(qc.library_size.min()), int(qc.library_size.max())],
        "pca_explained": [round(float(v), 4) for v in pca.explained_variance_ratio_[:3]],
        "pca_pc1_group_separation": {
            "DC": [round(float(v), 2) for v in pca_df.loc[design.set_index("matrix_column").loc[pca_df["sample"], "group"].values == "DC", "PC1"]],
            "DC+PS-PDT": [round(float(v), 2) for v in pca_df.loc[design.set_index("matrix_column").loc[pca_df["sample"], "group"].values == "DC+PS-PDT", "PC1"]],
            "DC+MTX": [round(float(v), 2) for v in pca_df.loc[design.set_index("matrix_column").loc[pca_df["sample"], "group"].values == "DC+MTX", "PC1"]],
        },
        "correlation_min": round(float(corr.min()), 4),
        "correlation_max": round(float(corr.max()), 4),
    }
    json.dump(summary, open(os.path.join(OUT_L, "gse218081_audit.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    for k, v in summary.items():
        print(k, ":", v)
    print("written tables/logs/figures")


if __name__ == "__main__":
    main()
