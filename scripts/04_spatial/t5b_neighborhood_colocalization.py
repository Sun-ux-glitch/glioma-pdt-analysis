# -*- coding: utf-8 -*-
"""T5b: GSE237183 spatial neighbourhood enrichment + myeloid co-localisation.

Runs two M_rel versions per slice:
  raw      : T5a M_rel as given (average-rank module score)
  adjusted : M_rel residualised on log total counts (linear residual), because
             raw M_rel is strongly correlated with sequencing depth/cellularity

Inputs (T5a products):
  04_results/tables/stage5_spot_scores.csv
  04_results/tables/gse237183_sample_table.csv
  04_results/tables/module_pdt_relative_human.csv
  01_data/GSE237183_extracted/<GSM>_*_filtered_feature_bc_matrix.h5

Outputs:
  04_results/tables/stage5_neighborhood.csv
  04_results/tables/stage5_colocalization.csv
  04_results/logs/stage5_neighborhood.json
  05_docs/stage5_neighborhood.md

Design:
  * unit = patient (5 patients / 13 slices); slice & spot are nested repeats
  * per-slice KNN (k=6) on pixel coords, symmetric boolean adjacency
  * high = score >= slice Q3 ; low = score <= slice Q1 ; mid excluded from edge counts
  * observed HH/HL/LL edge counts vs 999 within-slice label permutations -> z, empirical p
  * myeloid score = mean per-spot z of log1p(CPM) for CD14 CD68 AIF1 ITGAM PTPRC LYZ
  * co-localisation: Spearman(M_rel, myeloid), Spearman(M_rel, neighbour-mean myeloid),
    delta myeloid (M_rel-high vs rest); 999 permutations
  * specificity: size-matched random-gene control score; log total counts confound check
  * patient aggregation: mean signed effect per patient; direction only
"""
import json
import os
import time

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.sparse import csr_matrix
from sklearn.neighbors import NearestNeighbors

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
LOG = os.path.join(BASE, "04_results", "logs")
DOC = os.path.join(BASE, "05_docs")
EXTRACT = os.path.join(BASE, "01_data", "GSE237183_extracted")

N_PERM = 999
K = 6
SEED = 20261206
MARKERS = ["CD14", "CD68", "AIF1", "ITGAM", "PTPRC", "LYZ"]
T0 = time.time()


def empirical_p(obs, perm, side="greater"):
    perm = np.asarray(perm, dtype=float)
    if side == "greater":
        return float((1 + np.sum(perm >= obs)) / (len(perm) + 1))
    return float((1 + np.sum(perm <= obs)) / (len(perm) + 1))


def z_stat(obs, perm):
    perm = np.asarray(perm, dtype=float)
    sd = perm.std(ddof=1)
    return 0.0 if sd == 0 else float((obs - perm.mean()) / sd)


def knn_adjacency(coords, k=K):
    n = coords.shape[0]
    nn = NearestNeighbors(n_neighbors=min(k + 1, n)).fit(coords)
    _, idx = nn.kneighbors(coords)
    rows = np.repeat(np.arange(n), idx.shape[1] - 1)
    cols = idx[:, 1:].reshape(-1)
    keep = rows != cols
    rows, cols = rows[keep], cols[keep]
    A = csr_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(n, n))
    return A.maximum(A.T).tocsr().astype(bool)


def rank_corr(x, y):
    if len(x) < 3:
        return float("nan")
    rx = pd.Series(x).rank().to_numpy()
    ry = pd.Series(y).rank().to_numpy()
    if rx.std() == 0 or ry.std() == 0:
        return 0.0
    return float(np.corrcoef(rx, ry)[0, 1])


def load_slice_scores(slice_id, rng, module_genes):
    """myeloid score, random-gene control score, log total counts, genes found."""
    matches = [f for f in os.listdir(EXTRACT)
               if f.startswith(slice_id) and f.endswith("_filtered_feature_bc_matrix.h5")]
    if not matches:
        return None, None, None, [], 0
    adata = sc.read_10x_h5(os.path.join(EXTRACT, matches[0]))
    adata.var_names_make_unique()
    total = np.asarray(adata.X.sum(axis=1)).ravel().astype(float)
    total[total == 0] = 1.0

    def score_for(genes):
        sub = adata[:, genes].X
        X = sub.toarray() if sparse.issparse(sub) else np.asarray(sub, dtype=float)
        Xn = np.log1p(X / total[:, None] * 1e4)
        sd = Xn.std(axis=0)
        sd[sd == 0] = 1.0
        return pd.Series(((Xn - Xn.mean(axis=0)) / sd).mean(axis=1), index=adata.obs_names)

    found = [m for m in MARKERS if m in adata.var_names]
    my = score_for(found) if found else None
    excl = set(found) | set(module_genes or [])
    cand = [g for g in adata.var_names if g not in excl]
    n_ctrl = min(len(module_genes) if module_genes else 174, len(cand))
    ctrl_genes = list(rng.choice(cand, size=n_ctrl, replace=False)) if n_ctrl else []
    ctrl = score_for(ctrl_genes) if ctrl_genes else None
    return my, ctrl, pd.Series(np.log1p(total), index=adata.obs_names), found, n_ctrl


def neighbour_stats(mrel, A, rng):
    """HH/HL/LL edge-count enrichment vs 999 within-slice permutations."""
    n = len(mrel)
    q1, q3 = np.percentile(mrel, [25, 75])
    cls = np.where(mrel >= q3, 1, np.where(mrel <= q1, 2, 0))
    idx = np.where(cls > 0)[0]
    A_sub = A[idx][:, idx].astype(np.float32)
    c = cls[idx]
    n_edges = float(A_sub.sum() / 2)
    c1 = (c == 1).astype(np.float32)
    c2 = (c == 2).astype(np.float32)

    def counts(a, b):
        return (float(a @ (A_sub @ a)) / 2, float(a @ (A_sub @ b)), float(b @ (A_sub @ b)) / 2)

    hh, hl, ll = counts(c1, c2)
    ph, pl, pll = [], [], []
    for _ in range(N_PERM):
        perm = rng.permutation(c)
        a = (perm == 1).astype(np.float32)
        b = (perm == 2).astype(np.float32)
        x, y, z = counts(a, b)
        ph.append(x)
        pl.append(z)
        pll.append(y)
    return dict(
        q1=float(q1), q3=float(q3), n_classified=int(len(idx)),
        n_high=int((mrel >= q3).sum()), n_low=int((mrel <= q1).sum()), n_edges=n_edges,
        obs_HH=hh, obs_HL=hl, obs_LL=ll,
        exp_HH=float(np.mean(ph)), exp_LL=float(np.mean(pl)), exp_HL=float(np.mean(pll)),
        ratio_HH=hh / n_edges if n_edges else np.nan, ratio_HL=hl / n_edges if n_edges else np.nan,
        ratio_LL=ll / n_edges if n_edges else np.nan,
        exp_ratio_HH=float(np.mean(ph) / n_edges) if n_edges else np.nan,
        z_HH=z_stat(hh, ph), z_LL=z_stat(ll, pl), z_HL=z_stat(hl, pll),
        p_HH_enrich=empirical_p(hh, ph), p_HH_deplete=empirical_p(hh, ph, "less"),
        p_LL_enrich=empirical_p(ll, pl), p_HL_enrich=empirical_p(hl, pll),
        p_HL_deplete=empirical_p(hl, pll, "less"),
    )


def coloc_stats(mrel, my, ctrl, lc, A, rng):
    valid = my.notna().to_numpy() & lc.notna().to_numpy()
    if ctrl is not None:
        valid &= ctrl.notna().to_numpy()
    mrel_v = mrel[valid]
    my_v = my.to_numpy()[valid]
    lc_v = lc.to_numpy()[valid]
    ctrl_v = ctrl.to_numpy()[valid] if ctrl is not None else None
    A_v = A[valid][:, valid]
    deg = np.asarray(A_v.sum(axis=1)).ravel()
    deg[deg == 0] = 1
    A_norm = csr_matrix(A_v.multiply((1.0 / deg)[:, None]).astype(np.float64))
    nb_my = np.asarray(A_norm @ my_v).ravel()
    nb_mrel = np.asarray(A_norm @ mrel_v).ravel()
    nb_ctrl = np.asarray(A_norm @ ctrl_v).ravel() if ctrl_v is not None else None

    r_same = rank_corr(mrel_v, my_v)
    r_nb = rank_corr(mrel_v, nb_my)
    r_rev = rank_corr(my_v, nb_mrel)
    r_lc = rank_corr(mrel_v, lc_v)
    r_ctrl_nb = rank_corr(mrel_v, nb_ctrl) if nb_ctrl is not None else float("nan")

    high = mrel_v >= np.percentile(mrel_v, 75)
    delta = float(my_v[high].mean() - my_v[~high].mean()) if high.any() and (~high).any() else np.nan
    delta_ctrl = (float(ctrl_v[high].mean() - ctrl_v[~high].mean())
                  if (ctrl_v is not None and high.any() and (~high).any()) else np.nan)

    perm_same, perm_nb, perm_rev, perm_delta = [], [], [], []
    for _ in range(N_PERM):
        p = rng.permutation(mrel_v)
        perm_same.append(rank_corr(p, my_v))
        perm_nb.append(rank_corr(p, nb_my))
        perm_rev.append(rank_corr(my_v, np.asarray(A_norm @ p).ravel()))
        hi = p >= np.percentile(p, 75)
        perm_delta.append(float(my_v[hi].mean() - my_v[~hi].mean()))

    sd_my = my_v.std(ddof=1)
    return dict(
        n_valid=int(valid.sum()), spearman_same=r_same,
        p_same_perm=empirical_p(r_same, perm_same), spearman_neighbor=r_nb,
        p_neighbor_perm=empirical_p(r_nb, perm_nb), spearman_reverse=r_rev,
        p_reverse_perm=empirical_p(r_rev, perm_rev), spearman_mrel_logcounts=r_lc,
        spearman_neighbor_control=r_ctrl_nb,
        excess_neighbor=float(r_nb - r_ctrl_nb) if not np.isnan(r_ctrl_nb) else np.nan,
        delta_myeloid_highMrel=delta, delta_control_highMrel=delta_ctrl,
        cohens_d=float(delta / sd_my) if sd_my > 0 else np.nan,
        p_delta_perm=empirical_p(delta, perm_delta), n_high_valid=int(high.sum()),
    )


def agg(frame, col):
    out = {}
    for pat, d in frame.groupby("patient"):
        vals = d[col].astype(float)
        out[pat] = dict(n_slices=int(len(vals)), mean=float(vals.mean()), median=float(vals.median()),
                        n_positive=int((vals > 0).sum()), n_negative=int((vals < 0).sum()),
                        direction="+" if vals.mean() > 0 else "-")
    return out


def main():
    spots = pd.read_csv(os.path.join(TAB, "stage5_spot_scores.csv"))
    sample = pd.read_csv(os.path.join(TAB, "gse237183_sample_table.csv"))
    module = pd.read_csv(os.path.join(TAB, "module_pdt_relative_human.csv"))
    module_genes = [g.upper() for g in module["human_symbol"].dropna().tolist()]
    title = dict(zip(sample["GSM"], sample["sample_title"]))
    rng = np.random.default_rng(SEED)

    neigh_rows, coloc_rows = [], []
    slices = list(dict.fromkeys(spots["slice"]))
    for i, s in enumerate(slices, 1):
        sub = spots[spots["slice"] == s].copy()
        patient = sub["patient"].iloc[0]
        region = sub["region"].iloc[0]
        coords = sub[["x", "y"]].to_numpy(dtype=float)
        mrel = sub["M_rel"].to_numpy(dtype=float)
        A = knn_adjacency(coords)
        my, ctrl, lc, genes, n_ctrl = load_slice_scores(s, rng, module_genes)

        base = dict(slice=s, patient=patient, region=region, sample_title=title.get(s, ""),
                    n_spots=len(sub))
        r_raw = dict(base, version="raw")
        r_raw.update(neighbour_stats(mrel, A, rng))
        c_raw = dict(base, version="raw", n_markers_expected=len(MARKERS),
                     myeloid_genes=";".join(genes), n_markers_found=len(genes), control_genes=n_ctrl)
        if my is not None and lc is not None:
            c_raw.update(coloc_stats(mrel, my, ctrl, lc, A, rng))
        neigh_rows.append(r_raw)
        coloc_rows.append(c_raw)

        # count-adjusted M_rel (linear residual on log total counts, spot-level)
        r_adj = None
        c_adj = None
        if lc is not None:
            x = lc.to_numpy(dtype=float)
            y = mrel
            ok = np.isfinite(x) & np.isfinite(y)
            beta = np.polyfit(x[ok], y[ok], 1)
            mrel_adj = y - np.polyval(beta, x)
            r_adj = dict(base, version="count_adjusted")
            r_adj.update(neighbour_stats(mrel_adj, A, rng))
            c_adj = dict(base, version="count_adjusted", n_markers_expected=len(MARKERS),
                         myeloid_genes=";".join(genes), n_markers_found=len(genes), control_genes=n_ctrl)
            if my is not None:
                c_adj.update(coloc_stats(mrel_adj, my, ctrl, lc, A, rng))
            neigh_rows.append(r_adj)
            coloc_rows.append(c_adj)

        print(f"[{i}/{len(slices)}] {s}: raw z_HH={r_raw['z_HH']:+.1f} "
              f"r_nb={c_raw.get('spearman_neighbor', float('nan')):+.3f} "
              f"ctrl={c_raw.get('spearman_neighbor_control', float('nan')):+.3f} "
              f"| adj z_HH={(r_adj['z_HH'] if r_adj else float('nan')):+.1f} "
              f"r_nb_adj={(c_adj.get('spearman_neighbor', float('nan')) if c_adj else float('nan')):+.3f}",
              flush=True)

    neigh = pd.DataFrame(neigh_rows)
    coloc = pd.DataFrame(coloc_rows)
    neigh.to_csv(os.path.join(TAB, "stage5_neighborhood.csv"), index=False)
    coloc.to_csv(os.path.join(TAB, "stage5_colocalization.csv"), index=False)

    raw_n = neigh[neigh["version"] == "raw"]
    adj_n = neigh[neigh["version"] == "count_adjusted"]
    raw_c = coloc[coloc["version"] == "raw"]
    adj_c = coloc[coloc["version"] == "count_adjusted"]

    def block_n(df):
        return dict(
            n_slices_pos=int((df["z_HH"] > 0).sum()),
            n_slices_pos_p05=int(((df["z_HH"] > 0) & (df["p_HH_enrich"] < 0.05)).sum()),
            z_HH_range=[float(df["z_HH"].min()), float(df["z_HH"].max())],
            ratio_HH_mean=float(df["ratio_HH"].mean()),
            exp_ratio_HH_mean=float(df["exp_ratio_HH"].mean()),
            patients=agg(df, "z_HH"),
            n_patients_positive=int(sum(1 for v in agg(df, "z_HH").values() if v["direction"] == "+")),
        )

    def block_c(df):
        if not len(df):
            return {}
        nb = df["spearman_neighbor"].astype(float)
        ps = df["p_neighbor_perm"].astype(float)
        return dict(
            patients_neighbor=agg(df, "spearman_neighbor"),
            patients_same=agg(df, "spearman_same"),
            patients_excess=agg(df, "excess_neighbor"),
            n_patients_neighbor_positive=int(sum(1 for v in agg(df, "spearman_neighbor").values()
                                                 if v["direction"] == "+")),
            n_slices_neighbor_positive=int((nb > 0).sum()),
            n_slices_neighbor_p05=int(((nb > 0) & (ps < 0.05)).sum()),
            spearman_same_range=[float(df["spearman_same"].min()), float(df["spearman_same"].max())],
            spearman_neighbor_range=[float(nb.min()), float(nb.max())],
            spearman_control_range=[float(df["spearman_neighbor_control"].min()),
                                    float(df["spearman_neighbor_control"].max())],
            excess_range=[float(df["excess_neighbor"].min()), float(df["excess_neighbor"].max())],
            n_slices_neighbor_gt_control=int((df["excess_neighbor"] > 0).sum()),
            delta_myeloid_range=[float(df["delta_myeloid_highMrel"].min()),
                                 float(df["delta_myeloid_highMrel"].max())],
            delta_control_range=[float(df["delta_control_highMrel"].min()),
                                 float(df["delta_control_highMrel"].max())],
            n_slices_delta_positive=int((df["delta_myeloid_highMrel"] > 0).sum()),
            n_slices_delta_gt_control=int((df["delta_myeloid_highMrel"] > df["delta_control_highMrel"]).sum()),
            mean_delta_excess=float((df["delta_myeloid_highMrel"] - df["delta_control_highMrel"]).mean()),
            spearman_logcounts_range=[float(df["spearman_mrel_logcounts"].min()),
                                      float(df["spearman_mrel_logcounts"].max())],
        )

    region = {}
    for reg, d in raw_n.groupby("region"):
        region[reg] = dict(n_slices=int(len(d)), mean_z_HH=float(d["z_HH"].mean()),
                           mean_ratio_HH=float(d["ratio_HH"].mean()),
                           mean_ratio_LL=float(d["ratio_LL"].mean()))

    summary = dict(
        n_slices=int(raw_n.shape[0]), n_spots=int(raw_n["n_spots"].sum()),
        n_patients=int(raw_n["patient"].nunique()), permutation=int(N_PERM), knn_k=K, seed=SEED,
        hh_enrichment_raw=block_n(raw_n), hh_enrichment_count_adjusted=block_n(adj_n),
        myeloid_coloc_raw=block_c(raw_c), myeloid_coloc_count_adjusted=block_c(adj_c),
        region_summary=region, elapsed_sec=round(time.time() - T0, 1),
    )
    os.makedirs(LOG, exist_ok=True)
    with open(os.path.join(LOG, "stage5_neighborhood.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, ensure_ascii=False, indent=1)
    write_doc(summary, raw_n, adj_n, raw_c, adj_c)


def write_doc(summary, raw_n, adj_n, raw_c, adj_c):
    hr, ha = summary["hh_enrichment_raw"], summary["hh_enrichment_count_adjusted"]
    cr, ca = summary["myeloid_coloc_raw"], summary["myeloid_coloc_count_adjusted"]
    L = []
    L.append("# Stage 5b：GSE237183 空间邻域富集与髓系共定位\n")
    L.append(f"- 范围：{summary['n_slices']} 张 IDH-wt 切片 / {summary['n_patients']} 位患者 / "
             f"{summary['n_spots']} 个 spot；KNN k={summary['knn_k']}；切片内标签置换 {summary['permutation']} 次；seed={summary['seed']}。")
    L.append("- 统计单位：患者（切片、spot 为患者内嵌套重复）；只报方向、z/比值与置换 p，不做跨患者显著性宣称。")
    L.append("- 两种 M_rel 版本：`raw`（T5a 原值）与 `count_adjusted`（对 log 总 counts 线性残差化）。\n")
    L.append("## 1. 邻域富集（M_rel 高/低四分位）\n")
    L.append(f"- raw：HH 富集 {hr['n_slices_pos']}/{summary['n_slices']} 张切片 z>0（{hr['n_slices_pos_p05']} 张 p<0.05），"
             f"z {hr['z_HH_range'][0]:.1f}~{hr['z_HH_range'][1]:.1f}，HH 边占比 {hr['ratio_HH_mean']:.3f} vs 期望 {hr['exp_ratio_HH_mean']:.3f}；"
             f"5 位患者方向为正 {hr['n_patients_positive']}/5。")
    L.append(f"- count_adjusted：HH 富集 {ha['n_slices_pos']}/{summary['n_slices']} 张切片 z>0（{ha['n_slices_pos_p05']} 张 p<0.05），"
             f"z {ha['z_HH_range'][0]:.1f}~{ha['z_HH_range'][1]:.1f}，HH 边占比 {ha['ratio_HH_mean']:.3f} vs 期望 {ha['exp_ratio_HH_mean']:.3f}；"
             f"5 位患者方向为正 {ha['n_patients_positive']}/5。\n")
    L.append("## 2. 髓系共定位（CD14/CD68/AIF1/ITGAM/PTPRC/LYZ）\n")
    if cr:
        L.append(f"- raw 邻域 Spearman(M_rel, 邻域平均 myeloid)：{cr['spearman_neighbor_range'][0]:+.3f}~{cr['spearman_neighbor_range'][1]:+.3f}；"
                 f"方向为正患者 {cr['n_patients_neighbor_positive']}/5；p<0.05 切片 {cr['n_slices_neighbor_p05']}/{summary['n_slices']}。")
        L.append(f"- raw 特异性对照（等大随机基因集）：{cr['spearman_control_range'][0]:+.3f}~{cr['spearman_control_range'][1]:+.3f}；"
                 f"M_rel 高于对照的切片 {cr['n_slices_neighbor_gt_control']}/{summary['n_slices']}；差值（excess）范围 {cr['excess_range'][0]:+.3f}~{cr['excess_range'][1]:+.3f}。")
        L.append(f"- raw M_rel 与 log 总 counts 的 Spearman：{cr['spearman_logcounts_range'][0]:+.3f}~{cr['spearman_logcounts_range'][1]:+.3f}（表达深度强混杂）。")
        L.append(f"- raw M_rel 高四分位 vs 其余 spot 的 myeloid 差值：{cr['delta_myeloid_range'][0]:+.3f}~{cr['delta_myeloid_range'][1]:+.3f}（正值切片 {cr['n_slices_delta_positive']}/{summary['n_slices']}）；等大随机基因集对照差值 {cr['delta_control_range'][0]:+.3f}~{cr['delta_control_range'][1]:+.3f}；M_rel 差值大于对照的切片 {cr['n_slices_delta_gt_control']}/{summary['n_slices']}（平均超出 {cr['mean_delta_excess']:+.3f}）。")
    if ca:
        L.append(f"- count_adjusted 邻域 Spearman：{ca['spearman_neighbor_range'][0]:+.3f}~{ca['spearman_neighbor_range'][1]:+.3f}；"
                 f"对照 {ca['spearman_control_range'][0]:+.3f}~{ca['spearman_control_range'][1]:+.3f}；"
                 f"高于对照切片 {ca['n_slices_neighbor_gt_control']}/{summary['n_slices']}；excess {ca['excess_range'][0]:+.3f}~{ca['excess_range'][1]:+.3f}。")
        L.append(f"- count_adjusted 高四分位 vs 其余 spot 的 myeloid 差值：{ca['delta_myeloid_range'][0]:+.3f}~{ca['delta_myeloid_range'][1]:+.3f}（正值切片 {ca['n_slices_delta_positive']}/{summary['n_slices']}）；对照 {ca['delta_control_range'][0]:+.3f}~{ca['delta_control_range'][1]:+.3f}；大于对照切片 {ca['n_slices_delta_gt_control']}/{summary['n_slices']}（平均超出 {ca['mean_delta_excess']:+.3f}）。")
    L.append("")
    L.append("## 3. 区域描述（描述性，不检验）\n")
    L.append("| region | n_slices | mean z_HH(raw) | mean HH ratio | mean LL ratio |")
    L.append("|---|---|---|---|---|")
    for reg, d in summary["region_summary"].items():
        L.append(f"| {reg} | {d['n_slices']} | {d['mean_z_HH']:+.2f} | {d['mean_ratio_HH']:.3f} | {d['mean_ratio_LL']:.3f} |")
    L.append("")
    L.append("## 4. 限制与结论边界\n")
    L.append("1. 切片内置换只检验“切片内空间结构”，不能外推到患者间差异；5 位患者不足以宣称组间显著。")
    L.append("2. Visium spot 为多细胞混合测量；邻接只是 spot 邻域，不能解释为细胞间直接接触或通讯。")
    L.append("3. myeloid 评分为 marker 平均表达（z 分数），受 spot 细胞密度、总 counts 与组织类型影响，不是细胞比例估计。")
    L.append("4. M_rel 为排序型评分，且与 log 总 counts 强相关；raw 结果不能排除“表达深度/组织密度”驱动，count_adjusted 为对应敏感性分析。")
    L.append("5. 对照解读：平滑的邻域相关（corr 与邻域平均 myeloid）raw/count_adjusted 均不优于等大随机基因集（excess 以负为主）；但“高四分位 vs 其余”的 myeloid 差值在多数切片大于对照——即存在弱的、方向一致的邻近信号，但不足以宣称 M_rel 特异的髓系共定位。")
    L.append("6. 区域比较为描述性（切片数少且与患者混杂），不用于推断区域效应。")
    L.append("7. 结论只到“空间邻近/共定位关联”，不支持因果或 PDT 体内效应。")
    os.makedirs(DOC, exist_ok=True)
    with open(os.path.join(DOC, "stage5_neighborhood.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
