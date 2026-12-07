# -*- coding: utf-8 -*-
"""T4a：GSE131928 四状态 × M_rel 单细胞评分（AUCell + 平均秩）。

输入：
  04_results/tables/neftel_cell_states_v2.csv（24,131 细胞状态）
  01_data/downloads/GSM3828672_Smartseq2_GBM_IDHwt_processed_TPM.tsv.gz
  01_data/downloads/GSM3828673_10X_GBM_IDHwt_processed_TPM.tsv.gz
  04_results/tables/module_pdt_relative_human.csv / _nonk_human.csv / _human_one2one.csv
输出：
  04_results/tables/stage4_gse131928_state_scores.csv
  04_results/tables/stage4_gse131928_state_summary.csv
  04_results/logs/stage4_gse131928.json
"""
import gzip
import json
import os

import numpy as np
import pandas as pd
from scipy import sparse, stats

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
LOG = os.path.join(BASE, "04_results", "logs")
DL = os.path.join(BASE, "01_data", "downloads")

V2 = os.path.join(TAB, "neftel_cell_states_v2.csv")
TPM = {
    "Smartseq2": os.path.join(DL, "GSM3828672_Smartseq2_GBM_IDHwt_processed_TPM.tsv.gz"),
    "10X": os.path.join(DL, "GSM3828673_10X_GBM_IDHwt_processed_TPM.tsv.gz"),
}
META_S2 = os.path.join(DL, "scp393_manual", "IDHwt.GBM.Metadata.SS2.parsed.csv")
MODULES = {
    "M_rel": os.path.join(TAB, "module_pdt_relative_human.csv"),
    "M_rel_noNK": os.path.join(TAB, "module_pdt_relative_nonk_human.csv"),
    "M_rel_one2one": os.path.join(TAB, "module_pdt_relative_human_one2one.csv"),
}
TOP_FRAC = 0.05  # AUCell top 5% threshold


def load_sparse(path):
    data_parts, idx_parts, genes = [], [], []
    indptr = [0]
    with gzip.open(path, "rt", errors="replace") as fh:
        cells = fh.readline().rstrip("\n").split("\t")[1:]
        for line in fh:
            tab = line.find("\t")
            gene = line[:tab].strip()
            vec = np.fromstring(line[tab + 1:], sep="\t", dtype=np.float32)
            nz = np.flatnonzero(vec)
            if nz.size:
                data_parts.append(vec[nz])
                idx_parts.append(nz.astype(np.int32))
            indptr.append(indptr[-1] + nz.size)
            genes.append(gene.upper())
    data = np.concatenate(data_parts) if data_parts else np.array([], dtype=np.float32)
    indices = np.concatenate(idx_parts) if idx_parts else np.array([], dtype=np.int32)
    # 基因×细胞 CSR（行=基因），转置后得到 细胞×基因 CSR
    mat = sparse.csr_matrix((data, indices, np.array(indptr, dtype=np.int64)),
                            shape=(len(genes), len(cells)))
    return cells, genes, mat.T.tocsr()


def score_matrix(mat, n_genes, module_sets):
    """返回 {module: (rank_score, aucell_score)} 每细胞。"""
    indptr, indices, data = mat.indptr, mat.indices, mat.data
    ncells = len(indptr) - 1
    out = {m: (np.zeros(ncells, dtype=np.float32), np.zeros(ncells, dtype=np.float32)) for m in module_sets}
    in_mod = {}
    for m, idxs in module_sets.items():
        b = np.zeros(n_genes, dtype=bool)
        b[idxs] = True
        in_mod[m] = b
    t = max(1, int(TOP_FRAC * n_genes))
    for c in range(ncells):
        s, e = indptr[c], indptr[c + 1]
        if e <= s:
            continue
        idx = indices[s:e]
        val = data[s:e]
        order = np.argsort(-val, kind="mergesort")
        ranks = np.empty(len(idx), dtype=np.float32)
        ranks[order] = np.arange(1, len(idx) + 1, dtype=np.float32)
        for m, b in in_mod.items():
            mask = b[idx]
            r = ranks[mask]
            if r.size == 0:
                continue
            denom = max(1, n_genes - 1)
            out[m][0][c] = float(np.mean(1.0 - (r - 1.0) / denom))
            contrib = np.clip(t - r + 1.0, 0, None) / t
            out[m][1][c] = float(contrib.sum() / len(module_sets[m]))
    return out


def load_module_sets(genes):
    gi = {g: i for i, g in enumerate(genes)}
    sets = {}
    report = {}
    for name, path in MODULES.items():
        df = pd.read_csv(path)
        syms = sorted({str(s).strip().upper() for s in df["human_symbol"].dropna()})
        idxs = [gi[s] for s in syms if s in gi]
        sets[name] = np.array(sorted(set(idxs)), dtype=np.int32)
        report[name] = {"module_genes": len(syms), "found_in_tpm": len(set(idxs)),
                        "missing_symbols": len(syms) - len(set(idxs))}
    return sets, report


def cliff_delta(a, b):
    a, b = np.asarray(a), np.asarray(b)
    if len(a) == 0 or len(b) == 0:
        return None
    gt = sum((x > y) for x in a for y in b)
    lt = sum((x < y) for x in a for y in b)
    return round((gt - lt) / (len(a) * len(b)), 3)


def main():
    v2 = pd.read_csv(V2)
    # Sample 映射
    meta = pd.read_csv(META_S2)
    s2_sample = dict(zip(meta["NAME"], meta["Sample"]))
    all_scores = []
    module_reports = {}
    for ds, path in TPM.items():
        cells, genes, mat = load_sparse(path)
        sets, rep = load_module_sets(genes)
        module_reports[ds] = rep
        print(ds, "cells", len(cells), "genes", len(genes), "nnz", mat.nnz, flush=True)
        sc = score_matrix(mat, len(genes), sets)
        df = pd.DataFrame({"cell_id": cells, "dataset": ds})
        for m in MODULES:
            df[m + "_rank"] = sc[m][0]
            df[m + "_aucell"] = sc[m][1]
        all_scores.append(df)
        del mat
    scores = pd.concat(all_scores, ignore_index=True)
    scores["cell_id"] = scores["cell_id"].astype(str)
    v2["cell_id"] = v2["cell_id"].astype(str)
    df = v2.merge(scores, on=["cell_id", "dataset"], how="inner")
    assert len(df) == len(v2), (len(df), len(v2))

    def sample_of(row):
        if row["dataset"] == "Smartseq2":
            return s2_sample.get(row["cell_id"], str(row["cell_id"]).split("-")[0])
        return str(row["cell_id"]).split("_")[0]
    df["sample"] = df.apply(sample_of, axis=1)
    df.to_csv(os.path.join(TAB, "stage4_gse131928_state_scores.csv"), index=False, encoding="utf-8-sig")

    # 每状态汇总（细胞级中位）
    summary_rows = []
    for (ds, state), sub in df.groupby(["dataset", "state"]):
        rec = {"dataset": ds, "state": state, "n_cells": len(sub),
               "n_samples": sub["sample"].nunique()}
        for m in MODULES:
            for meth in ["rank", "aucell"]:
                rec["median_" + m + "_" + meth] = round(float(sub[m + "_" + meth].median()), 4)
        summary_rows.append(rec)
    summary = pd.DataFrame(summary_rows).sort_values(["dataset", "state"])
    summary.to_csv(os.path.join(TAB, "stage4_gse131928_state_summary.csv"), index=False, encoding="utf-8-sig")

    # 样本级比较（恶性 4 状态）
    out = {"inputs": {"v2": V2, "tpm": TPM, "modules": MODULES},
           "module_reports": module_reports,
           "summary": summary.to_dict(orient="records"),
           "comparisons": {}, "sensitivity": {}}
    MAL = ["MES", "AC", "OPC", "NPC"]
    for ds in TPM:
        sub = df[(df.dataset == ds) & (df["state"].isin(MAL))]
        samp = sub.groupby(["state", "sample"]).agg(
            n=("cell_id", "size"),
            rank=("M_rel_rank", "mean"),
            aucell=("M_rel_aucell", "mean")).reset_index()
        samp = samp[samp["n"] >= 5]
        groups_rank = [samp.loc[samp.state == s, "rank"].values for s in MAL if (samp.state == s).sum() >= 3]
        groups_auc = [samp.loc[samp.state == s, "aucell"].values for s in MAL if (samp.state == s).sum() >= 3]
        res = {"n_samples_per_state": samp.groupby("state").size().to_dict(),
               "median_rank_by_state": samp.groupby("state")["rank"].median().round(4).to_dict(),
               "median_aucell_by_state": samp.groupby("state")["aucell"].median().round(4).to_dict()}
        if len(groups_rank) >= 2:
            res["kruskal_rank_p"] = round(float(stats.kruskal(*groups_rank).pvalue), 4)
        if len(groups_auc) >= 2:
            res["kruskal_aucell_p"] = round(float(stats.kruskal(*groups_auc).pvalue), 4)
        # 成对：MES vs 其他
        pair = {}
        mes = samp[samp.state == "MES"]
        for s in ["AC", "OPC", "NPC"]:
            other = samp[samp.state == s]
            if len(mes) >= 3 and len(other) >= 3:
                pair["MES_vs_" + s] = {
                    "n": [len(mes), len(other)],
                    "median_rank": [round(float(mes["rank"].median()), 4), round(float(other["rank"].median()), 4)],
                    "delta_median": round(float(mes["rank"].median() - other["rank"].median()), 4),
                    "direction": "MES>other" if mes["rank"].median() > other["rank"].median() else "MES<other",
                    "wilcoxon_p": round(float(stats.mannwhitneyu(mes["rank"], other["rank"]).pvalue), 4),
                    "cliff_delta": cliff_delta(mes["rank"], other["rank"]),
                    "delta_aucell": round(float(mes["aucell"].median() - other["aucell"].median()), 4),
                }
        res["MES_vs_others"] = pair
        out["comparisons"][ds] = res

    # 敏感性：M_noNK / one2one（MES vs 其他，样本级 ANOVA/KW）
    for mod in ["M_rel_noNK", "M_rel_one2one"]:
        for ds in TPM:
            sub = df[(df.dataset == ds) & (df["state"].isin(MAL))]
            samp = sub.groupby(["state", "sample"]).agg(n=("cell_id", "size"),
                                                        rank=(mod + "_rank", "mean")).reset_index()
            samp = samp[samp["n"] >= 5]
            med = samp.groupby("state")["rank"].median().round(4).to_dict()
            key = "%s|%s" % (ds, mod)
            out["sensitivity"][key] = {"median_rank_by_state": med,
                                       "n_samples_per_state": samp.groupby("state").size().to_dict()}
            if ds == "Smartseq2" or ds == "10X":
                mes = samp[samp.state == "MES"]
                rest = samp[samp.state != "MES"]
                if len(mes) >= 3 and len(rest) >= 3:
                    out["sensitivity"][key]["MES_vs_rest"] = {
                        "delta_median": round(float(mes["rank"].median() - rest["rank"].median()), 4),
                        "direction": "MES>rest" if mes["rank"].median() > rest["rank"].median() else "MES<rest",
                        "p": round(float(stats.mannwhitneyu(mes["rank"], rest["rank"]).pvalue), 4),
                        "cliff_delta": cliff_delta(mes["rank"], rest["rank"]),
                    }

    out["sensitivity_note"] = "287 个名称差异细胞已在 v2 生成时用 BT85→MGH85 + 小写归一解决；v2 与 TPM 细胞 ID 100% 对齐（24,131），无细胞被排除。"
    json.dump(out, open(os.path.join(LOG, "stage4_gse131928.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1)[:3000])


if __name__ == "__main__":
    main()
