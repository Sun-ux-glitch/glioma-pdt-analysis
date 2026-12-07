# -*- coding: utf-8 -*-
"""Stage 3：人源数据（GSE197543）伪批量构建 + 4 种评分方法一致性。

INPUT:
  04_results/tables/module_shared_human.csv / module_pdt_relative_human.csv（Stage 3 映射产物）
  E:\glioma_pdt_public_data\GSE197543\GSE197543_UMIsMatrix.txt.gz
  04_results/tables/gse197543_colData_corrected.csv
输出：
  04_results/tables/gse197543_pseudobulk.csv
  04_results/tables/scoring_methods_pseudobulk.csv
  04_results/logs/stage3_scoring_summary.json
"""
import gzip
import json
import os
import time

import numpy as np
import pandas as pd

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
LOG = os.path.join(BASE, "04_results", "logs")
UMI = r"E:\glioma_pdt_public_data\GSE197543\GSE197543_UMIsMatrix.txt.gz"
COLDATA = os.path.join(TAB, "gse197543_colData_corrected.csv")
MIN_CELLS = 20


def build_groups():
    cd = pd.read_csv(COLDATA, dtype=str)
    cd["patient_id"] = cd["patient_id"].astype(str)
    cd["CellAnnotation"] = cd["CellAnnotation"].astype(str)
    cd["group"] = cd["patient_id"] + "|" + cd["CellAnnotation"]
    counts = cd["group"].value_counts()
    keep = counts[counts >= MIN_CELLS].index
    cd = cd[cd["group"].isin(keep)].reset_index(drop=True)
    groups = sorted(keep)
    gidx = {g: i for i, g in enumerate(groups)}
    codes = cd["group"].map(gidx).values
    meta = pd.DataFrame({"group": groups})
    meta["patient_id"] = [g.split("|")[0] for g in groups]
    meta["cell_type"] = [g.split("|")[1] for g in groups]
    meta["n_cells"] = [int((codes == i).sum()) for i in range(len(groups))]
    return cd, codes, groups, meta


def build_pseudobulk(codes, n_groups):
    rows = []
    genes = []
    t0 = time.time()
    with gzip.open(UMI, "rt", encoding="utf-8", errors="replace") as fh:
        fh.readline()  # barcodes
        for i, line in enumerate(fh):
            tab = line.find("\t")
            g = line[:tab].strip()
            vec = np.fromstring(line[tab + 1:], sep="\t")
            if len(vec) != len(codes):
                raise RuntimeError("length mismatch at %s: %d vs %d" % (g, len(vec), len(codes)))
            sums = np.bincount(codes, weights=vec, minlength=n_groups)
            rows.append(sums)
            genes.append(g)
            if (i + 1) % 3000 == 0:
                print("streamed", i + 1, "genes", round(time.time() - t0, 1), "s", flush=True)
    mat = np.vstack(rows)  # genes × groups
    print("pseudobulk built:", mat.shape, "in", round(time.time() - t0, 1), "s")
    return genes, mat


def main():
    os.makedirs(TAB, exist_ok=True)
    cd, codes, groups, meta = build_groups()
    print("groups:", len(groups), "cells used:", len(cd))
    pb_path = os.path.join(TAB, "gse197543_pseudobulk.csv")
    if os.path.exists(pb_path) and os.environ.get("REUSE_PB", "1") == "1":
        pb = pd.read_csv(pb_path, index_col=0)
        genes = list(pb.columns)
        mat = pb.values.T
        print("reused pseudobulk:", mat.shape)
    else:
        genes, mat = build_pseudobulk(codes, len(groups))
    # 组内均值（每格细胞数不同）；复用模式下已归一化
    if os.environ.get("REUSE_PB", "1") != "1" or not os.path.exists(pb_path):
        for j in range(len(groups)):
            mat[:, j] = mat[:, j] / max(1, int((codes == j).sum()))
        pb = pd.DataFrame(mat.T, index=groups, columns=genes)
        pb.to_csv(pb_path, encoding="utf-8-sig")
    meta.to_csv(os.path.join(TAB, "gse197543_pseudobulk_meta.csv"), index=False, encoding="utf-8-sig")

    # 模块人类 ENSG
    modules = {}
    for name, fname in [("M_shared", "module_shared_human.csv"), ("M_rel", "module_pdt_relative_human.csv")]:
        df = pd.read_csv(os.path.join(TAB, fname))
        modules[name] = [e for e in df["human_ensg"].dropna().unique() if e in pb.columns]
    print("module genes present:", {k: len(v) for k, v in modules.items()})

    # 评分
    import gseapy as gp
    import decoupler as dc
    results = {}
    mat_s = pb  # samples × genes
    for name, gset in modules.items():
        if len(gset) < 5:
            results[name] = {"note": "too few genes"}
            continue
        # ssGSEA (gseapy)
        ss = gp.ssgsea(data=mat_s.T, gene_sets={name: gset}, min_size=5, max_size=1000,
                       permutation_num=None, no_plot=True, verbose=False)
        ss_scores = ss.res2d.set_index("Name")["ES"].astype(float)
        # decoupler GSVA + 平均秩评分（伪批量适用的 rank-based）
        net = pd.DataFrame({"source": [name] * len(gset), "target": gset})
        acts = {}
        try:
            acts_df, _ = dc.mt.gsva(data=mat_s, net=net, tmin=5, verbose=False)
            acts["gsva"] = acts_df[name].astype(float) if name in acts_df.columns else None
        except Exception as exc:  # noqa: BLE001
            print(name, "gsva failed:", exc)
            acts["gsva"] = None
        # 平均秩评分：每样本基因排名 → 模块基因平均秩 → z-score
        ranks = mat_s.rank(axis=1, method="average")
        rank_score = ranks[gset].mean(axis=1)
        rank_score = (rank_score - rank_score.mean()) / max(1e-9, rank_score.std())
        scores = pd.DataFrame({"ssgsea": ss_scores, "rank": rank_score})
        for meth, s in acts.items():
            if s is not None:
                scores[meth] = s.reindex(scores.index)
        scores.to_csv(os.path.join(TAB, "scoring_methods_%s.csv" % name), encoding="utf-8-sig")
        # 一致性
        corr = scores.corr(method="spearman").round(3).to_dict()
        sign = {}
        cols = list(scores.columns)
        centered = scores - scores.mean()
        for i in range(len(cols)):
            for j in range(i + 1, len(cols)):
                a, b = cols[i], cols[j]
                sign["%s_vs_%s" % (a, b)] = round(float((np.sign(centered[a]) == np.sign(centered[b])).mean()), 3)
        results[name] = {"n_genes": len(gset), "n_samples": int(len(scores)),
                         "spearman": corr, "sign_concordance": sign,
                         "score_ranges": {c: [round(float(scores[c].min()), 3), round(float(scores[c].max()), 3)] for c in cols}}
    summary = {"groups": len(groups), "cells_used": int(len(cd)), "genes": int(mat.shape[0]),
               "min_cells_per_group": MIN_CELLS, "modules": results}
    json.dump(summary, open(os.path.join(LOG, "stage3_scoring_summary.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False, indent=1)[:2500])


if __name__ == "__main__":
    main()
