# -*- coding: utf-8 -*-
"""Stage 3（修复版）：伪批量评分方法一致性（ssGSEA / GSVA / 平均秩）。

模块：M_shared、M_shared_alt、M_rel、M_rel_noNK，以及 one2one 敏感性版本。
输出：scoring_methods_<module>.csv、stage3_scoring_summary.json
"""
import hashlib
import json
import os

import numpy as np
import pandas as pd

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
LOG = os.path.join(BASE, "04_results", "logs")
PB = os.path.join(TAB, "gse197543_pseudobulk.csv")

MODULES = [
    ("M_shared", "module_shared_human.csv", "module_shared_human_one2one.csv"),
    ("M_shared_alt", "module_shared_alt_human.csv", "module_shared_alt_human_one2one.csv"),
    ("M_rel", "module_pdt_relative_human.csv", "module_pdt_relative_human_one2one.csv"),
    ("M_rel_noNK", "module_pdt_relative_nonk_human.csv", "module_pdt_relative_nonk_human_one2one.csv"),
]


def score_module(pb, gset):
    import gseapy as gp
    import decoupler as dc
    ss = gp.ssgsea(data=pb.T, gene_sets={"M": gset}, min_size=5, max_size=1000,
                   permutation_num=None, no_plot=True, verbose=False)
    ss_scores = ss.res2d.set_index("Name")["ES"].astype(float)
    net = pd.DataFrame({"source": ["M"] * len(gset), "target": gset})
    acts, _ = dc.mt.gsva(data=pb, net=net, tmin=5, verbose=False)
    gsva = acts["M"].astype(float)
    ranks = pb.rank(axis=1, method="average")
    rank = ranks[gset].mean(axis=1)
    rank = (rank - rank.mean()) / max(1e-9, rank.std())
    scores = pd.DataFrame({"ssgsea": ss_scores, "gsva": gsva, "rank": rank})
    corr = scores.corr(method="spearman").round(3)
    centered = scores - scores.mean()
    sign = {}
    cols = list(scores.columns)
    for i in range(len(cols)):
        for j in range(i + 1, len(cols)):
            a, b = cols[i], cols[j]
            sign["%s_vs_%s" % (a, b)] = round(float((np.sign(centered[a]) == np.sign(centered[b])).mean()), 3)
    return scores, corr.to_dict(), sign


def main():
    pb = pd.read_csv(PB, index_col=0)
    with open(PB, "rb") as fh:
        h = hashlib.sha256()
        while True:
            b = fh.read(1 << 22)
            if not b:
                break
            h.update(b)
    pb_hash = h.hexdigest()
    print("pseudobulk", pb.shape, "sha256", pb_hash[:16])
    summary = {"pseudobulk_shape": list(pb.shape), "pseudobulk_file": PB,
               "pseudobulk_sha256": pb_hash, "modules": {}}
    for name, fname, fname_one in MODULES:
        path = os.path.join(TAB, fname)
        if not os.path.exists(path):
            print("missing", path)
            continue
        df = pd.read_csv(path)
        gset = [e for e in df.human_ensg.dropna().unique() if e in pb.columns]
        if len(gset) < 5:
            summary["modules"][name] = {"note": "too few genes in matrix", "n": len(gset)}
            continue
        scores, corr, sign = score_module(pb, gset)
        scores.to_csv(os.path.join(TAB, "scoring_methods_%s.csv" % name), encoding="utf-8-sig")
        summary["modules"][name] = {
            "n_genes_module": int(len(df)),
            "n_genes_in_matrix": len(gset),
            "n_samples": int(len(scores)),
            "spearman": corr,
            "sign_concordance": sign,
        }
        # one2one 敏感性
        if os.path.exists(os.path.join(TAB, fname_one)):
            df1 = pd.read_csv(os.path.join(TAB, fname_one))
            g1 = [e for e in df1.human_ensg.dropna().unique() if e in pb.columns]
            if len(g1) >= 5:
                s1, c1, sg1 = score_module(pb, g1)
                s1.to_csv(os.path.join(TAB, "scoring_methods_%s_one2one.csv" % name), encoding="utf-8-sig")
                summary["modules"][name]["one2one"] = {
                    "n_genes_in_matrix": len(g1),
                    "spearman": c1,
                    "sign_concordance": sg1,
                }
        print(name, "genes", len(gset), "done")
    json.dump(summary, open(os.path.join(LOG, "stage3_scoring_summary.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False, indent=1)[:2000])


if __name__ == "__main__":
    main()
