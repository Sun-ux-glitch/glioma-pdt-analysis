# -*- coding: utf-8 -*-
"""Stage 2（修复版）：从已保存 DESeq2 结果表构建模块，严格执行预注册规则。

规则（v1.3，见 analysis_plan.md）：
- M_shared（primary）：PS vs DC 与 MTX vs DC 各取 padj<0.1 且同向上调的前 120 个基因，再取交集；
  若交集 <30，则两对比改用 padj<0.2 重取并记录。
- M_shared_alt（敏感性）：先取两对比全部显著上调基因（padj<0.1）的交集，再按 max(padj) 取前 120。
- M_rel：PS vs MTX 中 padj<0.1 且 log2FC>1 的上调前 120 + log2FC<-1 的下调前 120。
- 敏感性：drop DC3 / drop DC3_PS 重算上述模块；NK 标记剔除版 M_rel（排除 Klrb1f/Klrd1/Klrk1/Klrb1c/Il18r1）。
- 模块文件均带 human_symbol_crude 列（大写近似，仅占位；正式映射由 MGI 流程给 ENSG）。
"""
import json
import os

import numpy as np
import pandas as pd

TAB = r"E:\glioma_pdt_analysis\04_results\tables"
LOG = r"E:\glioma_pdt_analysis\04_results\logs"

NK_MARKERS = {"Klrb1f", "Klrd1", "Klrk1", "Klrb1c", "Il18r1"}


def load(tag, contrast):
    return pd.read_csv(os.path.join(TAB, "deseq2_%s_%s.csv" % (tag, contrast)), index_col=0)


def pick(df, direction, qcut=0.1, n=120, lfc_min=None):
    d = df[df["padj"] < qcut]
    d = d[np.sign(d["log2FoldChange"]) == direction]
    if lfc_min is not None:
        d = d[d["log2FoldChange"].abs() > lfc_min]
    return d.reindex(d["padj"].sort_values().index).head(n)


def build(tag, prefix=""):
    ps_dc, mtx_dc, ps_mtx = load(tag, "PS_vs_DC"), load(tag, "MTX_vs_DC"), load(tag, "PS_vs_MTX")
    notes = {}
    up_ps = pick(ps_dc, 1)
    up_mtx = pick(mtx_dc, 1)
    shared = sorted(set(up_ps.index) & set(up_mtx.index))
    if len(shared) < 30:
        notes["M_shared_qcut_relaxed"] = True
        up_ps = pick(ps_dc, 1, qcut=0.2)
        up_mtx = pick(mtx_dc, 1, qcut=0.2)
        shared = sorted(set(up_ps.index) & set(up_mtx.index))
    shared_df = pd.DataFrame({
        "mouse_gene": shared,
        "human_symbol_crude": [g.upper() for g in shared],
        "log2FC_PS_vs_DC": [round(float(up_ps.loc[g, "log2FoldChange"]), 4) for g in shared],
        "log2FC_MTX_vs_DC": [round(float(up_mtx.loc[g, "log2FoldChange"]), 4) for g in shared],
        "padj_PS_vs_DC": [round(float(up_ps.loc[g, "padj"]), 5) for g in shared],
        "padj_MTX_vs_DC": [round(float(up_mtx.loc[g, "padj"]), 5) for g in shared],
    })
    # alt：交集后按 max(padj) 取前 120
    sig_ps = ps_dc[(ps_dc["padj"] < 0.1) & (ps_dc["log2FoldChange"] > 0)]
    sig_mtx = mtx_dc[(mtx_dc["padj"] < 0.1) & (mtx_dc["log2FoldChange"] > 0)]
    inter = sorted(set(sig_ps.index) & set(sig_mtx.index))
    if inter:
        tmp = pd.DataFrame({"gene": inter})
        tmp["maxq"] = [max(sig_ps.loc[g, "padj"], sig_mtx.loc[g, "padj"]) for g in inter]
        alt_genes = list(tmp.sort_values("maxq").head(120)["gene"])
    else:
        alt_genes = []
    alt_df = pd.DataFrame({"mouse_gene": alt_genes, "human_symbol_crude": [g.upper() for g in alt_genes]})
    # M_rel 严格 |log2FC|>1
    up = pick(ps_mtx, 1, lfc_min=1.0)
    dn = pick(ps_mtx, -1, lfc_min=1.0)
    rel = pd.concat([up, dn])
    assert (rel["log2FoldChange"].abs() > 1).all(), "M_rel contains |log2FC|<=1 genes"
    rel_df = pd.DataFrame({
        "mouse_gene": list(rel.index),
        "human_symbol_crude": [g.upper() for g in rel.index],
        "log2FC_PS_vs_MTX": rel["log2FoldChange"].round(4).values,
        "padj_PS_vs_MTX": rel["padj"].round(5).values,
        "direction": ["up" if v > 0 else "down" for v in rel["log2FoldChange"].values],
    })
    rel_nk = rel_df[~rel_df["mouse_gene"].isin(NK_MARKERS)]
    return shared_df, alt_df, rel_df, rel_nk, notes


def main():
    res = {}
    shared, alt, rel, rel_nk, notes = build("full")
    shared.to_csv(os.path.join(TAB, "module_shared.csv"), index=False, encoding="utf-8-sig")
    alt.to_csv(os.path.join(TAB, "module_shared_alt_intersect120.csv"), index=False, encoding="utf-8-sig")
    rel.to_csv(os.path.join(TAB, "module_pdt_relative.csv"), index=False, encoding="utf-8-sig")
    rel_nk.to_csv(os.path.join(TAB, "module_pdt_relative_noNK.csv"), index=False, encoding="utf-8-sig")
    res["full"] = {"M_shared": len(shared), "M_shared_alt": len(alt), "M_rel": len(rel),
                   "M_rel_noNK": len(rel_nk), "notes": notes}
    for tag, name in [("sens_no_DC3", "drop_DC3"), ("sens_no_DC3_PS", "drop_DC3_PS")]:
        s, a, r, rn, nt = build(tag)
        s.to_csv(os.path.join(TAB, "module_shared_%s.csv" % name), index=False, encoding="utf-8-sig")
        r.to_csv(os.path.join(TAB, "module_pdt_relative_%s.csv" % name), index=False, encoding="utf-8-sig")
        res[name] = {"M_shared": len(s), "M_rel": len(r),
                     "shared_overlap": round(len(set(shared.mouse_gene) & set(s.mouse_gene)) / max(1, len(shared)), 3),
                     "rel_overlap": round(len(set(rel.mouse_gene) & set(r.mouse_gene)) / max(1, len(rel)), 3),
                     "rel_all_abs_lfc_gt1": bool((r["log2FC_PS_vs_MTX"].abs() > 1).all())}
    res["rules"] = {
        "M_shared": "each contrast padj<0.1 same-direction top120, then intersect; if <30 relax to q<0.2",
        "M_shared_alt": "intersect all padj<0.1 same-direction genes, then top120 by max(padj)",
        "M_rel": "padj<0.1 and |log2FC|>1, top120 up + top120 down",
        "M_rel_noNK": "M_rel excluding NK markers: " + ", ".join(sorted(NK_MARKERS)),
        "data": "PyDESeq2 results tables in 04_results/tables/deseq2_*.csv",
    }
    json.dump(res, open(os.path.join(LOG, "stage2_modules_v2.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print(json.dumps(res, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
