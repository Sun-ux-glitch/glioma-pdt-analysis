# -*- coding: utf-8 -*-
"""从已保存的 DESeq2 结果表重建模块（修复 stage2 脚本中 modules() 覆盖写的问题）。

全量：Ps vs DC、MTX vs DC、PS vs MTX → M_shared / M_rel
敏感性：sens_no_DC3 / sens_no_DC3_PS → 对应模块，单独保存，不覆盖全量。
"""
import json
import os

import numpy as np
import pandas as pd

TAB = r"E:\glioma_pdt_analysis\04_results\tables"
LOG = r"E:\glioma_pdt_analysis\04_results\logs"


def load(tag, contrast):
    p = os.path.join(TAB, "deseq2_%s_%s.csv" % (tag, contrast))
    df = pd.read_csv(p, index_col=0)
    return df


def pick(df, direction, qcut=0.1, n=120):
    d = df[df["padj"] < qcut]
    d = d[np.sign(d["log2FoldChange"]) == direction]
    return d.reindex(d["padj"].sort_values().index).head(n)


def build(tag):
    ps_dc = load(tag, "PS_vs_DC")
    mtx_dc = load(tag, "MTX_vs_DC")
    ps_mtx = load(tag, "PS_vs_MTX")
    up_ps = pick(ps_dc, 1)
    up_mtx = pick(mtx_dc, 1)
    shared = sorted(set(up_ps.index) & set(up_mtx.index))
    rel = pd.concat([pick(ps_mtx, 1), pick(ps_mtx, -1)])
    shared_df = pd.DataFrame({
        "mouse_gene": shared,
        "log2FC_PS_vs_DC": [round(float(up_ps.loc[g, "log2FoldChange"]), 4) for g in shared],
        "log2FC_MTX_vs_DC": [round(float(up_mtx.loc[g, "log2FoldChange"]), 4) for g in shared],
        "padj_PS_vs_DC": [round(float(up_ps.loc[g, "padj"]), 5) for g in shared],
        "padj_MTX_vs_DC": [round(float(up_mtx.loc[g, "padj"]), 5) for g in shared],
    })
    rel_df = pd.DataFrame({
        "mouse_gene": list(rel.index),
        "log2FC_PS_vs_MTX": rel["log2FoldChange"].round(4).values,
        "padj_PS_vs_MTX": rel["padj"].round(5).values,
        "direction": ["up" if v > 0 else "down" for v in rel["log2FoldChange"].values],
    })
    return shared_df, rel_df


def main():
    shared_full, rel_full = build("full")
    shared_full.to_csv(os.path.join(TAB, "module_shared.csv"), index=False, encoding="utf-8-sig")
    rel_full.to_csv(os.path.join(TAB, "module_pdt_relative.csv"), index=False, encoding="utf-8-sig")
    res = {"full": {"M_shared": len(shared_full), "M_rel": len(rel_full)}, "sensitivity": {}}
    full_s, full_r = set(shared_full.mouse_gene), set(rel_full.mouse_gene)
    for tag, name in [("sens_no_DC3", "drop_DC3"), ("sens_no_DC3_PS", "drop_DC3_PS")]:
        try:
            s, r = build(tag)
        except Exception as exc:  # noqa: BLE001
            print("skip", tag, exc)
            continue
        s.to_csv(os.path.join(TAB, "module_shared_%s.csv" % name), index=False, encoding="utf-8-sig")
        r.to_csv(os.path.join(TAB, "module_pdt_relative_%s.csv" % name), index=False, encoding="utf-8-sig")
        res["sensitivity"][name] = {
            "M_shared": len(s), "M_rel": len(r),
            "shared_overlap": round(len(full_s & set(s.mouse_gene)) / max(1, len(full_s)), 3),
            "rel_overlap": round(len(full_r & set(r.mouse_gene)) / max(1, len(full_r)), 3),
        }
    json.dump(res, open(os.path.join(LOG, "stage2_modules_rebuilt.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print(json.dumps(res, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
