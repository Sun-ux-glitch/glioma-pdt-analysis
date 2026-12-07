# -*- coding: utf-8 -*-
"""本地 h5ad 元数据检查：obs 列分布、DC 细胞数、供体覆盖、var 基因可用性。

用法: python inspect_h5ad.py <h5ad>
"""
import collections
import json
import sys

import h5py
import numpy as np


def read_col(group, key):
    node = group[key]
    if isinstance(node, h5py.Group):
        cats = [c.decode() if isinstance(c, bytes) else str(c) for c in node["categories"][:]]
        codes = node["codes"][:]
        return cats, codes
    arr = node[:]
    if arr.dtype.kind in ("S", "O"):
        vals = [x.decode() if isinstance(x, bytes) else str(x) for x in arr]
        cats = sorted(set(vals))
        lut = {c: i for i, c in enumerate(cats)}
        return cats, np.array([lut[v] for v in vals], dtype=np.int32)
    return None, arr


def main():
    path = sys.argv[1]
    with h5py.File(path, "r") as h:
        print("keys:", list(h.keys()))
        obs = h["obs"]
        keys = list(obs.keys())
        print("obs columns:", keys)
        n = len(obs[keys[0]])
        print("n_obs:", n)
        out = {"n_obs": int(n), "columns": {}}
        for k in keys:
            try:
                cats, codes = read_col(obs, k)
            except Exception as exc:  # noqa: BLE001
                print("  skip", k, exc)
                continue
            if cats is None:
                continue
            cnt = collections.Counter(codes.tolist())
            dist = {cats[i]: int(v) for i, v in cnt.most_common()}
            out["columns"][k] = {"cats": len(cats), "dist": dict(list(dist.items())[:40])}
            print("  %-16s cats=%-4d top=%s" % (k, len(cats), dict(list(dist.items())[:10])))
        # DC 专项
        if "cell_type" in obs:
            cats, codes = read_col(obs, "cell_type")
            dc = [i for i, c in enumerate(cats) if "dendritic" in c.lower()]
            n_dc = int(sum(1 for c in codes if int(c) in dc))
            print("\nDC labels:", [cats[i] for i in dc], "n_dc=", n_dc, "pct=%.3f%%" % (100.0 * n_dc / n))
            out["dc"] = {"labels": [cats[i] for i in dc], "n": n_dc}
            for k in ("donor_id", "sample", "disease", "tissue", "assay", "development_stage"):
                if k not in obs:
                    continue
                c2, k2 = read_col(obs, k)
                if c2 is None:
                    continue
                per = collections.Counter()
                for d, cc in zip(k2.tolist(), codes.tolist()):
                    if int(cc) in dc:
                        per[c2[int(d)]] += 1
                out["dc"]["by_" + k] = dict(sorted(per.items(), key=lambda kv: -kv[1]))
                print("DC by %s: %s" % (k, out["dc"]["by_" + k]))
        # var 基因
        if "var" in h and "_index" in h["var"]:
            genes = [g.decode() if isinstance(g, bytes) else str(g) for g in h["var"]["_index"][:]]
            print("\nvar genes:", len(genes), "example:", genes[:8])
            markers = ["CD1C", "CLEC9A", "LAMP3", "FCER1A", "ITGAX", "THBD", "XCR1", "CLEC4C",
                       "LILRA4", "HLA-DRA", "HLA-DPB1", "CD14", "FCGR3A", "LYZ", "CD68", "MRC1",
                       "CD83", "CCR7", "CD40", "BATF3", "IRF8", "SPIB", "TCF4", "IL6", "TGFB3", "IL23A"]
            present = [m for m in markers if m in genes]
            missing = [m for m in markers if m not in genes]
            print("markers present:", present)
            print("markers missing:", missing)
            out["n_genes"] = len(genes)
            out["markers_present"] = present
            out["markers_missing"] = missing
        # X 结构
        if "X" in h:
            x = h["X"]
            if isinstance(x, h5py.Group):
                print("\nX encoding:", x.attrs.get("encoding-type"), "shape:", x.attrs.get("shape"))
                out["X"] = {"encoding": str(x.attrs.get("encoding-type")), "shape": [int(v) for v in x.attrs.get("shape", [])]}
            else:
                print("\nX dense shape:", x.shape)
    print(json.dumps(out, ensure_ascii=False)[:2000])


if __name__ == "__main__":
    main()
