# -*- coding: utf-8 -*-
"""检查本地 h5ad 的 var / X 结构，并找出基因符号列。"""
import sys

import h5py


def main(path):
    with h5py.File(path, "r") as h:
        print("keys:", list(h.keys()))
        x = h["X"]
        print("X class:", type(x).__name__)
        if isinstance(x, h5py.Group):
            print("X attrs:", dict(x.attrs))
            print("X datasets:", list(x.keys()))
        else:
            print("X dense shape:", x.shape, x.dtype)
        print("\nvar keys:", list(h["var"].keys()))
        for k in h["var"].keys():
            node = h["var"][k]
            if isinstance(node, h5py.Dataset):
                print(" var", k, node.shape, node.dtype, ("example=%r" % (node[:3],)))
        if "raw" in h and isinstance(h["raw"], h5py.Group):
            print("\nraw keys:", list(h["raw"].keys()))
            if "var" in h["raw"]:
                for k in h["raw"]["var"].keys():
                    node = h["raw"]["var"][k]
                    print(" raw.var", k, node.shape, node.dtype)
                    if k == "_index":
                        print("  first:", [x.decode() if isinstance(x, bytes) else x for x in node[:5]])
        # 找带基因符号的字符串列
        for grp_name, grp in (("var", h["var"]), ("raw.var", h["raw"]["var"] if "raw" in h and "var" in h["raw"] else None)):
            if grp is None:
                continue
            for k in grp.keys():
                node = grp[k]
                if isinstance(node, h5py.Dataset) and len(node.shape) == 1 and node.dtype.kind in ("S", "O"):
                    vals = [v.decode() if isinstance(v, bytes) else str(v) for v in node[:5]]
                    if any(v and not v.startswith("ENSG") for v in vals):
                        print("symbol-like column:", grp_name, k, vals)


if __name__ == "__main__":
    main(sys.argv[1])
