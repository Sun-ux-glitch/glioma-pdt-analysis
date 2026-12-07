# -*- coding: utf-8 -*-
"""Probe: adult atlas var 名称与 M_rel/M_rel_noNK 覆盖情况。"""
import h5py
import pandas as pd
import numpy as np

H5 = r"E:\glioma_pdt_analysis\01_data\cellxgene\diffuse_atlas.h5ad"
TAB = r"E:\glioma_pdt_analysis\04_results\tables"


def read_var_column(var, key):
    node = var[key]
    if isinstance(node, h5py.Group):
        cats = [c.decode() if isinstance(c, bytes) else str(c) for c in node["categories"][:]]
        codes = node["codes"][:]
        return [cats[int(c)] for c in codes]
    return [s.decode() if isinstance(s, bytes) else str(s) for s in node[:]]


with h5py.File(H5, "r") as h:
    var = h["var"]
    print("var keys:", list(var.keys()))
    symbols = read_var_column(var, "feature_name")
    ensg = read_var_column(var, "_index")
    print("n_genes", len(symbols))
    print("symbols sample:", symbols[:5])
    print("ensg sample:", ensg[:5])
    sym2i = {}
    for i, s in enumerate(symbols):
        sym2i.setdefault(s.upper(), i)
    ensg2i = {}
    for i, s in enumerate(ensg):
        ensg2i.setdefault(s.upper(), i)

for name, f in [("M_rel", "module_pdt_relative_human.csv"), ("M_rel_noNK", "module_pdt_relative_nonk_human.csv")]:
    df = pd.read_csv(TAB + "\\" + f)
    print("\n", name, "rows", len(df), "cols", list(df.columns))
    n_sym = sum(1 for s in df["human_symbol"].dropna().astype(str) if s.upper() in sym2i)
    n_ensg = sum(1 for s in df["human_ensg"].dropna().astype(str) if s.upper() in ensg2i)
    print("mapped by symbol:", n_sym, "/", df["human_symbol"].notna().sum())
    print("mapped by ensg:", n_ensg, "/", df["human_ensg"].notna().sum())
    miss = [s for s in df["human_symbol"].dropna().astype(str) if s.upper() not in sym2i][:10]
    print("symbol miss sample:", miss)
