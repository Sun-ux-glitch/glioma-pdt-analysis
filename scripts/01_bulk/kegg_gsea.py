# -*- coding: utf-8 -*-
"""Stage 2/3 修复：KEGG 通路 ORA + GSEA（离线构建基因集，不依赖 Enrichr）。

- 从 KEGG REST 构建 hsa 通路 → 基因符号集合（10–300 基因）
- 对 M_shared / M_shared_alt / M_rel / M_rel_noNK 做超几何 ORA（BH-FDR）
- 对 PS vs MTX 排序表做 prerank GSEA（gseapy，1000 次置换）
输出：04_results/tables/gsea_kegg_*.csv、04_results/logs/stage3_kegg_summary.json
"""
import json
import os
import re
from collections import defaultdict

import numpy as np
import pandas as pd
import requests
from scipy import stats

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
LOG = os.path.join(BASE, "04_results", "logs")
KEGG = "https://rest.kegg.jp"
PROXY = os.environ.get("GSEA_PROXY", "")
PROXIES = {"http": PROXY, "https": PROXY} if PROXY else None


def get(path):
    r = requests.get(KEGG + path, timeout=120, proxies=PROXIES)
    r.raise_for_status()
    return r.text


def build_kegg_sets():
    pathways = {}
    for line in get("/list/pathway/hsa").splitlines():
        if "\t" in line:
            pid, name = line.split("\t", 1)
            pathways[pid.replace("path:", "")] = re.sub(r"\s+-\s+Homo sapiens.*$", "", name)
    genes = {}
    for line in get("/list/hsa").splitlines():
        parts = line.split("\t")
        if len(parts) < 4:
            continue
        gid = parts[0].replace("hsa:", "")
        desc = parts[3]
        sym = desc.split(";")[0].split(",")[0].strip()
        if sym:
            genes[gid] = sym
    sets = defaultdict(set)
    for line in get("/link/hsa/pathway").splitlines():
        parts = line.split("\t")
        if len(parts) != 2:
            continue
        p, g = parts[0].replace("path:", ""), parts[1].replace("hsa:", "")
        if p in pathways and g in genes:
            sets[pathways[p]].add(genes[g])
    clean = {}
    import re as _re
    for k, v in sets.items():
        if not (10 <= len(v) <= 300):
            continue
        key = _re.sub(r"[^A-Za-z0-9 _-]", "_", k).strip()
        clean[key] = sorted(v)
    print("KEGG sets:", len(clean), flush=True)
    return clean


def bh(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for rank, idx in enumerate(order[::-1], start=1):
        prev = min(prev, p[idx] * n / (n - rank + 1))
        q[idx] = prev
    return q


def ora(module_genes, sets, universe):
    module = set(module_genes) & set(universe)
    n, N = len(module), len(universe)
    rows = []
    for name, genes in sets.items():
        s = set(genes) & set(universe)
        k = len(module & s)
        if k == 0:
            continue
        p = stats.hypergeom.sf(k - 1, N, len(s), n)
        rows.append({"pathway": name, "n_pathway": len(s), "n_module_in_pathway": k, "p": p})
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows)
    df["fdr"] = bh(df["p"].values)
    return df.sort_values("p")


def main():
    sets = build_kegg_sets()
    json.dump({k: len(v) for k, v in sets.items()},
              open(os.path.join(LOG, "stage3_kegg_sets_sizes.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    universe = sorted({g for v in sets.values() for g in v})
    summary = {"n_sets": len(sets), "universe": len(universe), "modules": {}}

    # ORA
    print("universe size", len(universe), flush=True)
    for name, fname in [("M_shared", "module_shared_human.csv"),
                        ("M_shared_alt", "module_shared_alt_human.csv"),
                        ("M_rel", "module_pdt_relative_human.csv"),
                        ("M_rel_noNK", "module_pdt_relative_nonk_human.csv")]:
        path = os.path.join(TAB, fname)
        df = pd.read_csv(path)
        genes = [g for g in df["human_symbol"].dropna().unique() if g]
        print(name, "genes", len(genes), "in universe", len(set(genes) & set(universe)), flush=True)
        res = ora(genes, sets, universe)
        if not res.empty:
            res.to_csv(os.path.join(TAB, "gsea_kegg_ORA_%s.csv" % name), index=False, encoding="utf-8-sig")
            summary["modules"][name] = {
                "n_genes": len(genes),
                "n_genes_in_universe": int(len(set(genes) & set(universe))),
                "top5": res.head(5)[["pathway", "n_module_in_pathway", "p", "fdr"]].to_dict(orient="records"),
            }
            print(name, "ORA top:", res.head(3)[["pathway", "p", "fdr"]].to_dict(orient="records"))
        else:
            summary["modules"][name] = {"n_genes": len(genes), "note": "no pathway hit"}

    # GSEA prerank：PS vs MTX，按 stat 排序；小鼠基因 → 人类符号（MGI）
    mgi_path = os.path.join(BASE, "01_data", "downloads", "HOM_MouseHumanSequence.rpt")
    mgi = pd.read_csv(mgi_path, sep="\t", dtype=str, low_memory=False)
    mgi = mgi[["DB Class Key", "NCBI Taxon ID", "Symbol"]].dropna()
    mouse = mgi[mgi["NCBI Taxon ID"] == "10090"][["DB Class Key", "Symbol"]].rename(columns={"Symbol": "mouse"})
    human = mgi[mgi["NCBI Taxon ID"] == "9606"][["DB Class Key", "Symbol"]].rename(columns={"Symbol": "human"})
    m2h = mouse.merge(human, on="DB Class Key").groupby("mouse")["human"].apply(lambda s: sorted(set(s))[0]).to_dict()

    de = pd.read_csv(os.path.join(TAB, "deseq2_full_PS_vs_MTX.csv"), index_col=0)
    de = de.dropna(subset=["stat"])
    ranked = {}
    for g, row in de.iterrows():
        h = m2h.get(g)
        if not h:
            continue
        v = float(row["stat"])
        if h not in ranked or abs(v) > abs(ranked[h]):
            ranked[h] = v
    rk = pd.Series(ranked).sort_values(ascending=False)
    print("ranked genes:", len(rk))
    rk.to_csv(os.path.join(TAB, "ranked_PS_vs_MTX_human_symbols.csv"), header=["stat"], encoding="utf-8-sig")

    import gseapy as gp
    pre = gp.prerank(rnk=rk, gene_sets=sets, min_size=10, max_size=300, permutation_num=1000,
                     seed=42, threads=4, no_plot=True, verbose=False)
    res = pre.res2d.copy()
    res.to_csv(os.path.join(TAB, "gsea_kegg_prerank_PS_vs_MTX.csv"), index=False, encoding="utf-8-sig")
    res["FDR q-val"] = pd.to_numeric(res["FDR q-val"], errors="coerce")
    top = res.sort_values("FDR q-val").head(10)[["Term", "NES", "FDR q-val"]].to_dict(orient="records")
    summary["prerank_PS_vs_MTX"] = {"n_sets": len(sets), "n_genes_ranked": int(len(rk)), "top10": top}
    json.dump(summary, open(os.path.join(LOG, "stage3_kegg_summary.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False, indent=1)[:1500])


if __name__ == "__main__":
    main()
