# -*- coding: utf-8 -*-
"""Stage 3（修复版）：MGI 同源映射 + 覆盖清单 + 一对多/去重记录。

输入：module_shared.csv、module_shared_alt_intersect120.csv、module_pdt_relative.csv、module_pdt_relative_noNK.csv
输出：
  ortholog_map_*.csv（含 ENSG 与 mapping 类型）
  module_*_human.csv（主模块：每小鼠基因取一个人类基因）
  module_*_human_one2one.csv（仅一对一敏感性）
  module_coverage_missing.csv（人类基因不在 GSE197543 矩阵中的清单）
  stage3_ortholog_summary.json（含 MGI 文件 sha256/日期、计数口径）
"""
import hashlib
import json
import os
import time

import pandas as pd
import requests

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
LOG = os.path.join(BASE, "04_results", "logs")
MGI = os.path.join(BASE, "01_data", "downloads", "HOM_MouseHumanSequence.rpt")
UMI = r"E:\glioma_pdt_public_data\GSE197543\GSE197543_UMIsMatrix.txt.gz"
REST = "https://rest.ensembl.org"
PROXY = os.environ.get("GSEA_PROXY", "")
PROXIES = {"http": PROXY, "https": PROXY} if PROXY else None

MODULES = [
    ("M_shared", "module_shared.csv"),
    ("M_shared_alt", "module_shared_alt_intersect120.csv"),
    ("M_rel", "module_pdt_relative.csv"),
    ("M_rel_noNK", "module_pdt_relative_noNK.csv"),
]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(1 << 22)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def parse_mgi():
    df = pd.read_csv(MGI, sep="\t", dtype=str, low_memory=False)
    df = df[["DB Class Key", "NCBI Taxon ID", "Symbol"]].dropna()
    mouse = df[df["NCBI Taxon ID"] == "10090"][["DB Class Key", "Symbol"]].rename(columns={"Symbol": "mouse"})
    human = df[df["NCBI Taxon ID"] == "9606"][["DB Class Key", "Symbol"]].rename(columns={"Symbol": "human"})
    merged = mouse.merge(human, on="DB Class Key", how="inner")
    mapping = {}
    for m, sub in merged.groupby("mouse"):
        mapping[m] = sorted(set(sub["human"]))
    return mapping


def ensg_lookup(symbols, chunk=100):
    out = {}
    for i in range(0, len(symbols), chunk):
        part = symbols[i:i + chunk]
        for attempt in range(3):
            try:
                r = requests.post(REST + "/lookup/symbol/homo_sapiens", json={"symbols": part},
                                  headers={"Content-Type": "application/json", "Accept": "application/json"},
                                  timeout=90, proxies=PROXIES)
                if r.status_code != 200:
                    time.sleep(2)
                    continue
                for sym, rec in r.json().items():
                    if isinstance(rec, dict) and rec.get("id"):
                        out[sym] = rec["id"].split(".")[0]
                break
            except Exception:  # noqa: BLE001
                time.sleep(2)
        time.sleep(0.3)
    return out


def matrix_genes():
    ids = []
    import gzip
    with gzip.open(UMI, "rt", encoding="utf-8", errors="replace") as fh:
        fh.readline()
        for line in fh:
            ids.append(line[:line.find("\t")].strip())
    return set(ids)


def main():
    mgi = parse_mgi()
    mgenes = matrix_genes()
    modules = {name: list(pd.read_csv(os.path.join(TAB, f)).mouse_gene) for name, f in MODULES}
    all_human = sorted({h for genes in modules.values() for g in genes for h in mgi.get(g, [])})
    sym2ensg = ensg_lookup(all_human)
    summary = {
        "mgi_file": MGI,
        "mgi_bytes": os.path.getsize(MGI),
        "mgi_sha256": sha256(MGI),
        "mgi_source": "MGI HOM_MouseHumanSequence.rpt (downloaded 2026-12-06)",
        "modules": {},
    }
    coverage_rows = []
    for name, genes in modules.items():
        rows = []
        for g in genes:
            hs = mgi.get(g, [])
            if not hs:
                rows.append({"mouse_gene": g, "human_symbol": "", "human_ensg": "", "n_human": 0, "mapping": "none"})
                continue
            for h in hs:
                rows.append({"mouse_gene": g, "human_symbol": h, "human_ensg": sym2ensg.get(h, ""),
                             "n_human": len(hs), "mapping": "one2one" if len(hs) == 1 else "one2many"})
        df = pd.DataFrame(rows)
        df.to_csv(os.path.join(TAB, "ortholog_map_%s.csv" % name), index=False, encoding="utf-8-sig")
        with_ensg = set(df.loc[df.human_ensg != "", "mouse_gene"])
        primary = []
        for g in genes:
            sub = df[(df.mouse_gene == g) & (df.human_ensg != "")]
            if sub.empty:
                continue
            row = sub.sort_values(["n_human"]).iloc[0]
            primary.append({"mouse_gene": g, "human_symbol": row.human_symbol, "human_ensg": row.human_ensg,
                            "mapping": row.mapping})
        hdf = pd.DataFrame(primary).drop_duplicates(subset=["human_ensg"])
        tag = name.replace("M_shared", "shared").replace("M_rel", "pdt_relative").lower()
        hdf.to_csv(os.path.join(TAB, "module_%s_human.csv" % tag), index=False, encoding="utf-8-sig")
        one = hdf[hdf.mapping == "one2one"]
        one.to_csv(os.path.join(TAB, "module_%s_human_one2one.csv" % tag), index=False, encoding="utf-8-sig")
        # 覆盖清单
        for _, r in hdf.iterrows():
            present = r.human_ensg in mgenes
            if not present:
                coverage_rows.append({"module": name, "mouse_gene": r.mouse_gene, "human_symbol": r.human_symbol,
                                      "human_ensg": r.human_ensg, "in_gse197543_matrix": False})
        summary["modules"][name] = {
            "mouse_genes": len(genes),
            "with_human_symbol": int(df.loc[df.human_symbol != "", "mouse_gene"].nunique()),
            "with_ensg": int(len(with_ensg)),
            "one2one": int(df.loc[df.mapping == "one2one", "mouse_gene"].nunique()),
            "one2many_only": int(df.loc[df.mapping == "one2many", "mouse_gene"].nunique()),
            "no_human": int(df.loc[df.mapping == "none", "mouse_gene"].nunique()),
            "human_module_genes": int(len(hdf)),
            "human_module_one2one": int(len(one)),
            "in_matrix": int(sum(1 for _, r in hdf.iterrows() if r.human_ensg in mgenes)),
            "mapped_ensg_folded": int(len(with_ensg) - hdf.human_ensg.nunique()),
        }
    pd.DataFrame(coverage_rows).to_csv(os.path.join(TAB, "module_coverage_missing.csv"),
                                       index=False, encoding="utf-8-sig")
    json.dump(summary, open(os.path.join(LOG, "stage3_ortholog_summary.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()

