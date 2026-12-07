# -*- coding: utf-8 -*-
"""Stage 3（修订版）：用 MGI 同源表做小鼠→人映射，再用 Ensembl 批量查 human ENSG。

替代逐基因 Ensembl REST 查询（直连单请求 ~5.5s，309 基因太慢）。
输入：01_data/downloads/HOM_MouseHumanSequence.rpt（15,098,936 bytes，完整）
输出：ortholog_map_*.csv、module_*_human.csv、stage3_ortholog_summary.json
"""
import json
import os
import time

import pandas as pd
import requests

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
LOG = os.path.join(BASE, "04_results", "logs")
MGI = os.path.join(BASE, "01_data", "downloads", "HOM_MouseHumanSequence.rpt")
REST = "https://rest.ensembl.org"
PROXIES = {"http": "http://127.0.0.1:7897", "https": "http://127.0.0.1:7897"}


def parse_mgi():
    df = pd.read_csv(MGI, sep="\t", dtype=str, low_memory=False)
    df = df[["DB Class Key", "NCBI Taxon ID", "Symbol"]].dropna()
    mouse = df[df["NCBI Taxon ID"] == "10090"][["DB Class Key", "Symbol"]].rename(columns={"Symbol": "mouse"})
    human = df[df["NCBI Taxon ID"] == "9606"][["DB Class Key", "Symbol"]].rename(columns={"Symbol": "human"})
    merged = mouse.merge(human, on="DB Class Key", how="inner")
    mapping = {}
    for m, sub in merged.groupby("mouse"):
        mapping[m] = sorted(set(sub["human"]))
    print("MGI groups:", df["DB Class Key"].nunique(), "mouse genes:", len(mapping))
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
                    print("lookup status", r.status_code, r.text[:120])
                    time.sleep(2)
                    continue
                js = r.json()
                for sym, rec in js.items():
                    if isinstance(rec, dict) and rec.get("id"):
                        out[sym] = rec["id"].split(".")[0]
                break
            except Exception as exc:  # noqa: BLE001
                print("lookup err", exc)
                time.sleep(2)
        time.sleep(0.3)
    return out


def main():
    mgi = parse_mgi()
    modules = {}
    for name, fname in [("M_shared", "module_shared.csv"), ("M_rel", "module_pdt_relative.csv")]:
        modules[name] = list(pd.read_csv(os.path.join(TAB, fname))["mouse_gene"])
    all_human = sorted({h for m in modules.values() for g in m for h in mgi.get(g, [])})
    print("human symbols to look up:", len(all_human))
    sym2ensg = ensg_lookup(all_human)
    print("ENSG found:", len(sym2ensg), "/", len(all_human))

    summary = {}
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
        # 人类模块（每个小鼠基因取一个 human：一对一优先，多对多取第一个有 ENSG 的）
        primary = []
        seen = set()
        for g in genes:
            sub = df[df.mouse_gene == g]
            ok = sub[sub.human_ensg != ""]
            if ok.empty:
                continue
            row = ok.sort_values(["n_human"]).iloc[0]
            primary.append({"mouse_gene": g, "human_symbol": row.human_symbol, "human_ensg": row.human_ensg,
                            "mapping": row.mapping})
        hdf = pd.DataFrame(primary).drop_duplicates(subset=["human_ensg"])
        hdf.to_csv(os.path.join(TAB, "module_%s_human.csv" % ("shared" if name == "M_shared" else "pdt_relative")),
                   index=False, encoding="utf-8-sig")
        summary[name] = {
            "mouse_genes": len(genes),
            "with_human": int(df.loc[df.human_ensg != "", "mouse_gene"].nunique()),
            "one2one": int(df.loc[df.mapping == "one2one", "mouse_gene"].nunique()),
            "one2many_only": int(df.loc[df.mapping == "one2many", "mouse_gene"].nunique()),
            "no_human": int(df.loc[df.mapping == "none", "mouse_gene"].nunique()),
            "human_module_genes": int(len(hdf)),
            "human_ensg_unique": int(hdf.human_ensg.nunique()),
        }
    json.dump(summary, open(os.path.join(LOG, "stage3_ortholog_summary.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
