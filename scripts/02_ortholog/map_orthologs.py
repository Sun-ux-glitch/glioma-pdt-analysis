# -*- coding: utf-8 -*-
"""Stage 3：小鼠 → 人 正式同源映射（Ensembl REST）。

输入：04_results/tables/module_shared.csv、module_pdt_relative.csv（小鼠符号）
输出：
  04_results/tables/ortholog_map_M_shared.csv
  04_results/tables/ortholog_map_M_rel.csv
  04_results/tables/module_shared_human.csv
  04_results/tables/module_pdt_relative_human.csv
  04_results/logs/stage3_ortholog_summary.json
"""
import json
import os
import time

import pandas as pd
import requests

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
LOG = os.path.join(BASE, "04_results", "logs")
REST = "https://rest.ensembl.org"
HEADERS = {"Content-Type": "application/json", "Accept": "application/json"}


def get_json(url, params=None, tries=4):
    for attempt in range(tries):
        try:
            r = requests.get(url, params=params, headers=HEADERS, timeout=60)
            if r.status_code == 429:
                time.sleep(2 + attempt * 2)
                continue
            r.raise_for_status()
            return r.json()
        except Exception as exc:  # noqa: BLE001
            if attempt == tries - 1:
                print("FAIL", url, exc)
                return None
            time.sleep(1 + attempt)
    return None


def post_json(url, payload, tries=4):
    for attempt in range(tries):
        try:
            r = requests.post(url, json=payload, headers=HEADERS, timeout=90)
            if r.status_code == 429:
                time.sleep(2 + attempt * 2)
                continue
            r.raise_for_status()
            return r.json()
        except Exception as exc:  # noqa: BLE001
            if attempt == tries - 1:
                print("FAIL POST", url, exc)
                return None
            time.sleep(1 + attempt)
    return None


def map_gene(symbol):
    """返回 [(human_ensg, homology_type, perc_id), ...]"""
    js = get_json("%s/homology/symbol/mus_musculus/%s" % (REST, symbol),
                  params={"type": "orthologues", "content-type": "application/json"})
    if not js or not js.get("data"):
        return []
    out = []
    for hom in js["data"][0].get("homologies", []):
        if hom.get("target", {}).get("species") == "homo_sapiens":
            out.append((hom["target"]["id"], hom.get("type", ""), hom.get("target", {}).get("perc_id")))
    return out


def main():
    modules = {}
    for name, fname in [("M_shared", "module_shared.csv"), ("M_rel", "module_pdt_relative.csv")]:
        df = pd.read_csv(os.path.join(TAB, fname))
        modules[name] = list(df["mouse_gene"])
    print("modules:", {k: len(v) for k, v in modules.items()})

    mapping = {}
    for name, genes in modules.items():
        rows = []
        for i, g in enumerate(genes, 1):
            homs = map_gene(g)
            if not homs:
                rows.append({"mouse_gene": g, "human_ensg": "", "homology_type": "none", "perc_id": None})
            else:
                for ensg, htype, pid in homs:
                    rows.append({"mouse_gene": g, "human_ensg": ensg, "homology_type": htype, "perc_id": pid})
            time.sleep(0.08)
            if i % 50 == 0:
                print(name, i, "/", len(genes), flush=True)
        mapping[name] = pd.DataFrame(rows)

    # 批量获取人类符号
    all_ensg = sorted({e for df in mapping.values() for e in df["human_ensg"] if e})
    info = post_json(REST + "/lookup/id", {"ids": all_ensg}) or {}
    sym = {k: v.get("display_name", "") for k, v in info.items()}
    print("human IDs mapped:", len(sym), "/", len(all_ensg))

    summary = {}
    for name, df in mapping.items():
        df["human_symbol"] = df["human_ensg"].map(sym).fillna("")
        df.to_csv(os.path.join(TAB, "ortholog_map_%s.csv" % name), index=False, encoding="utf-8-sig")
        one2one = df[df.homology_type.str.startswith("ortholog_one2one") & (df.human_ensg != "")]
        one2many = df[df.homology_type.str.startswith("ortholog_one2many") & (df.human_ensg != "")]
        none = set(df.loc[df.homology_type == "none", "mouse_gene"])
        # 人类模块：一对一优先；再补充一对多（取 perc_id 最高）
        human_set = {}
        for _, r in one2one.iterrows():
            human_set.setdefault(r["mouse_gene"], []).append((r["human_ensg"], r["human_symbol"], "one2one", r["perc_id"]))
        for g, sub in one2many.groupby("mouse_gene"):
            if g in human_set:
                continue
            sub = sub.sort_values("perc_id", ascending=False)
            best = sub.iloc[0]
            human_set[g] = [(best["human_ensg"], best["human_symbol"], "one2many", best["perc_id"])]
        human_rows = []
        for g, vals in human_set.items():
            for ensg, hs, htype, pid in vals:
                human_rows.append({"mouse_gene": g, "human_ensg": ensg, "human_symbol": hs, "homology_type": htype, "perc_id": pid})
        hdf = pd.DataFrame(human_rows)
        hdf.to_csv(os.path.join(TAB, "module_%s_human.csv" % ("shared" if name == "M_shared" else "pdt_relative")),
                   index=False, encoding="utf-8-sig")
        summary[name] = {
            "mouse_genes": int(len(set(df["mouse_gene"]))),
            "with_human_ortholog": int(df.loc[df.human_ensg != "", "mouse_gene"].nunique()),
            "one2one": int(one2one["mouse_gene"].nunique()),
            "one2many_only": int(len(set(one2many["mouse_gene"]) - set(one2one["mouse_gene"]))),
            "no_ortholog": int(len(none)),
            "human_module_genes": int(hdf["mouse_gene"].nunique()),
            "human_ensg_unique": int(hdf["human_ensg"].nunique()),
        }
    json.dump(summary, open(os.path.join(LOG, "stage3_ortholog_summary.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
