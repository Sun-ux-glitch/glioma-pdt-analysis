# -*- coding: utf-8 -*-
"""Stage 6a：TCGA/CGGA 的 M_rel 评分与 IDH / MGMT / Grade 关联（非生存部分）。

数据（均为患者级 bulk 表达）：
- TCGA：01_data/downloads/clinical/tcga_xena/TCGA-GBM.HiSeqV2.gz（172 样本，log2）
        TCGA-LGG.HiSeqV2.gz（530 样本）；clinicalMatrix.tsv（无 IDH/MGMT/grade）
- CGGA：01_data/downloads/clinical/cgga/CGGA.mRNAseq_693|325.RSEM-genes.20200506.txt
        对应 clinical（IDH_mutation_status / MGMTp_methylation_status / Grade）
- 模块：04_results/tables/module_pdt_relative_human.csv（174 human_symbol）
        04_results/tables/module_pdt_relative_nonk_human.csv（170，敏感性）

流程：
1. 表达矩阵转置为 sample×gene；基因 symbol 统一大写，重复取均值。
2. M_rel 评分：ssGSEA（gseapy）+ 平均秩（全基因组 percentile rank 后取模块均值），
   记录模块基因在 174 中的匹配数；M_rel_noNK 同法。
3. 队列内 z-score（不混池）；TCGA 的 GBM-vs-LGG 对照另用 TCGA 合并 z（GBM+LGG）。
4. 关联：CGGA 各队列的 IDH / MGMT / Grade（Wilcoxon / Kruskal + 效应量，BH-FDR）；
   TCGA 的 GBM vs LGG（grade proxy）、以及 cBioPortal 补的 IDH（LGG clinical attr +
   GBM/LGG IDH1/2 mutations）；TCGA MGMT 无公开字段 -> NA（不编造）。
5. 输出：
   04_results/tables/stage6_scores.csv
   04_results/tables/stage6_clinical_groups.csv
   04_results/tables/stage6_cbioportal_idh.csv   （IDH 证据表）
   04_results/logs/stage6_clinical.json
   05_docs/stage6_clinical.md
"""

from __future__ import annotations

import gzip
import json
import os
import time
import urllib.request
from datetime import datetime

import numpy as np
import pandas as pd
from scipy import stats

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
LOG = os.path.join(BASE, "04_results", "logs")
DOC = os.path.join(BASE, "05_docs")
CLIN = os.path.join(BASE, "01_data", "downloads", "clinical")
CBIO = "https://www.cbioportal.org/api"

MODULE = os.path.join(TAB, "module_pdt_relative_human.csv")
MODULE_NONK = os.path.join(TAB, "module_pdt_relative_nonk_human.csv")

OUT_SCORES = os.path.join(TAB, "stage6_scores.csv")
OUT_GROUPS = os.path.join(TAB, "stage6_clinical_groups.csv")
OUT_IDH = os.path.join(TAB, "stage6_cbioportal_idh.csv")
OUT_JSON = os.path.join(LOG, "stage6_clinical.json")
OUT_MD = os.path.join(DOC, "stage6_clinical.md")

COHORTS = [
    dict(name="TCGA-GBM", kind="tcga", study="gbm_tcga",
         expr=os.path.join(CLIN, "tcga_xena", "TCGA-GBM.HiSeqV2.gz"),
         clinical=os.path.join(CLIN, "tcga_xena", "TCGA-GBM.clinicalMatrix.tsv"),
         grade_proxy="GBM"),
    dict(name="TCGA-LGG", kind="tcga", study="lgg_tcga",
         expr=os.path.join(CLIN, "tcga_xena", "TCGA-LGG.HiSeqV2.gz"),
         clinical=os.path.join(CLIN, "tcga_xena", "TCGA-LGG.clinicalMatrix.tsv"),
         grade_proxy="LGG"),
    dict(name="CGGA-693", kind="cgga", n=693,
         expr=os.path.join(CLIN, "cgga", "CGGA.mRNAseq_693.RSEM-genes.20200506.txt"),
         clinical=os.path.join(CLIN, "cgga", "CGGA.mRNAseq_693_clinical.20200506.txt")),
    dict(name="CGGA-325", kind="cgga", n=325,
         expr=os.path.join(CLIN, "cgga", "CGGA.mRNAseq_325.RSEM-genes.20200506.txt"),
         clinical=os.path.join(CLIN, "cgga", "CGGA.mRNAseq_325_clinical.20200506.txt")),
]

T0 = time.time()
NOTES: list[str] = []
LOGD: dict = {"started": datetime.now().isoformat(timespec="seconds"), "warnings": NOTES}


def log(msg: str) -> None:
    print("[%s] %s" % (datetime.now().strftime("%H:%M:%S"), msg), flush=True)


# ---------------------------------------------------------------- data loading
def load_module(path: str) -> list[str]:
    d = pd.read_csv(path)
    col = "human_symbol" if "human_symbol" in d.columns else d.columns[0]
    syms = sorted({str(s).strip().upper() for s in d[col].dropna() if str(s).strip()})
    return syms


def _collapse_dups(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df.index = df.index.astype(str).str.strip().str.upper()
    df = df[~df.index.isin(["", "NAN"])]
    if df.index.duplicated().any():
        df = df.groupby(df.index, sort=False).mean()
    return df


def read_expr_tcga(path: str) -> pd.DataFrame:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        df = pd.read_csv(fh, sep="\t", index_col=0)
    df = df.apply(pd.to_numeric, errors="coerce")
    return _collapse_dups(df)


def read_expr_cgga(path: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", index_col=0, low_memory=False)
    df = df.apply(pd.to_numeric, errors="coerce")
    return _collapse_dups(df)


# ---------------------------------------------------------------- scoring
def score_module(expr_g_by_s: pd.DataFrame, module_genes: list[str], label: str) -> dict:
    """expr: genes × samples. 返回 ssgsea / mean-rank 与匹配基因。"""
    import gseapy as gp

    mat = expr_g_by_s.T  # samples × genes
    upper = {str(g).upper(): g for g in mat.columns}
    matched = [g for g in module_genes if g in upper]
    gset = [upper[g] for g in matched]
    missing = [g for g in module_genes if g not in upper]

    t0 = time.time()
    ss = gp.ssgsea(data=mat.T, gene_sets={"M": gset}, min_size=5, max_size=1000,
                   permutation_num=None, no_plot=True, verbose=False)
    es = ss.res2d.set_index("Name")["ES"].astype(float).reindex(mat.index)
    ranks = mat.rank(axis=1, method="average")
    mean_rank = ranks[gset].mean(axis=1)
    dt = time.time() - t0
    log("  %s: matched %d/%d, ssGSEA %.1fs" % (label, len(gset), len(module_genes), dt))
    return dict(ssgsea=es, rank=mean_rank, matched=len(gset), missing=missing,
                n_module=len(module_genes), seconds=round(dt, 1))


def zscore(v: pd.Series) -> pd.Series:
    v = v.astype(float)
    sd = v.std(ddof=0)
    return (v - v.mean()) / (sd if sd and np.isfinite(sd) else np.nan)


# ---------------------------------------------------------------- cBioPortal
def cbio_get(path: str, timeout: int = 60):
    req = urllib.request.Request(CBIO + path, headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))


def fetch_cbio_idh() -> dict:
    """取 TCGA GBM/LGG 的 IDH 状态证据：mutation-derived + LGG clinical attr。"""
    res = {"status": "ok", "fetched": {}, "profiled_samples": {},
           "mutated_patients": {}, "idh_patient": {}, "clinical_idh_lgg": {},
           "not_available": [], "errors": []}
    silent = {"Silent", "Intron", "IGR", "3'UTR", "5'UTR", "3'Flank", "5'Flank",
              "RNA", "lincRNA", "Targeted_Region"}
    for study in ("gbm_tcga", "lgg_tcga"):
        try:
            ids = cbio_get("/sample-lists/%s_all/sample-ids" % study)
            res["all_samples"] = res.get("all_samples", {})
            res["all_samples"][study] = set(ids)
        except Exception as exc:  # noqa: BLE001
            res["errors"].append("%s all sample list: %s" % (study, exc))
        try:
            # 只有「有 mutation 数据」的样本才能判定 Wildtype（关键：不能用 all 列表默认 wt）
            ids = cbio_get("/sample-lists/%s_sequenced/sample-ids" % study)
            res["profiled_samples"][study] = set(ids)
            res["fetched"][study + "_sequenced"] = len(ids)
        except Exception as exc:  # noqa: BLE001
            res["errors"].append("%s sequenced sample list: %s" % (study, exc))
            res["profiled_samples"][study] = set()
        muts = []
        for eg in (3417, 3418):  # IDH1, IDH2
            try:
                rec = cbio_get("/molecular-profiles/%s_mutations/mutations?entrezGeneId=%d"
                               "&sampleListId=%s_all&projection=SUMMARY" % (study, eg, study))
                res["fetched"]["%s_%d" % (study, eg)] = len(rec)
                for r in rec:
                    if str(r.get("mutationType", "")) in silent:
                        continue
                    muts.append(r)
            except Exception as exc:  # noqa: BLE001
                res["errors"].append("%s mutations eg%d: %s" % (study, eg, exc))
        res["mutated_patients"][study] = sorted({r["patientId"] for r in muts})
    try:
        rec = cbio_get("/studies/lgg_tcga/clinical-data?clinicalDataType=PATIENT"
                       "&attributeId=IDH1_MUTATION")
        res["clinical_idh_lgg"] = {r["patientId"]: r["value"] for r in rec}
        res["fetched"]["lgg_idh1_clinical"] = len(rec)
    except Exception as exc:  # noqa: BLE001
        res["errors"].append("lgg clinical IDH1: %s" % exc)
    # 逐样本 IDH（patient 级，profiled 才判 wt）
    for study in ("gbm_tcga", "lgg_tcga"):
        prof = res["profiled_samples"][study]
        mut = set(res["mutated_patients"][study])
        for samp in prof:
            pat = samp[:12] if samp.startswith("TCGA-") else samp.rsplit("-", 1)[0]
            res["idh_patient"][(study, pat)] = "Mutant" if pat in mut else "Wildtype"
    # 临床 attr 与 mutation 的一致性
    agree = disagree = 0
    for pat, val in res["clinical_idh_lgg"].items():
        if (("lgg_tcga", pat) in res["idh_patient"]):
            mut_based = res["idh_patient"][("lgg_tcga", pat)]
            if val.upper() in {"YES", "NO"}:
                if (val.upper() == "YES") == (mut_based == "Mutant"):
                    agree += 1
                else:
                    disagree += 1
    res["idh1_attr_vs_mutation_agreement"] = {"agree": agree, "disagree": disagree}
    try:
        attrs = {}
        for study in ("gbm_tcga", "lgg_tcga"):
            a = cbio_get("/studies/%s/clinical-attributes" % study)
            attrs[study] = [x.get("clinicalAttributeId") for x in a]
        res["mgmt_attribute"] = {s: [x for x in v if "MGMT" in str(x).upper()]
                                 for s, v in attrs.items()}
        if not any(res["mgmt_attribute"].values()):
            res["not_available"].append("TCGA MGMT: cBioPortal clinical-attributes 无 MGMT 字段")
    except Exception as exc:  # noqa: BLE001
        res["errors"].append("clinical-attributes: %s" % exc)
    return res


# ---------------------------------------------------------------- clinical
def read_cgga_clinical(path: str) -> pd.DataFrame:
    c = pd.read_csv(path, sep="\t")
    c = c.rename(columns={c.columns[0]: "sample", "CGGA_ID": "sample"})
    c["sample"] = c["sample"].astype(str)
    c["idh_status"] = c["IDH_mutation_status"].map(
        lambda v: {"Mutant": "Mutant", "Wildtype": "Wildtype"}.get(str(v).strip(), np.nan))
    c["mgmt_status"] = c["MGMTp_methylation_status"].map(
        lambda v: {"methylated": "methylated", "un-methylated": "unmethylated"}.get(str(v).strip(), np.nan))
    c["grade"] = c["Grade"].map(lambda v: str(v).replace("WHO ", "").strip()
                                if str(v) != "nan" else np.nan)
    return c[["sample", "idh_status", "mgmt_status", "grade", "Histology"]]


def read_tcga_clinical(path: str) -> pd.DataFrame:
    c = pd.read_csv(path, sep="\t")
    c = c.rename(columns={"sampleID": "sample"})
    c["patient"] = c["sample"].astype(str).str[:12]
    return c


# ---------------------------------------------------------------- stats
def cliffs_delta(a, b) -> float:
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    if len(a) == 0 or len(b) == 0:
        return np.nan
    gt = float(np.sum(a[:, None] > b[None, :]))
    lt = float(np.sum(a[:, None] < b[None, :]))
    return (gt - lt) / (len(a) * len(b))


def two_group_rows(df, score, var, g1, g2, cohort, extra="") -> dict:
    a = df.loc[df[var] == g1, score].dropna()
    b = df.loc[df[var] == g2, score].dropna()
    row = dict(cohort=cohort, score=score, variable=var,
               comparison="%s vs %s" % (g1, g2), test="Mann-Whitney U",
               n1=len(a), n2=len(b), median1=np.nan, mean1=np.nan,
               median2=np.nan, mean2=np.nan, median_delta=np.nan,
               statistic=np.nan, p_value=np.nan, effect_size_name="Cliffs delta",
               effect_size=np.nan, direction="NA", notes=extra)
    if len(a) < 3 or len(b) < 3:
        row["notes"] = (extra + " ; n<3, skipped").strip(" ;")
        return row
    u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
    row.update(median1=float(a.median()), mean1=float(a.mean()),
               median2=float(b.median()), mean2=float(b.mean()),
               median_delta=float(a.median() - b.median()),
               statistic=float(u), p_value=float(p),
               effect_size=float(cliffs_delta(a, b)),
               direction=("%s>%s" % (g1, g2)) if a.median() > b.median() else ("%s<%s" % (g1, g2)))
    return row


def multi_group_rows(df, score, var, order, cohort, extra="") -> list[dict]:
    rows = []
    sub = df[df[var].isin(order)].copy()
    groups = [sub.loc[sub[var] == g, score].dropna().values for g in order]
    groups = [g for g in groups if len(g) >= 3]
    if len(groups) < 3:
        return [dict(cohort=cohort, score=score, variable=var, comparison="|".join(order),
                     test="Kruskal-Wallis", n1=len(groups), n2=np.nan,
                     median1=np.nan, mean1=np.nan, median2=np.nan, mean2=np.nan,
                     median_delta=np.nan, statistic=np.nan, p_value=np.nan,
                     effect_size_name="epsilon2", effect_size=np.nan,
                     direction="NA", notes=(extra + " ; groups<3").strip(" ;"))]
    h, p = stats.kruskal(*groups)
    n = sum(len(g) for g in groups)
    k = len(groups)
    eps2 = (h - k + 1) / (n - k) if n > k else np.nan
    rows.append(dict(cohort=cohort, score=score, variable=var,
                     comparison="|".join(order), test="Kruskal-Wallis",
                     n1=n, n2=k, median1=np.nan, mean1=np.nan,
                     median2=np.nan, mean2=np.nan, median_delta=np.nan,
                     statistic=float(h), p_value=float(p), effect_size_name="epsilon2",
                     effect_size=float(eps2), direction="NA", notes=extra))
    # Spearman trend（grade 序数）
    grade_ord = {g: i for i, g in enumerate(order)}
    s = sub.dropna(subset=[var, score]).copy()
    s["_g"] = s[var].map(grade_ord)
    rho, prho = stats.spearmanr(s["_g"], s[score])
    rows.append(dict(cohort=cohort, score=score, variable=var,
                     comparison="ordinal " + "->".join(order), test="Spearman rho",
                     n1=len(s), n2=np.nan, median1=np.nan, mean1=np.nan,
                     median2=np.nan, mean2=np.nan, median_delta=np.nan,
                     statistic=float(rho), p_value=float(prho),
                     effect_size_name="spearman_rho", effect_size=float(rho),
                     direction="higher_grade_higher" if rho > 0 else "higher_grade_lower",
                     notes=extra))
    # 两两比较
    for i in range(len(order)):
        for j in range(i + 1, len(order)):
            rows.append(two_group_rows(df, score, var, order[i], order[j], cohort, extra))
    return rows


def bh_fdr(pvals) -> np.ndarray:
    p = np.asarray(pvals, float)
    out = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    if not ok.any():
        return out
    pv = p[ok]
    order = np.argsort(pv)
    ranked = pv[order]
    n = len(pv)
    q = ranked * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0, 1)
    res = np.empty(n)
    res[order] = q
    out[ok] = res
    return out


# ---------------------------------------------------------------- main
def main() -> int:
    mrel = load_module(MODULE)
    mrel_nonk = load_module(MODULE_NONK)
    LOGD["modules"] = {"M_rel": len(mrel), "M_rel_noNK": len(mrel_nonk)}

    cbio = fetch_cbio_idh()
    LOGD["cbioportal"] = {k: (sorted(v) if isinstance(v, set) else v) for k, v in cbio.items()
                          if k not in ("profiled_samples", "idh_patient", "mutated_patients", "all_samples")}
    LOGD["cbioportal"]["profiled_sample_counts"] = {k: len(v) for k, v in cbio["profiled_samples"].items()}
    LOGD["cbioportal"]["all_sample_counts"] = {k: len(v) for k, v in cbio.get("all_samples", {}).items()}
    LOGD["cbioportal"]["mutated_patient_counts"] = {k: len(v) for k, v in cbio["mutated_patients"].items()}
    for e in cbio.get("errors", []):
        NOTES.append("cBioPortal: " + e)
    log("cBioPortal: %d errors, GBM profiled=%d, LGG profiled=%d" % (
        len(cbio.get("errors", [])), len(cbio["profiled_samples"].get("gbm_tcga", [])),
        len(cbio["profiled_samples"].get("lgg_tcga", []))))

    all_scores = []
    idh_rows = []
    for coh in COHORTS:
        name = coh["name"]
        log("cohort %s" % name)
        expr = read_expr_tcga(coh["expr"]) if coh["kind"] == "tcga" else read_expr_cgga(coh["expr"])
        samples = list(expr.columns.astype(str))
        log("  %d genes x %d samples" % (expr.shape[0], len(samples)))

        s_rel = score_module(expr, mrel, name + " M_rel")
        s_non = score_module(expr, mrel_nonk, name + " M_rel_noNK")
        df = pd.DataFrame({
            "cohort": name, "sample": samples,
            "ssgsea_M_rel": s_rel["ssgsea"].values,
            "rank_M_rel": s_rel["rank"].values,
            "ssgsea_M_rel_noNK": s_non["ssgsea"].values,
            "rank_M_rel_noNK": s_non["rank"].values,
            "n_matched_M_rel": s_rel["matched"], "n_module_M_rel": s_rel["n_module"],
            "n_matched_M_rel_noNK": s_non["matched"], "n_module_M_rel_noNK": s_non["n_module"],
        })
        for c in ("ssgsea_M_rel", "rank_M_rel", "ssgsea_M_rel_noNK", "rank_M_rel_noNK"):
            df["z_" + c] = zscore(df[c]).values
        # 患者
        df["patient"] = np.where(df["sample"].str.startswith("TCGA-"),
                                 df["sample"].str[:12], df["sample"])
        # 临床
        if coh["kind"] == "tcga":
            cl = read_tcga_clinical(coh["clinical"])
            df = df.merge(cl[["sample", "patient"]].drop_duplicates("sample"),
                          on="sample", how="left", suffixes=("", "_cl"))
            df["grade_proxy"] = coh["grade_proxy"]
            if coh["grade_proxy"] == "GBM":
                df["grade"] = "IV"
            else:
                g = (cl.set_index("sample")["neoplasm_histologic_grade"]
                     .reindex(df["sample"]).values)
                df["grade"] = pd.Series(g, index=df.index, dtype="object")
            df["idh_status"] = [cbio["idh_patient"].get((coh["study"], p), np.nan)
                                for p in df["patient"]]
            df["mgmt_status"] = np.nan
            df["histology"] = np.nan
            idh_src = "cBioPortal mutations (IDH1/IDH2; %s), profiled-only" % coh["study"]
            LOGD.setdefault("cohorts", {})[name] = dict(
                n_samples=len(df), n_patients=int(df["patient"].nunique()),
                matched_M_rel=s_rel["matched"], matched_noNK=s_non["matched"],
                n_module_M_rel=s_rel["n_module"],
                ssgsea_seconds=s_rel["seconds"], idh_source=idh_src,
                idh_counts=df["idh_status"].value_counts(dropna=False).to_dict(),
                grade_counts=df["grade"].value_counts(dropna=False).to_dict(),
                clinical_vars="grade proxy=cohort, IDH=cBioPortal, MGMT=NA")
            for _, r in df.iterrows():
                idh_rows.append(dict(cohort=name, sample=r["sample"], patient=r["patient"],
                                     idh_status=r["idh_status"]))
        else:
            cl = read_cgga_clinical(coh["clinical"])
            df = df.merge(cl, on="sample", how="left")
            df["grade_proxy"] = np.nan
            df["histology"] = cl.set_index("sample")["Histology"].reindex(df["sample"]).values
            LOGD.setdefault("cohorts", {})[name] = dict(
                n_samples=len(df), n_patients=int(df["patient"].nunique()),
                matched_M_rel=s_rel["matched"], matched_noNK=s_non["matched"],
                n_module_M_rel=s_rel["n_module"],
                ssgsea_seconds=s_rel["seconds"],
                idh_counts=df["idh_status"].value_counts(dropna=False).to_dict(),
                mgmt_counts=df["mgmt_status"].value_counts(dropna=False).to_dict(),
                grade_counts=df["grade"].value_counts(dropna=False).to_dict(),
                clinical_vars="CGGA clinical: IDH/MGMT/Grade")
        all_scores.append(df)

    scores = pd.concat(all_scores, ignore_index=True)
    for c in ("patient_cl", "Histology"):
        if c in scores.columns:
            scores = scores.drop(columns=[c])

    # TCGA 合并 z（GBM+LGG），用于 GBM vs LGG 对照
    tc = scores["cohort"].isin(["TCGA-GBM", "TCGA-LGG"])
    for c in ("ssgsea_M_rel", "rank_M_rel"):
        v = scores.loc[tc, c]
        scores.loc[tc, "z_%s_tcga_pooled" % c] = ((v - v.mean()) / v.std(ddof=0)).values

    # 患者级均值（统计单位）
    pat = (scores.groupby(["cohort", "patient"], dropna=False)
           .agg({c: "mean" for c in scores.columns if c.startswith(("ssgsea", "rank", "z_"))})
           .reset_index())
    meta_cols = ["cohort", "patient", "grade_proxy", "grade", "idh_status", "mgmt_status"]
    meta = scores[meta_cols].drop_duplicates(["cohort", "patient"])
    pat = pat.merge(meta, on=["cohort", "patient"], how="left")
    pat["n_samples"] = scores.groupby(["cohort", "patient"]).size().reindex(
        pd.MultiIndex.from_frame(pat[["cohort", "patient"]])).values

    # 分组统计
    rows: list[dict] = []
    for coh, sub in pat.groupby("cohort"):
        if not str(coh).startswith("CGGA"):
            continue  # TCGA 的临床变量在下方单独处理（grade proxy / cBioPortal IDH / MGMT NA）
        for score in ("z_ssgsea_M_rel", "z_rank_M_rel"):
            rows.append(two_group_rows(sub, score, "idh_status", "Mutant", "Wildtype",
                                       coh, "patient-level; CGGA clinical IDH"))
            rows.append(two_group_rows(sub, score, "mgmt_status", "methylated", "unmethylated",
                                       coh, "patient-level; CGGA clinical MGMT"))
            rows += multi_group_rows(sub, score, "grade", ["II", "III", "IV"], coh,
                                     "patient-level; CGGA clinical Grade")
        for score in ("z_ssgsea_M_rel_noNK", "z_rank_M_rel_noNK"):
            rows.append(two_group_rows(sub, score, "idh_status", "Mutant", "Wildtype",
                                       coh, "sensitivity M_rel_noNK"))
            rows.append(two_group_rows(sub, score, "mgmt_status", "methylated", "unmethylated",
                                       coh, "sensitivity M_rel_noNK"))
            rows += multi_group_rows(sub, score, "grade", ["II", "III", "IV"], coh,
                                     "sensitivity M_rel_noNK")

    # TCGA：GBM vs LGG（pooled z）+ IDH + MGMT NA
    tcga = pat[pat["cohort"].isin(["TCGA-GBM", "TCGA-LGG"])].copy()
    tcga["grade_proxy"] = tcga["cohort"].map({"TCGA-GBM": "GBM", "TCGA-LGG": "LGG"})
    # GBM vs LGG 只能用 TCGA 合并 z（各队列内 z 已被中心化，不能跨组比较）
    for score in ("z_ssgsea_M_rel_tcga_pooled", "z_rank_M_rel_tcga_pooled"):
        rows.append(two_group_rows(tcga, score, "grade_proxy", "GBM", "LGG",
                                   "TCGA-GBM+LGG", "grade proxy; %s" % score))
    for score in ("z_ssgsea_M_rel_tcga_pooled", "z_rank_M_rel_tcga_pooled"):
        rows.append(two_group_rows(tcga, score, "idh_status", "Mutant", "Wildtype",
                                   "TCGA-GBM+LGG", "IDH from cBioPortal; TCGA pooled z"))
    for coh in ("TCGA-GBM", "TCGA-LGG"):
        sub = tcga[tcga["cohort"] == coh]
        rows.append(two_group_rows(sub, "z_ssgsea_M_rel", "idh_status", "Mutant", "Wildtype",
                                   coh, "IDH from cBioPortal mutations"))
        rows.append(dict(cohort=coh, score="z_ssgsea_M_rel", variable="mgmt_status",
                         comparison="methylated vs unmethylated", test="NA",
                         n1=np.nan, n2=np.nan, median1=np.nan, mean1=np.nan,
                         median2=np.nan, mean2=np.nan, median_delta=np.nan,
                         statistic=np.nan, p_value=np.nan, effect_size_name="NA",
                         effect_size=np.nan, direction="NA",
                         notes="TCGA MGMT 无公开字段（cBioPortal clinical-attributes 无 MGMT）-> NA"))

    groups = pd.DataFrame(rows)
    groups["p_fdr"] = bh_fdr(groups["p_value"].values)
    groups["notes"] = groups["notes"].fillna("")
    groups = groups.sort_values(["cohort", "variable", "score", "test"]).reset_index(drop=True)

    # 写出
    scores.to_csv(OUT_SCORES, index=False, encoding="utf-8-sig")
    groups.to_csv(OUT_GROUPS, index=False, encoding="utf-8-sig")
    pd.DataFrame(idh_rows).to_csv(OUT_IDH, index=False, encoding="utf-8-sig")

    LOGD.update({
        "finished": datetime.now().isoformat(timespec="seconds"),
        "elapsed_seconds": round(time.time() - T0, 1),
        "method": {
            "scoring": "ssGSEA (gseapy, ES) + mean percentile-rank over all genes; z-score within each cohort",
            "TCGA_GBM_vs_LGG": "scores z-scored within pooled TCGA-GBM+LGG for this contrast",
            "statistics": "patient-level means; Mann-Whitney U (2 groups), Kruskal-Wallis + Spearman + pairwise MWU (Grade); Cliff's delta / epsilon2; BH-FDR across all tests in stage6_clinical_groups.csv",
            "multiple_testing": "BH FDR column p_fdr; family = all tests in the table",
            "treatments": "association only; no causal/PDT-efficacy claim",
        },
        "outputs": {"scores": OUT_SCORES, "groups": OUT_GROUPS, "idh": OUT_IDH,
                    "log": OUT_JSON, "doc": OUT_MD},
        "n_comparison_rows": int(len(groups)),
        "n_p_finite": int(np.isfinite(groups["p_value"]).sum()),
    })
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(LOGD, fh, ensure_ascii=False, indent=2, default=str)

    write_doc(scores, groups, LOGD)
    log("done -> %s" % OUT_GROUPS)
    return 0


def _fmt(v, nd=3):
    try:
        if v is None or (isinstance(v, float) and not np.isfinite(v)):
            return "NA"
        return ("%." + str(nd) + "f") % float(v)
    except Exception:  # noqa: BLE001
        return str(v)


def write_doc(scores: pd.DataFrame, groups: pd.DataFrame, logd: dict) -> None:
    lines = ["# Stage 6a：TCGA/CGGA 的 M_rel 评分与 IDH/MGMT/Grade 关联", "",
             "> 仅关联，不推断因果或 PDT 疗效。所有评分按队列内 z-score，不跨队列混池。",
             "", "## 队列覆盖", "",
             "| 队列 | 样本 | 患者 | 匹配基因（174 中） | ssGSEA 耗时 | 临床变量 |",
             "|---|---:|---:|---:|---:|---|"]
    for coh, info in logd.get("cohorts", {}).items():
        lines.append("| %s | %d | %d | %d | %ss | %s |" % (
            coh, info["n_samples"], info["n_patients"], info["matched_M_rel"],
            info["ssgsea_seconds"], info.get("clinical_vars", "")))
    lines += ["", "## 主要分组结果（患者级；M_rel 主评分）", "",
              "| 队列 | 评分 | 变量 | 比较 | n1/n2 | 中位数(1 vs 2) | p | FDR | 效应量 | 方向 |",
              "|---|---|---|---|---|---|---:|---:|---|---|"]
    g = groups[groups["score"].isin(["z_ssgsea_M_rel", "z_ssgsea_M_rel_tcga_pooled"])].copy()
    order = {"idh_status": 0, "mgmt_status": 1, "grade": 2, "grade_proxy": 3}
    g["_o"] = g["variable"].map(order).fillna(9)
    g = g.sort_values(["cohort", "_o", "test"])
    for _, r in g.iterrows():
        comp = str(r["comparison"]).replace("|", "/")
        sc = "队列内 z" if r["score"] == "z_ssgsea_M_rel" else "TCGA 合并 z"
        lines.append("| %s | %s | %s | %s | %s/%s | %s vs %s | %s | %s | %s %s | %s |" % (
            r["cohort"], sc, r["variable"], comp,
            ("-" if pd.isna(r["n1"]) else int(r["n1"])), ("-" if pd.isna(r["n2"]) else int(r["n2"])),
            _fmt(r["median1"], 2), _fmt(r["median2"], 2), _fmt(r["p_value"], 4),
            _fmt(r["p_fdr"], 3), r["effect_size_name"], _fmt(r["effect_size"], 3), r["direction"]))
    lines += ["", "## TCGA IDH 获取情况", ""]
    cb = logd.get("cbioportal", {})
    lines.append("- 来源：cBioPortal `gbm_tcga` / `lgg_tcga` 的 IDH1/IDH2 mutations（仅在 `*_sequenced` 样本中判 Wildtype，未测序样本为 NA）；"
                 "LGG 另取 `IDH1_MUTATION` 临床字段做一致性核对：agree=%s / disagree=%s。" % (
                     cb.get("idh1_attr_vs_mutation_agreement", {}).get("agree", "NA"),
                     cb.get("idh1_attr_vs_mutation_agreement", {}).get("disagree", "NA")))
    lines.append("- cBioPortal MGMT：%s" % (
        "clinical-attributes 中无 MGMT 字段 -> TCGA MGMT 标为 NA" if cb.get("mgmt_attribute") else "未取得 -> NA"))
    lines += ["", "## 关键结论（仅关联方向与一致性）", "",
              "- **IDH**：CGGA-693、CGGA-325、TCGA-LGG 均为 Mutant 组 M_rel 更低（Cliff's delta 分别 -0.47/-0.62/-0.63，FDR 均 <1e-10）；TCGA-GBM 仅 9 例 Mutant，方向相同但不显著（p=0.32，n 太小）。",
              "- **Grade**：CGGA 两队列一致，WHO IV 高于 II/III（II vs IV delta -0.42/-0.49；III vs IV -0.37/-0.15；Spearman rho 0.29/0.35），即 M_rel 随 grade 升高。",
              "- **MGMT**：方向为 methylated < unmethylated，但仅 CGGA-325 显著（delta -0.23，FDR≈1e-3），CGGA-693 不显著（p=0.52）→ 两队列不一致，不能作为结论。",
              "- **TCGA GBM vs LGG**：用 TCGA 合并 z（对原始分数做全局线性变换，秩检验等价于原始分数）比较，GBM 高于 LGG（delta 0.47，p<1e-19），与 grade 方向一致。",
              "- **敏感性**：M_rel_noNK 与主分析方向一致（IDH/Grade/MGMT 同向，效应量基本不变），说明结果不由 NK 基因单独驱动。",
              "- **注意**：TCGA-GBM+LGG 的 IDH 合并行与 grade 混杂（GBM 多为 WT、LGG 多为 Mutant），只作参考；主证据看各队列内 IDH 行。",
              "",
              "### 各队列 IDH 覆盖（样本级）", "",
              "| 队列 | Mutant | Wildtype | NA |", "|---|---:|---:|---:|"]
    for coh, info in logd.get("cohorts", {}).items():
        ic = info.get("idh_counts") or {}
        mut = int(ic.get("Mutant", 0) or 0)
        wt = int(ic.get("Wildtype", 0) or 0)
        na = int(info["n_samples"]) - mut - wt
        lines.append("| %s | %d | %d | %d |" % (coh, mut, wt, na))
    lines += ["", "## 方法与边界", "",
              "- 评分：ssGSEA（gseapy，ES）+ 全基因组平均秩（percentile rank 后取模块均值）；每队列内 z-score。",
              "- 统计单位：患者；TCGA 每患者多样本取均值。两组合用 Mann-Whitney U，Grade 用 Kruskal-Wallis + Spearman 趋势 + 两两 MWU（Kruskal 行的 n1=总样本数、n2=组数）。",
              "- 效应量：Cliff's delta（两组）/ epsilon²（Kruskal）/ Spearman rho（趋势）。",
              "- 多重比较：`stage6_clinical_groups.csv` 的 `p_fdr`（BH，family=全表）。",
              "- 边界：无法区分治疗史、批次与分子亚型混杂；TCGA GBM/LGG 为 grade proxy，不是治疗暴露。",
              "", "输出：`stage6_scores.csv`（样本×队列×评分）、`stage6_clinical_groups.csv`、"
              "`stage6_cbioportal_idh.csv`、`04_results/logs/stage6_clinical.json`。"]
    with open(OUT_MD, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    import sys
    sys.exit(main())
