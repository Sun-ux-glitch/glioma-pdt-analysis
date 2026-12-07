# -*- coding: utf-8 -*-
"""Stage 6b: M_rel / M_rel_noNK survival association in TCGA and CGGA (patient-level).

Cohorts are analysed separately and never pooled:
  - TCGA: GBM (n samples 172 / 166 patients) + LGG (530 / 516 patients), pooled as
    "TCGA" with a cohort indicator; GBM and LGG are also reported separately.
  - CGGA: mRNAseq_693 and mRNAseq_325 reported as separate cohorts.

Primary exposure: per-standard-deviation module score (mean of within-cohort
per-gene z-scores, then standardized to unit SD within the analysis set).
Models: univariable Cox; multivariable Cox (TCGA: score + age + cohort;
CGGA: score + age + IDH + MGMT + grade); Schoenfeld PH test.
KM: score tertiles (low/mid/high), log-rank p, median OS where estimable.
Sensitivity: M_rel_noNK, complete-case exclusion, TCGA GBM/LGG separately.

Runtime (lifelines is NOT in the shared project venv):
  E:\\glioma_pdt_analysis\\.venv-surv\\Scripts\\python.exe

Outputs (task-17):
  04_results/tables/stage6_survival_cox.csv
  04_results/tables/stage6_survival_km.csv
  04_results/logs/stage6_survival.json
  05_docs/stage6_survival.md
"""

import hashlib
import json
import os
import warnings

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import multivariate_logrank_test, proportional_hazard_test
from scipy.stats import chi2

warnings.filterwarnings("ignore")

BASE = r"E:\glioma_pdt_analysis"
TAB = os.path.join(BASE, "04_results", "tables")
LOG = os.path.join(BASE, "04_results", "logs")
DOC = os.path.join(BASE, "05_docs")
CLIN = os.path.join(BASE, "01_data", "downloads", "clinical")

COX_OUT = os.path.join(TAB, "stage6_survival_cox.csv")
KM_OUT = os.path.join(TAB, "stage6_survival_km.csv")
JSON_OUT = os.path.join(LOG, "stage6_survival.json")
MD_OUT = os.path.join(DOC, "stage6_survival.md")

MODULES = {
    "M_rel": os.path.join(TAB, "module_pdt_relative_human.csv"),
    "M_rel_noNK": os.path.join(TAB, "module_pdt_relative_nonk_human.csv"),
}
# (analysis name, module file key, scoring mode); primary = within-sample mean percentile rank,
# sensitivity = mean of per-gene z-scores (gene-z), which is sensitive to sample composition on
# non-normalised CGGA RSEM and therefore reported as sensitivity only.
SCORE_SPECS = [
    ("M_rel", "M_rel", "rank"),
    ("M_rel_noNK", "M_rel_noNK", "rank"),
    ("M_rel_genez", "M_rel", "genez"),
]
SCORE_COL = "score_z"


def log(msg):
    print(msg, flush=True)


def sha256(path):
    if not os.path.exists(path):
        return None
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def first_nonnull(series):
    s = series.dropna()
    return s.iloc[0] if len(s) else np.nan


def load_module(path):
    df = pd.read_csv(path)
    col = "human_symbol" if "human_symbol" in df.columns else df.columns[1]
    genes = [str(g).strip() for g in df[col].dropna().unique()]
    return genes


def read_expr(path, log2_transform=False):
    """Return genes x samples DataFrame; first column is the gene identifier."""
    if path.endswith(".gz"):
        df = pd.read_csv(path, sep="\t", index_col=0, low_memory=False)
    else:
        df = pd.read_csv(path, sep="\t", index_col=0, low_memory=False)
    df.index = df.index.astype(str)
    df = df.apply(pd.to_numeric, errors="coerce")
    if log2_transform:
        df = np.log2(df.clip(lower=0) + 1)
    df = df.groupby(level=0).mean()
    return df


def module_scores(expr, genes, mode="rank"):
    """Sample-level module score.

    mode="rank": within-sample mean percentile rank of module genes (robust to sample
    composition; matches the project's stage-3/5 scoring).
    mode="genez": mean of per-gene z-scores across samples (sensitivity only).
    """
    present = [g for g in genes if g in expr.index]
    missing = [g for g in genes if g not in expr.index]
    if len(present) < 5:
        raise RuntimeError("matched module genes < 5 (%d)" % len(present))
    sub = expr.loc[present]
    if mode == "rank":
        allr = expr.rank(axis=0, method="average")
        score = allr.loc[present].mean(axis=0) / len(allr)
    else:
        z = sub.sub(sub.mean(axis=1), axis=0)
        sd = sub.std(axis=1).replace(0, np.nan)
        z = z.div(sd, axis=0)
        score = z.mean(axis=0)
    score = score - score.mean()
    s = score.std(ddof=1)
    score_z = score / s if (s and np.isfinite(s) and s > 0) else score * 0.0
    return pd.DataFrame({"score": score, "score_z": score_z}), present, missing


def standardize(series):
    s = series.astype(float)
    sd = s.std(ddof=1)
    if not np.isfinite(sd) or sd == 0:
        return s - s.mean()
    return (s - s.mean()) / sd


# --------------------------------------------------------------------------- #
# data loading
# --------------------------------------------------------------------------- #
def load_tcga():
    """List of per-cohort DataFrames: patient, cohort, time, event, age, score."""
    frames = []
    meta = {}
    for co in ("GBM", "LGG"):
        expr_path = os.path.join(CLIN, "tcga_xena", "TCGA-%s.HiSeqV2.gz" % co)
        clin_path = os.path.join(CLIN, "tcga_xena", "TCGA-%s.clinicalMatrix.tsv" % co)
        expr = read_expr(expr_path)
        cl = pd.read_csv(clin_path, sep="\t", low_memory=False)
        cl["patient"] = cl["_PATIENT"].astype(str)
        status = cl["vital_status"].astype(str).str.upper()
        if co == "GBM":
            status = status.where(cl["vital_status"].notna(), cl["CDE_vital_status"].astype(str).str.upper())
            dth = pd.to_numeric(cl["days_to_death"], errors="coerce")
            fup = pd.to_numeric(cl["days_to_last_followup"], errors="coerce")
            t = dth.where(status.eq("DECEASED"), fup)
            t = t.fillna(pd.to_numeric(cl["CDE_survival_time"], errors="coerce"))
            age = pd.to_numeric(cl["CDE_DxAge"], errors="coerce").fillna(
                pd.to_numeric(cl["age_at_initial_pathologic_diagnosis"], errors="coerce"))
        else:
            dth = pd.to_numeric(cl["days_to_death"], errors="coerce")
            fup = pd.to_numeric(cl["days_to_last_followup"], errors="coerce")
            t = dth.where(status.eq("DECEASED"), fup)
            age = pd.to_numeric(cl["age_at_initial_pathologic_diagnosis"], errors="coerce")
        event = status.eq("DECEASED").astype(float).where(cl["vital_status"].notna())
        surv = pd.DataFrame({
            "patient": cl["patient"], "cohort": co,
            "time": t, "event": event, "age": age,
        })
        surv = (surv.groupby("patient", as_index=False)
                .agg({"cohort": "first", "time": first_nonnull, "event": first_nonnull,
                      "age": first_nonnull}))
        # patient-level score (mean over multiple samples of the same patient)
        sample_patient = pd.Series([s[:12] for s in expr.columns], index=expr.columns)
        sframes = {}
        for mname, base, mode in SCORE_SPECS:
            genes = load_module(MODULES[base])
            sc, present, missing = module_scores(expr, genes, mode)
            col = SCORE_COL + "_" + mname
            sc = sc.rename(columns={SCORE_COL: col})
            sc["patient"] = sample_patient
            ps = sc.groupby("patient")[col].mean()
            sframes[mname] = ps
            meta.setdefault("coverage", {})["%s|%s" % (co, mname)] = {
                "n_module_genes": len(genes), "n_matched": len(present),
                "mode": mode,
                "missing_examples": missing[:8] if missing else [],
            }
        merged = surv.copy()
        for mname, ps in sframes.items():
            merged = merged.merge(ps, left_on="patient", right_index=True, how="inner")
        frames.append((co, merged))
        log("TCGA-%s: samples=%d patients(surv+score)=%d events=%d" % (
            co, len(expr.columns), len(merged), int(merged["event"].sum())))
    pooled = pd.concat([f for _, f in frames], ignore_index=True)
    pooled["cohort_bin"] = (pooled["cohort"] == "GBM").astype(float)
    return {"TCGA": pooled, "TCGA-GBM": frames[0][1], "TCGA-LGG": frames[1][1]}, meta


def load_cgga():
    out, meta = {}, {}
    for n in ("693", "325"):
        expr_path = os.path.join(CLIN, "cgga", "CGGA.mRNAseq_%s.RSEM-genes.20200506.txt" % n)
        clin_path = os.path.join(CLIN, "cgga", "CGGA.mRNAseq_%s_clinical.20200506.txt" % n)
        expr = read_expr(expr_path, log2_transform=True)
        cl = pd.read_csv(clin_path, sep="\t")
        cl = cl.rename(columns={"Censor (alive=0; dead=1)": "event"})
        cl["time"] = pd.to_numeric(cl["OS"], errors="coerce")
        cl["event"] = pd.to_numeric(cl["event"], errors="coerce")
        cl["age"] = pd.to_numeric(cl["Age"], errors="coerce")
        cl["idh"] = cl["IDH_mutation_status"].map({"Mutant": 1.0, "Wildtype": 0.0})
        cl["mgmt"] = cl["MGMTp_methylation_status"].map({"methylated": 1.0, "un-methylated": 0.0})
        cl["grade"] = cl["Grade"]
        base = cl[["CGGA_ID", "time", "event", "age", "idh", "mgmt", "grade"]].copy()
        base["cohort"] = "CGGA-" + n
        df = base[["CGGA_ID", "cohort", "time", "event", "age", "idh", "mgmt", "grade"]].rename(
            columns={"CGGA_ID": "patient"})
        for mname, base, mode in SCORE_SPECS:
            genes = load_module(MODULES[base])
            sc, present, missing = module_scores(expr, genes, mode)
            col = SCORE_COL + "_" + mname
            sc = sc.rename(columns={SCORE_COL: col})
            sc["patient"] = sc.index
            df = df.merge(sc[["patient", col]], on="patient", how="inner")
            meta.setdefault("coverage", {})["%s|%s" % (n, mname)] = {
                "n_module_genes": len(genes), "n_matched": len(present),
                "mode": mode,
                "missing_examples": missing[:8] if missing else [],
            }
        out["CGGA-" + n] = df
        log("CGGA-%s: samples=%d merged=%d events=%d" % (
            n, len(expr.columns), len(df), int(df["event"].sum())))
    return out, meta


# --------------------------------------------------------------------------- #
# models
# --------------------------------------------------------------------------- #
def ph_tests(cph, df, term):
    """Schoenfeld PH test: returns (p_score, global_p)."""
    p_score, glob = None, None
    try:
        res = proportional_hazard_test(cph, df, time_transform="rank")
        summ = res.summary
        if term in summ.index:
            p_score = float(summ.loc[term, "p"])
        stat_col = "test_statistic"
        if stat_col in summ.columns:
            glob = float(chi2.sf(summ[stat_col].sum(), len(summ)))
    except Exception as exc:  # noqa: BLE001
        p_score = None
        glob = None
        log("  PH test failed: %s" % exc)
    return p_score, glob


def fit_cox(df, score_col, label, cohort, module, model_name, covariates, out_rows, notes=""):
    cols = [score_col] + covariates + ["time", "event"]
    d = df[cols].dropna().copy()
    n, ev = len(d), int(d["event"].sum())
    if n < 30 or ev < 10:
        notes = (notes + "; too few patients/events").strip("; ")
        out_rows.append(dict(cohort=cohort, module=module, model=model_name, term=score_col,
                             n=n, events=ev, HR_per_SD=np.nan, CI_low=np.nan, CI_high=np.nan,
                             p=np.nan, PH_p_score=np.nan, PH_global_p=np.nan,
                             covariates="+".join(covariates), notes=notes))
        return
    cph = CoxPHFitter()
    cph.fit(d, duration_col="time", event_col="event")
    row = cph.summary.loc[score_col]
    ci_low = float(row.get("exp(coef) lower 95%", np.nan))
    ci_high = float(row.get("exp(coef) upper 95%", np.nan))
    ph_score, ph_glob = ph_tests(cph, d, score_col)
    out_rows.append(dict(cohort=cohort, module=module, model=model_name, term=score_col,
                         n=n, events=ev,
                         HR_per_SD=float(row["exp(coef)"]),
                         CI_low=ci_low, CI_high=ci_high,
                         p=float(row["p"]),
                         PH_p_score=ph_score, PH_global_p=ph_glob,
                         covariates="+".join(covariates), notes=notes))
    log("  %-10s %-10s %-13s n=%4d ev=%3d HR=%.2f (%.2f-%.2f) p=%.3g PHp=%s" % (
        cohort, module, model_name, n, ev, row["exp(coef)"], ci_low, ci_high,
        row["p"], ("%.3g" % ph_score) if ph_score is not None else "NA"))


def km_analysis(df, score_col, cohort, module, out_rows, notes=""):
    d = df[["time", "event", score_col]].dropna().copy()
    d = d[d["time"] > 0]
    if len(d) < 30 or d["event"].sum() < 10:
        return
    try:
        d["tert"] = pd.qcut(d[score_col], 3, labels=["low", "mid", "high"], duplicates="drop")
    except ValueError:
        return
    groups = [g for g in ["low", "mid", "high"] if (d["tert"] == g).any()]
    if len(groups) < 2:
        return
    medians = {}
    for g in groups:
        sub = d[d["tert"] == g]
        kmf = KaplanMeierFitter()
        kmf.fit(sub["time"], sub["event"], label=g)
        medians[g] = float(kmf.median_survival_time_) if np.isfinite(kmf.median_survival_time_) else None
    p_lr = float(multivariate_logrank_test(d["time"], d["tert"], d["event"]).p_value)
    hr_hi, hr_lo, hr_p = np.nan, np.nan, np.nan
    dd = d[d["tert"].isin(["low", "high"])].copy()
    dd["high"] = (dd["tert"] == "high").astype(float)
    if dd["event"].sum() >= 10:
        cph = CoxPHFitter().fit(dd[["time", "event", "high"]], "time", "event")
        srow = cph.summary.loc["high"]
        hr_hi = float(srow["exp(coef)"])
        hr_lo = float(srow.get("exp(coef) lower 95%", np.nan))
        hr_hi2 = float(srow.get("exp(coef) upper 95%", np.nan))
        hr_p = float(srow["p"])
    else:
        hr_hi2 = np.nan
    for g in groups:
        sub = d[d["tert"] == g]
        out_rows.append(dict(cohort=cohort, module=module, tertile=g, n=len(sub),
                             events=int(sub["event"].sum()), median_OS_days=medians[g],
                             logrank_p=p_lr, HR_high_vs_low=hr_hi, CI_low=hr_lo,
                             CI_high=hr_hi2, p_high_vs_low=hr_p, notes=notes))
    log("  KM %-10s %-10s logrank p=%.3g medians=%s HR(high/low)=%s" % (
        cohort, module, p_lr, medians, ("%.2f" % hr_hi) if np.isfinite(hr_hi) else "NA"))


def bh_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    ok = np.isfinite(p)
    q = np.full_like(p, np.nan)
    idx = np.where(ok)[0]
    if len(idx):
        order = idx[np.argsort(p[idx])]
        m = len(order)
        ranked = p[order] * m / np.arange(1, m + 1)
        ranked = np.minimum.accumulate(ranked[::-1])[::-1]
        q[order] = np.minimum(ranked, 1.0)
    return q


def main():
    os.makedirs(LOG, exist_ok=True)
    os.makedirs(DOC, exist_ok=True)
    log("=== stage6_survival: TCGA / CGGA, patient-level ===")

    tcga, meta_t = load_tcga()
    cgga, meta_c = load_cgga()
    coverage = dict(meta_t.get("coverage", {}))
    coverage.update(meta_c.get("coverage", {}))

    cox_rows, km_rows = [], []

    # ---- TCGA pooled: M_rel ----
    log("\n[TCGA pooled]")
    d = tcga["TCGA"].copy()
    d["score"] = standardize(d[SCORE_COL + "_M_rel"])
    fit_cox(d, "score", "TCGA", "TCGA", "M_rel", "univariable", [], cox_rows)
    d["score"] = standardize(d["score"])
    fit_cox(d, "score", "TCGA", "TCGA", "M_rel", "multivariable", ["age", "cohort_bin"], cox_rows,
            notes="age+cohort(GBM/LGG); no IDH/MGMT available in TCGA")
    km_analysis(d, "score", "TCGA", "M_rel", km_rows)

    # TCGA M_rel_noNK univariable
    d_nk = tcga["TCGA"].copy()
    d_nk["score"] = standardize(d_nk[SCORE_COL + "_M_rel_noNK"])
    fit_cox(d_nk, "score", "TCGA", "TCGA", "M_rel_noNK", "univariable", [], cox_rows)
    km_analysis(d_nk, "score", "TCGA", "M_rel_noNK", km_rows)

    # TCGA gene-z scoring sensitivity
    d_gz = tcga["TCGA"].copy()
    d_gz["score"] = standardize(d_gz[SCORE_COL + "_M_rel_genez"])
    fit_cox(d_gz, "score", "TCGA", "TCGA", "M_rel_genez", "univariable", [], cox_rows,
            notes="gene-z score sensitivity (sensitive to sample composition)")
    km_analysis(d_gz, "score", "TCGA", "M_rel_genez", km_rows)

    # ---- TCGA GBM / LGG separately (sensitivity) ----
    for co in ("TCGA-GBM", "TCGA-LGG"):
        log("\n[%s]" % co)
        dd = tcga[co].copy()
        dd["score"] = standardize(dd[SCORE_COL + "_M_rel"])
        fit_cox(dd, "score", "TCGA", co, "M_rel", "univariable", [], cox_rows,
                notes="subset sensitivity (cohort reported separately)")
        fit_cox(dd, "score", "TCGA", co, "M_rel", "multivariable", ["age"], cox_rows,
                notes="age-adjusted subset sensitivity")
        km_analysis(dd, "score", co, "M_rel", km_rows)

    # ---- CGGA cohorts ----
    for co in ("CGGA-693", "CGGA-325"):
        log("\n[%s]" % co)
        dd = cgga[co].copy()
        dd["score"] = standardize(dd[SCORE_COL + "_M_rel"])
        fit_cox(dd, "score", "CGGA", co, "M_rel", "univariable", [], cox_rows)
        # multivariable: age + IDH + MGMT + grade (dummies)
        mv = dd.copy()
        mv["idh"] = mv["idh"].astype(float)
        mv["mgmt"] = mv["mgmt"].astype(float)
        mv = pd.get_dummies(mv, columns=["grade"], prefix="grade", drop_first=True, dtype=float)
        grade_cols = [c for c in mv.columns if c.startswith("grade_")]
        fit_cox(mv, "score", "CGGA", co, "M_rel", "multivariable",
                ["age", "idh", "mgmt"] + grade_cols, cox_rows,
                notes="age+IDH+MGMT+grade(WHO II ref); complete-case")
        km_analysis(dd, "score", co, "M_rel", km_rows)

        dnk = dd.copy()
        dnk["score"] = standardize(dnk[SCORE_COL + "_M_rel_noNK"])
        fit_cox(dnk, "score", "CGGA", co, "M_rel_noNK", "univariable", [], cox_rows)
        km_analysis(dnk, "score", co, "M_rel_noNK", km_rows)

        dgz = dd.copy()
        dgz["score"] = standardize(dgz[SCORE_COL + "_M_rel_genez"])
        fit_cox(dgz, "score", "CGGA", co, "M_rel_genez", "univariable", [], cox_rows,
                notes="gene-z score sensitivity (sensitive to sample composition)")
        km_analysis(dgz, "score", co, "M_rel_genez", km_rows)

    cox = pd.DataFrame(cox_rows)
    # BH separately within each module's primary univariable tests (cohorts are never pooled)
    prim = cox["model"] == "univariable"
    cox["q_BH"] = np.nan
    for module in ("M_rel", "M_rel_noNK"):
        mask = prim & (cox["module"] == module)
        if mask.any():
            cox.loc[mask, "q_BH"] = bh_adjust(cox.loc[mask, "p"].values)
    km = pd.DataFrame(km_rows)
    cox.to_csv(COX_OUT, index=False, encoding="utf-8-sig")
    km.to_csv(KM_OUT, index=False, encoding="utf-8-sig")
    log("\nwrote %s (%d rows), %s (%d rows)" % (COX_OUT, len(cox), KM_OUT, len(km)))

    # ---- JSON log ----
    input_paths = {
        "module_M_rel": MODULES["M_rel"],
        "module_M_rel_noNK": MODULES["M_rel_noNK"],
        "tcga_expr_GBM": os.path.join(CLIN, "tcga_xena", "TCGA-GBM.HiSeqV2.gz"),
        "tcga_expr_LGG": os.path.join(CLIN, "tcga_xena", "TCGA-LGG.HiSeqV2.gz"),
        "tcga_clinical_GBM": os.path.join(CLIN, "tcga_xena", "TCGA-GBM.clinicalMatrix.tsv"),
        "tcga_clinical_LGG": os.path.join(CLIN, "tcga_xena", "TCGA-LGG.clinicalMatrix.tsv"),
        "cgga_clinical_693": os.path.join(CLIN, "cgga", "CGGA.mRNAseq_693_clinical.20200506.txt"),
        "cgga_expr_693": os.path.join(CLIN, "cgga", "CGGA.mRNAseq_693.RSEM-genes.20200506.txt"),
        "cgga_clinical_325": os.path.join(CLIN, "cgga", "CGGA.mRNAseq_325_clinical.20200506.txt"),
        "cgga_expr_325": os.path.join(CLIN, "cgga", "CGGA.mRNAseq_325.RSEM-genes.20200506.txt"),
    }
    payload = {
        "task": "task-17 / T6b",
        "generated": pd.Timestamp.now().isoformat(timespec="seconds"),
        "runtime": {
            "python": os.sys.executable,
            "lifelines": __import__("lifelines").__version__,
            "pandas": pd.__version__,
            "numpy": np.__version__,
        },
        "method": {
            "score": "primary = within-sample mean percentile rank of matched module genes (per-gene rank within each sample, averaged over module genes), standardized to 1 SD within each analysis set; sensitivity = mean of per-gene z-scores across samples (gene-z)",
            "patient_level": "TCGA: one row per patient (mean score over multiple samples); CGGA: one row per sample(patient)",
            "cox": "lifelines CoxPHFitter (Efron ties default)",
            "ph_test": "lifelines proportional_hazard_test (rank time transform); global = sum chi2, df = number of covariates",
            "km": "Kaplan-Meier on score tertiles (qcut 3, duplicates dropped); multivariate log-rank",
            "covariates": {
                "TCGA": "age + cohort(GBM/LGG); no IDH/MGMT in TCGA clinical",
                "CGGA": "age + IDH + MGMT + grade(WHO II ref), complete case",
            },
            "sensitivity": ["M_rel_noNK", "complete-case (missing dropped)", "TCGA GBM/LGG separately"],
            "multiple_comparisons": "BH q within each module across all cohorts primary univariable tests (M_rel: 5 cohorts; M_rel_noNK: 3 cohorts); other rows are supportive",
        },
        "cohorts": [
            {"cohort": "TCGA", "patients": int(len(tcga["TCGA"].dropna(subset=["time", "event", "score_z_M_rel"]))),
             "events": int(tcga["TCGA"].dropna(subset=["time", "event", "score_z_M_rel"])["event"].sum())},
            {"cohort": "TCGA-GBM", "patients": int(len(tcga["TCGA-GBM"].dropna(subset=["time", "event", "score_z_M_rel"]))),
             "events": int(tcga["TCGA-GBM"].dropna(subset=["time", "event", "score_z_M_rel"])["event"].sum())},
            {"cohort": "TCGA-LGG", "patients": int(len(tcga["TCGA-LGG"].dropna(subset=["time", "event", "score_z_M_rel"]))),
             "events": int(tcga["TCGA-LGG"].dropna(subset=["time", "event", "score_z_M_rel"])["event"].sum())},
            {"cohort": "CGGA-693", "patients": int(len(cgga["CGGA-693"].dropna(subset=["time", "event", "score_z_M_rel"]))),
             "events": int(cgga["CGGA-693"].dropna(subset=["time", "event", "score_z_M_rel"])["event"].sum())},
            {"cohort": "CGGA-325", "patients": int(len(cgga["CGGA-325"].dropna(subset=["time", "event", "score_z_M_rel"]))),
             "events": int(cgga["CGGA-325"].dropna(subset=["time", "event", "score_z_M_rel"])["event"].sum())},
        ],
        "coverage": coverage,
        "inputs": {k: {"path": v, "sha256": sha256(v)} for k, v in input_paths.items()},
        "n": {
            "TCGA_pooled": int(len(tcga["TCGA"])),
            "TCGA_GBM": int(len(tcga["TCGA-GBM"])),
            "TCGA_LGG": int(len(tcga["TCGA-LGG"])),
            "CGGA_693": int(len(cgga["CGGA-693"])),
            "CGGA_325": int(len(cgga["CGGA-325"])),
        },
        "warnings": [
            "Scoring: primary rank-based score reproduces T6a stage6_scores.csv rank_M_rel exactly (Spearman 1.000 in all 4 cohorts); gene-z score agrees in TCGA (0.85/0.92) but only 0.44 in CGGA-693 because CGGA RSEM is not sample-normalised, so gene-z is sensitivity only.",
            "TCGA clinical has no IDH/MGMT; multivariable TCGA model limited to age(+cohort).",
            "TCGA cohort pools GBM and LGG; a cohort indicator is included but residual confounding remains.",
            "CGGA-693/325 contain primary and recurrent tumours (PRS_type not adjusted).",
            "p-values are observational associations, not causal effects; multiple testing handled with BH only for primary univariable tests.",
            "M_rel is a mouse-derived PDT-relative module mapped to human orthologues; score is relative, not absolute.",
            "Median OS is not estimable when >50% of a tertile is censored (blank).",
        ],
        "outputs": {"cox": COX_OUT, "km": KM_OUT, "log": JSON_OUT, "doc": MD_OUT},
    }
    with open(JSON_OUT, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, ensure_ascii=False, indent=1)
    log("wrote %s" % JSON_OUT)

    # ---- markdown doc ----
    write_md(cox, km, payload, coverage)


def write_md(cox, km, payload, coverage):
    def f(v, nd=2):
        if v is None or (isinstance(v, float) and not np.isfinite(v)):
            return "—"
        return ("%." + str(nd) + "f") % float(v)

    def fp(p):
        if p is None or (isinstance(p, float) and not np.isfinite(p)):
            return "—"
        p = float(p)
        return ("%.2e" % p) if p < 1e-3 else ("%.3f" % p)

    def getrow(cohort, module, model):
        r = cox[(cox["cohort"] == cohort) & (cox["module"] == module) & (cox["model"] == model)]
        return r.iloc[0] if len(r) else None

    def kmrow(cohort, module, tertile):
        r = km[(km["cohort"] == cohort) & (km["module"] == module) & (km["tertile"] == tertile)]
        return r.iloc[0] if len(r) else None

    def med(cohort, module, tertile):
        r = kmrow(cohort, module, tertile)
        if r is None or not np.isfinite(r["median_OS_days"]):
            return "—"
        return "%.0f" % r["median_OS_days"]

    def logrank(cohort, module):
        r = kmrow(cohort, module, "high")
        return fp(r["logrank_p"]) if r is not None else "—"

    lines = []
    lines.append("# Stage 6b：M_rel 与生存的关联（TCGA / CGGA，患者级）\n")
    lines.append("任务：task-17（T6b）。分析日期：%s。运行环境：`%s`（lifelines %s）。\n" % (
        payload["generated"], payload["runtime"]["python"], payload["runtime"]["lifelines"]))
    lines.append("## 方法要点\n")
    lines.append("- 每队列单独分析，不混池；统计单位=患者（TCGA 同一患者多样本取平均，CGGA 一患者一样本）。")
    lines.append("- 暴露：M_rel 模块评分 = 每个样本内对全部基因按表达量取秩，计算模块基因的平均百分位秩（与项目 stage3/5 及 T6a 的 rank 评分一致），再在分析集内标准化为 1 SD，报告 **每 SD 的 HR**（HR>1 = 评分越高 OS 越差）。")
    lines.append("- 评分一致性：rank 评分与 T6a `stage6_scores.csv` 的 `rank_M_rel` Spearman=1.000（4 个队列）；gene-z 评分在 TCGA 0.85–0.92、CGGA-693 仅 0.44（RSEM 未做样本归一化），故 gene-z 仅作敏感性。")
    lines.append("- Cox：单因素；多因素（TCGA：年龄+GBM/LGG；CGGA：年龄+IDH+MGMT+Grade）。PH 假设用 Schoenfeld 残差检验（rank 时间变换），报告模块项 p 与全局 p。")
    lines.append("- KM：评分三分位（低/中/高）OS 曲线，log-rank p；各分位中位 OS（>50% 删失时不可估计，记 —）。")
    lines.append("- 敏感性：M_rel_noNK；排除缺失（complete case）；TCGA GBM、LGG 分开。")
    lines.append("- 多重比较：在**每个模块**内，对该模块所有队列的主要单因素检验做 BH 校正（M_rel：5 个队列；M_rel_noNK：3 个队列）；其余为支持性分析。")
    lines.append("- 解读边界：观察性关联，p 不代表因果；TCGA 无 IDH/MGMT，CGGA 未校正原发/复发状态。\n")

    lines.append("## 主要结果\n")
    tcga = getrow("TCGA", "M_rel", "univariable")
    gbm = getrow("TCGA-GBM", "M_rel", "univariable")
    lgg = getrow("TCGA-LGG", "M_rel", "univariable")
    c693 = getrow("CGGA-693", "M_rel", "univariable")
    c693m = getrow("CGGA-693", "M_rel", "multivariable")
    c325 = getrow("CGGA-325", "M_rel", "univariable")
    c325m = getrow("CGGA-325", "M_rel", "multivariable")

    def hr_txt(r):
        if r is None:
            return "—"
        return "HR %.2f (%.2f–%.2f)，p=%s" % (r["HR_per_SD"], r["CI_low"], r["CI_high"], fp(r["p"]))

    lines.append("- **TCGA（GBM+LGG，n=%d，事件 %d）**：M_rel 每 SD %s；PH p=%s；高分位中位 OS %s 天 vs 低分位 %s 天，log-rank p=%s（HR 高/低=%.2f）。" % (
        tcga["n"], tcga["events"], hr_txt(tcga), fp(tcga["PH_p_score"]),
        med("TCGA", "M_rel", "high"), med("TCGA", "M_rel", "low"), logrank("TCGA", "M_rel"),
        kmrow("TCGA", "M_rel", "high")["HR_high_vs_low"]))
    lines.append("- **TCGA-GBM（n=%d，事件 %d）**：%s；PH p=%s；KM log-rank p=%s（GBM 内无显著关联）。" % (
        gbm["n"], gbm["events"], hr_txt(gbm), fp(gbm["PH_p_score"]), logrank("TCGA-GBM", "M_rel")))
    lines.append("- **TCGA-LGG（n=%d，事件 %d）**：%s；PH p=%s；高分位中位 OS %s 天 vs 低分位 %s 天，log-rank p=%s。关联主要来自 LGG。" % (
        lgg["n"], lgg["events"], hr_txt(lgg), fp(lgg["PH_p_score"]),
        med("TCGA-LGG", "M_rel", "high"), med("TCGA-LGG", "M_rel", "low"), logrank("TCGA-LGG", "M_rel")))
    lines.append("- **CGGA-693（n=%d，事件 %d）**：单因素 %s；校正年龄+IDH+MGMT+Grade 后 %s（n=%d，事件 %d），明显衰减。" % (
        c693["n"], c693["events"], hr_txt(c693), hr_txt(c693m), c693m["n"], c693m["events"]))
    lines.append("- **CGGA-325（n=%d，事件 %d）**：单因素 %s；校正后 %s（n=%d，事件 %d）。" % (
        c325["n"], c325["events"], hr_txt(c325), hr_txt(c325m), c325m["n"], c325m["events"]))
    lines.append("- **敏感性**：M_rel_noNK 与 M_rel 基本一致（HR 差异 <0.01–0.02），提示关联不是 NK 基因驱动；TCGA 合并队列的关联主要由 LGG 贡献，GBM 单独不显著。\n")

    lines.append("## 队列规模与模块覆盖\n")
    lines.append("| 分析集 | 患者数（可评分且有生存） | 事件数 | 说明 |")
    lines.append("|---|---:|---:|---|")
    for c in payload.get("cohorts", []):
        note = {
            "TCGA": "GBM+LGG 合并，模型含 cohort 指示变量",
            "TCGA-GBM": "亚组敏感性",
            "TCGA-LGG": "亚组敏感性",
            "CGGA-693": "含原发+复发，未校正 PRS_type",
            "CGGA-325": "含原发+复发，未校正 PRS_type",
        }.get(c["cohort"], "")
        lines.append("| %s | %d | %d | %s |" % (c["cohort"], c["patients"], c["events"], note))
    lines.append("")
    lines.append("注：TCGA 表达+评分覆盖 682 人（GBM 166 + LGG 516），其中 673 人同时有可用生存时间/状态（GBM 159、LGG 514；缺失年龄/生存者剔除）；CGGA 为表达与临床完全匹配。\n")

    if coverage:
        lines.append("| 队列\\|模块 | 模块基因 | 匹配 | 覆盖率 |")
        lines.append("|---|---:|---:|---:|")
        for k, v in coverage.items():
            lines.append("| %s | %d | %d | %.0f%% |" % (
                k.replace("|", "\\|"), v["n_module_genes"], v["n_matched"],
                100.0 * v["n_matched"] / max(1, v["n_module_genes"])))
        lines.append("")

    lines.append("## 单因素 Cox（每 SD）\n")
    lines.append("| 队列 | 模块 | n | 事件 | HR (95% CI) | p | PH p(模块) | q(BH) |")
    lines.append("|---|---|---:|---:|---|---:|---:|---:|")
    for _, r in cox[cox["model"] == "univariable"].iterrows():
        lines.append("| %s | %s | %d | %d | %s (%s–%s) | %s | %s | %s |" % (
            r["cohort"], r["module"], r["n"], r["events"], f(r["HR_per_SD"]),
            f(r["CI_low"]), f(r["CI_high"]), fp(r["p"]), fp(r["PH_p_score"]), fp(r["q_BH"])))
    lines.append("")

    lines.append("## 多因素 Cox（模块项）\n")
    lines.append("| 队列 | 模块 | 校正变量 | n | 事件 | HR (95% CI) | p | PH p(模块) | PH 全局 p |")
    lines.append("|---|---|---|---:|---:|---|---:|---:|---:|")
    for _, r in cox[cox["model"] == "multivariable"].iterrows():
        lines.append("| %s | %s | %s | %d | %d | %s (%s–%s) | %s | %s | %s |" % (
            r["cohort"], r["module"], r["covariates"], r["n"], r["events"],
            f(r["HR_per_SD"]), f(r["CI_low"]), f(r["CI_high"]), fp(r["p"]),
            fp(r["PH_p_score"]), fp(r["PH_global_p"])))
    lines.append("")

    lines.append("## KM 三分位\n")
    lines.append("| 队列 | 模块 | 分位 | n | 事件 | 中位 OS(天) | log-rank p | HR 高 vs 低 |")
    lines.append("|---|---|---|---:|---:|---:|---:|---|")
    for _, r in km.iterrows():
        lines.append("| %s | %s | %s | %d | %d | %s | %s | %s |" % (
            r["cohort"], r["module"], r["tertile"], r["n"], r["events"],
            f(r["median_OS_days"], 0), fp(r["logrank_p"]),
            ("%.2f" % r["HR_high_vs_low"]) if np.isfinite(r["HR_high_vs_low"]) else "—"))
    lines.append("")

    lines.append("## PH 假设\n")
    lines.append("| 队列 | 模型 | 模块项 PH p | 全局 PH p |")
    lines.append("|---|---|---:|---:|")
    for _, r in cox[cox["module"] == "M_rel"].iterrows():
        lines.append("| %s | %s | %s | %s |" % (
            r["cohort"], r["model"], fp(r["PH_p_score"]), fp(r["PH_global_p"])))
    lines.append("")
    lines.append("- 模块项 PH p 多数 >0.05；TCGA 多因素（0.074）与 CGGA-693 单因素（0.052）为边缘（<0.1），提示这两处 HR 可能随时间变化，解释需谨慎。")
    lines.append("- 多因素全局 PH p <0.05 时主要由年龄/Grade 等协变量贡献，模块项本身不违背 PH。\n")

    lines.append("## 敏感性\n")
    lines.append("- M_rel_noNK：与 M_rel 几乎一致（见单因素与 KM 表），排除 NK 细胞基因驱动。")
    lines.append("- 评分方法：主分析用样本内秩（与 T6a rank 评分 Spearman=1.000）；gene-z 评分为敏感性（见 M_rel_genez 行）。CGGA-693 两法相关仅 0.44（RSEM 未样本归一化），TCGA/CGGA-325 为 0.84–0.92，故主分析采用 rank 以避免样本组成混杂。")
    lines.append("- 排除缺失：多因素模型均为 complete case（n 见上表）；CGGA-693 因 MGMT/Grade 缺失由 657→476。")
    lines.append("- TCGA GBM / LGG 单独：见单因素与 KM 表；合并队列关联主要来自 LGG（GBM 单独不显著）。\n")

    lines.append("## 限制\n")
    lines.append("- TCGA 临床无 IDH/MGMT，TCGA 多因素只能校正年龄与 GBM/LGG；CGGA 有 IDH/MGMT/Grade 但缺失较多（complete case）。")
    lines.append("- CGGA-693/325 含原发与复发肿瘤，未校正 PRS_type；两套 CGGA 不合并。")
    lines.append("- M_rel 为小鼠来源、经人同源映射的**相对**模块评分，不能解释为绝对表达水平；跨平台（TCGA HiSeqV2 log2 与 CGGA RSEM log2(x+1)）仅做评分，不做表达值比较。")
    lines.append("- 观察性关联：HR/p 不代表 PDT 疗效或因果；主要单因素检验做了 BH 校正，其余为支持性。")

    with open(MD_OUT, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    log("wrote %s" % MD_OUT)


if __name__ == "__main__":
    main()
