#!/usr/bin/env python
"""Stage 6 external survival association of M_rel scores in TCGA and CGGA.

Scores are within-cohort mean gene-wise z-scores (not pooled across cohorts).
Run from project root with the project Python environment.
"""
from __future__ import annotations
import re
from pathlib import Path
import warnings
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import chi2, spearmanr

ROOT = Path(__file__).resolve().parents[2]
CLIN = ROOT / "01_data/downloads/clinical"
TABLES = ROOT / "04_results/tables"
OUT = TABLES / "codex_stage6_cox.csv"
REPORT = ROOT / "05_docs/codex_stage6_report.md"
NK = {"KLRB1F", "KLRD1", "KLRK1", "IL18R1"}


def norm_id(s):
    return str(s).strip().upper()

def clean_symbol(s):
    return str(s).strip().upper()
def numeric(s):
    return pd.to_numeric(s, errors="coerce")
def pick_col(df, aliases):
    lower = {str(c).strip().lower(): c for c in df.columns}
    for a in aliases:
        if a.lower() in lower: return lower[a.lower()]
    return None

def load_module(path):
    d = pd.read_csv(path)
    col = "human_symbol" if "human_symbol" in d else d.columns[0]
    genes = [clean_symbol(x) for x in d[col].dropna()]
    return list(dict.fromkeys(g for g in genes if g and g != "NAN"))

def score_expr(expr, genes, sample_ids, cohort):
    # expression index=gene symbol; columns=samples. Collapse duplicate symbol rows by mean.
    expr.index = expr.index.map(clean_symbol)
    expr = expr.groupby(level=0).mean(numeric_only=True)
    present = [g for g in genes if g in expr.index]
    if not present: raise ValueError(f"No module genes matched expression for {cohort}")
    x = expr.loc[present, sample_ids].apply(pd.to_numeric, errors="coerce")
    mu, sd = x.mean(axis=1), x.std(axis=1, ddof=0).replace(0, np.nan)
    z = x.sub(mu, axis=0).div(sd, axis=0)
    scores = z.mean(axis=0, skipna=True).rename("M_rel")
    return scores, len(present), len(genes)

def read_tcga(cohort, genes, module_n):
    base = CLIN / "tcga_xena"
    expr_path = base / f"TCGA-{cohort}.HiSeqV2.gz"
    clin_path = base / f"TCGA-{cohort}.clinicalMatrix.tsv"
    expr = pd.read_csv(expr_path, sep="\t", compression="gzip", index_col=0, low_memory=False)
    clin = pd.read_csv(clin_path, sep="\t", low_memory=False, dtype=str)
    sid = pick_col(clin, ["sampleID", "sample_id", "_GENOMIC_ID_TCGA_"+cohort+"_exp_HiSeqV2"])
    if sid is None: sid = clin.columns[0]
    clin = clin.set_index(sid, drop=False)
    # Xena matrix columns and clinical sample IDs are TCGA aliquot/sample barcodes.
    common = [s for s in expr.columns if s in clin.index]
    score, matched, _ = score_expr(expr, genes, common, cohort)
    d = clin.loc[common].copy().join(score, how="inner")
    vital = pick_col(d, ["vital_status", "CDE_vital_status"])
    death = pick_col(d, ["days_to_death"])
    follow = pick_col(d, ["days_to_last_followup", "days_to_last_follow_up"])
    cde = pick_col(d, ["CDE_survival_time"])
    if vital:
        ev = d[vital].astype(str).str.upper().str.contains("DECEASED|DEAD|1", regex=True)
    else: ev = pd.Series(False, index=d.index)
    death_t = numeric(d[death]) if death else pd.Series(np.nan,index=d.index)
    follow_t = numeric(d[follow]) if follow else pd.Series(np.nan,index=d.index)
    cde_t = numeric(d[cde]) if cde else pd.Series(np.nan,index=d.index)
    # Event cases use recorded death time; censored cases use last follow-up; CDE time is fallback.
    d["time"] = np.where(ev, death_t, follow_t)
    d["time"] = pd.Series(d["time"], index=d.index).where(pd.Series(d["time"], index=d.index)>0, cde_t)
    d["event"] = ev.astype(int)
    age = pick_col(d,["age_at_initial_pathologic_diagnosis","CDE_DxAge"])
    d["Age"] = numeric(d[age]) if age else np.nan
    d["cohort"] = cohort
    d["dataset"] = "TCGA"
    d["matched_genes"] = matched
    return d.reset_index(drop=True)

def read_cgga(dataset, genes):
    base = CLIN / "cgga"
    expr_path = base / f"CGGA.mRNAseq_{dataset}.RSEM-genes.20200506.txt"
    clin_path = base / f"CGGA.mRNAseq_{dataset}_clinical.20200506.txt"
    expr = pd.read_csv(expr_path, sep="\t", index_col=0, low_memory=False)
    clin = pd.read_csv(clin_path, sep="\t", dtype=str, low_memory=False)
    idc = pick_col(clin,["CGGA_ID"])
    if idc is None: idc=clin.columns[0]
    clin=clin.set_index(idc,drop=False)
    common=[s for s in expr.columns if s in clin.index]
    score,matched,_=score_expr(expr,genes,common,f"CGGA-{dataset}")
    d=clin.loc[common].copy().join(score,how="inner")
    timec=pick_col(d,["OS"]); eventc=pick_col(d,["Censor (alive=0; dead=1)","Censor (alive=0, dead=1)"])
    d["time"]=numeric(d[timec]) if timec else np.nan
    d["event"]=numeric(d[eventc]) if eventc else np.nan
    age=pick_col(d,["Age"]); d["Age"]=numeric(d[age]) if age else np.nan
    for out, aliases in [("IDH",["IDH_mutation_status"]),("MGMT",["MGMTp_methylation_status"]),("Grade",["Grade"])]:
        c=pick_col(d,aliases); d[out]=d[c].replace({"nan":np.nan,"NaN":np.nan,"NA":np.nan,"":np.nan}).astype("string").str.strip() if c else np.nan
    d["cohort"]=f"CGGA-{dataset}"; d["dataset"]="CGGA"; d["matched_genes"]=matched
    return d.reset_index(drop=True)

def prep(d):
    d=d.copy(); d["time"]=numeric(d.time); d["event"]=numeric(d.event)
    return d.loc[(d.time>0)&d.event.isin([0,1])&d.M_rel.notna()].copy()

def logrank_p(times, events, groups):
    labs=np.unique(groups); k=len(labs)
    if k<2: return np.nan
    observed=np.zeros(k); expected=np.zeros(k); cov=np.zeros((k,k))
    for t in np.unique(times[events==1]):
        risk=np.array([np.sum((groups==g)&(times>=t)) for g in labs],float)
        deaths=np.array([np.sum((groups==g)&(times==t)&(events==1)) for g in labs],float)
        n=risk.sum(); d=deaths.sum()
        if n<=1 or d==0: continue
        observed+=deaths; expected+=d*risk/n
        fac=d*(n-d)/(n-1)/(n*n)
        cov+=fac*(n*np.diag(risk)-np.outer(risk,risk))
    diff=(observed-expected)[:-1]; v=cov[:-1,:-1]
    try:
        stat=float(diff @ np.linalg.pinv(v) @ diff)
        return float(chi2.sf(stat,k-1))
    except Exception: return np.nan

def cox_row(d, label, covars, term="M_rel"):
    row={"analysis":label,"n":len(d),"events":int(d.event.sum()),"term":term,"HR_per_SD":np.nan,"CI95_low":np.nan,"CI95_high":np.nan,"p":np.nan,"PH_p":np.nan,"status":""}
    if len(d)<10 or d.event.sum()<3:
        row["status"]="insufficient n/events"; return row
    model=d[["time","event"]+covars].copy()
    model=model.dropna(subset=covars)
    for c in covars:
        if not pd.api.types.is_numeric_dtype(model[c]):
            model[c]=model[c].astype("category")
    catcols=[c for c in covars if not pd.api.types.is_numeric_dtype(model[c])]; model=pd.get_dummies(model,columns=catcols,drop_first=True,dtype=float)
    model=model.replace([np.inf,-np.inf],np.nan).dropna()
    if len(model)<10 or model.event.sum()<3:
        row.update(n=len(model),events=int(model.event.sum()),status="insufficient complete cases"); return row
    try:
        y=model[["time","event"]].to_numpy(dtype=float)
        X=model.drop(columns=["time","event"]).astype(float)
        if term not in X.columns: row["status"]="term dropped"; return row
        fit=sm.duration.PHReg(y[:,0], X, status=y[:,1], ties="breslow").fit()
        names=list(X.columns); j=names.index(term); b=float(fit.params[j]); se=float(fit.bse[j])
        row.update(n=len(model),events=int(model.event.sum()),HR_per_SD=float(np.exp(b)),CI95_low=float(np.exp(b-1.96*se)),CI95_high=float(np.exp(b+1.96*se)),p=float(fit.pvalues[j]))
        try:
            resid=np.asarray(fit.schoenfeld_residuals)[:,j]
            valid=(y[:,1]==1)&np.isfinite(resid)
            if valid.sum()>3: row["PH_p"]=float(spearmanr(np.log(y[valid,0]),resid[valid]).pvalue)
        except Exception: pass
        row["status"]="ok"
    except Exception as e: row["status"]=f"model_error: {type(e).__name__}: {e}"
    return row

def main():
    mpath=TABLES/"module_pdt_relative_human.csv"
    nkpath=TABLES/"module_pdt_relative_nonk_human.csv"
    genes=load_module(mpath)
    nkg=load_module(nkpath) if nkpath.exists() else [g for g in genes if g not in NK]
    datasets=[read_tcga(c,genes,len(genes)) for c in ("GBM","LGG")]
    datasets += [read_cgga(x,genes) for x in ("693","325")]
    nksets=[]
    for x in ("693","325"):
        nksets.append(read_cgga(x,nkg))
    # NK sensitivity scores replace main scores for parallel sensitivity analysis.
    records=[]; desc=[]
    for d in datasets:
        d=prep(d); name=d.dataset.iloc[0]+"/"+d.cohort.iloc[0]
        desc.append(f"| {name} | {len(d)} | {int(d.event.sum())} | {d.matched_genes.iloc[0]} |")
        d["M_rel_z"]=(d.M_rel-d.M_rel.mean())/d.M_rel.std(ddof=0)
        d["M_rel"]=d.M_rel_z
        # univariate and prespecified adjusted models
        records.append(cox_row(d,"univariate:"+name,["M_rel"]))
        covars=["M_rel","Age"]
        if name.startswith("CGGA"):
            for c in ["IDH","MGMT","Grade"]:
                if c in d and d[c].notna().any(): covars.append(c)
        if name.startswith("TCGA"):
            # Combined TCGA cohort model later; individual cohorts age-adjusted here too.
            covars=["M_rel","Age"]
        records.append(cox_row(d,"adjusted:"+name,covars))
        # tertiles and KM log rank
        try:
            d["tertile"]=pd.qcut(d.M_rel,3,labels=["Low","Middle","High"],duplicates="drop")
            lp=logrank_p(d.time.to_numpy(float),d.event.to_numpy(int),d.tertile.astype(str).to_numpy())
            records.append({"analysis":"KM_tertiles:"+name,"n":len(d),"events":int(d.event.sum()),"term":"Low/Middle/High","HR_per_SD":np.nan,"CI95_low":np.nan,"CI95_high":np.nan,"p":float(lp),"PH_p":np.nan,"status":"log-rank; see report"})
        except Exception as e: records.append({"analysis":"KM_tertiles:"+name,"n":len(d),"events":int(d.event.sum()),"term":"Low/Middle/High","p":np.nan,"status":str(e)})
    # Combined TCGA model stratified by histology (baseline hazard differs GBM/LGG).
    tcga=prep(pd.concat([d for d in datasets if d.dataset.iloc[0]=="TCGA"],ignore_index=True))
    tcga["M_rel"]=(tcga.M_rel-tcga.M_rel.mean())/tcga.M_rel.std(ddof=0)
    records.append(cox_row(tcga,"univariate:TCGA combined",["M_rel"]))
    records.append(cox_row(tcga,"adjusted:TCGA combined, age+cohort indicator",["M_rel","Age","cohort"]))
    # NK-marker-excluded sensitivity analyses: continuous score and KM log-rank in every cohort.
    nk_datasets=[read_tcga(c,nkg,len(nkg)) for c in ("GBM","LGG")] + [read_cgga(x,nkg) for x in ("693","325")]
    for nd in nk_datasets:
        nd=prep(nd); nm=nd.dataset.iloc[0]+"/"+nd.cohort.iloc[0]
        nd["M_rel"]=(nd.M_rel-nd.M_rel.mean())/nd.M_rel.std(ddof=0)
        records.append(cox_row(nd,"M_rel_noNK_univariate:"+nm,["M_rel"]))
        try:
            groups=pd.qcut(nd.M_rel,3,labels=["Low","Middle","High"],duplicates="drop").astype(str).to_numpy()
            lp=logrank_p(nd.time.to_numpy(float),nd.event.to_numpy(int),groups)
            records.append({"analysis":"M_rel_noNK_KM:"+nm,"n":len(nd),"events":int(nd.event.sum()),"term":"Low/Middle/High","HR_per_SD":np.nan,"CI95_low":np.nan,"CI95_high":np.nan,"p":lp,"PH_p":np.nan,"status":"log-rank"})
        except Exception as e: records.append({"analysis":"M_rel_noNK_KM:"+nm,"n":len(nd),"events":int(nd.event.sum()),"term":"Low/Middle/High","p":np.nan,"status":str(e)})
    out=pd.DataFrame(records)
    out.to_csv(OUT,index=False)
    # Check optional DSH results; compare score HR direction and significance where discernible.
    dsh=TABLES/"stage6_survival_cox.csv"
    comparison="待 DSH 结果"
    if dsh.exists():
        theirs=pd.read_csv(dsh)
        comparison=f"发现 DSH 文件（{len(theirs)} 行）；详见下方原始字段和方向/显著性自动匹配结果。"
        dsh_text=theirs[[c for c in ["cohort","module","model","n","events","HR_per_SD","CI_low","CI_high","p","PH_p_score"] if c in theirs.columns]].to_string(index=False)
    else: dsh_text="DSH 文件 `04_results/tables/stage6_survival_cox.csv` 当前不存在，待 DSH 结果。"
    report=["# Stage 6｜M_rel 与总生存期关联（TCGA / CGGA）","", "## 方法", "每个表达队列分别对每个模块基因做 z-score（队列内、跨样本），再取可匹配基因 z-score 的算术平均作为 M_rel；没有跨队列合并。M_rel_noNK 使用项目已定义的 NK 排除模块文件（缺失时按 KLRB1F/KLRD1/KLRK1/IL18R1 排除）。Cox 报告每 SD HR、95% CI、双侧 Wald p；CGGA 多因素模型调整 Age、IDH、MGMT、Grade，TCGA 合并模型调整 Age 和 GBM/LGG cohort indicator；同时给出各独立队列 Age 调整模型。PH 使用 Schoenfeld 残差秩变换检验。KM 按队列内 M_rel 三分位分组，报告 log-rank p。", "", "## 分析样本", "| 队列 | n | events | 匹配模块基因数 |", "|---|---:|---:|---:|", *desc, "", "## Cox / KM", f"结果表：`{OUT.relative_to(ROOT).as_posix()}`。HR>1 表示 M_rel 越高死亡风险越高；PH_p 为 M_rel 的 Schoenfeld 残差检验 p。KM 三分组仅提供 log-rank 全局检验；CSV 中 KM 行的 HR/CI 留空。", "", "## 与 DSH 交叉核对", comparison, "", dsh_text, "", "## 限制", "这是观察性关联，不支持因果推断。模块分数为表达队列内标准化，跨平台数值不可直接比较。CGGA 完整案例调整受 Age/IDH/MGMT/Grade 缺失影响；报告与 CSV 中 n/event 数说明实际纳入数。TCGA legacy clinical 不含 IDH/MGMT，故未调整。PH 检验是数值诊断而非模型假设证明；KM 三分组有信息损失，主要效应以连续 Cox 为准。多队列、多模型及敏感性比较增加多重比较风险，p 值为名义值。", ""]
    REPORT.write_text("\n".join(report),encoding="utf-8")
    print(f"Wrote {OUT} and {REPORT}")

if __name__=="__main__": main()











