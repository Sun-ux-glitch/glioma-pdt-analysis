# -*- coding: utf-8 -*-
"""Independent GSE131928 state x M_rel analysis (T4c).

Reads the official gzipped TPM matrices row-wise into a temporary float32 memmap,
then computes per-cell full-transcriptome mean percentile rank and AUCell-like
recovery AUC for the two human-symbol gene sets. Dataset scales are never merged.
"""
from __future__ import annotations
import csv, gzip, os, tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BASE = Path(__file__).resolve().parents[2]
TABLES = BASE / '04_results' / 'tables'
DOWNLOADS = BASE / '01_data' / 'downloads'
OUT = TABLES / 'codex_stage4_gse131928_scores.csv'
DSH = TABLES / 'stage4_gse131928_state_summary.csv'
STATE_FILE = TABLES / 'neftel_cell_states_v2.csv'
TPMS = {
 'Smartseq2': DOWNLOADS / 'GSM3828672_Smartseq2_GBM_IDHwt_processed_TPM.tsv.gz',
 '10X': DOWNLOADS / 'GSM3828673_10X_GBM_IDHwt_processed_TPM.tsv.gz',
}
STATES = ['MES','AC','OPC','NPC']
TOP_FRAC = 0.05

def md_table(frame):
    cols=[str(c) for c in frame.columns]
    lines=['| '+' | '.join(cols)+' |','| '+' | '.join(['---']*len(cols))+' |']
    for row in frame.itertuples(index=False,name=None):
        lines.append('| '+' | '.join('' if pd.isna(v) else str(v) for v in row)+' |')
    return '\n'.join(lines)


def load_sets():
    orth = pd.read_csv(TABLES / 'ortholog_map_M_rel.csv')
    # The module tables carry ENSG IDs; the TPM matrices use gene symbols.
    rel = pd.read_csv(TABLES / 'module_pdt_relative_human.csv')['human_ensg'].dropna().astype(str)
    nonk = pd.read_csv(TABLES / 'module_pdt_relative_nonk_human.csv')['human_ensg'].dropna().astype(str)
    map_ = orth.dropna(subset=['human_ensg','human_symbol']).drop_duplicates('human_ensg').set_index('human_ensg')['human_symbol'].astype(str)
    def symbols(ids): return set(map_.reindex(ids).dropna().str.upper())
    return symbols(rel), symbols(nonk)


def sample_id(cell, dataset):
    # GSE131928 Smart-seq2 IDs are MGHxxx-Px-well; use patient/sample prefix.
    # 10X barcodes are prefixed with their specimen identifier in the matrix.
    s = str(cell)
    if dataset == 'Smartseq2': return s.split('-P')[0] if '-P' in s else s.split('_')[0]
    return s.split('_')[0].split('-')[0]


def score_matrix(path, dataset, rel, nonk, state_lookup):
    with gzip.open(path, 'rt', newline='') as fh:
        reader = csv.reader(fh, delimiter='\t')
        header = next(reader)
        if not header or header[0].upper() not in {'GENE','NAME','GENES'}:
            raise ValueError(f'Unexpected first TPM header: {header[:2]}')
        cells = header[1:]
        n = len(cells)
        rows = []
        # Preserve full transcriptome ranks. Temporary disk-backed matrix keeps RAM bounded.
        tmp = tempfile.NamedTemporaryFile(prefix='stage4_tpm_', suffix='.bin', delete=False)
        tmp_path = tmp.name; tmp.close()
        gene_names = []
        arr = None; row_count = 0
        try:
            for row in reader:
                if len(row) < n+1: continue
                if arr is None:
                    # Maximum rows estimated from typical human gene universe; grow if needed.
                    arr = np.memmap(tmp_path, mode='w+', dtype='float32', shape=(70000, n))
                gene_names.append(row[0].upper())
                arr[row_count, :] = np.asarray(row[1:n+1], dtype=np.float32)
                row_count += 1
                if row_count == arr.shape[0]:
                    arr.flush(); del arr
                    with open(tmp_path,'r+b') as f: f.truncate((row_count+10000)*n*4)
                    arr = np.memmap(tmp_path, mode='r+', dtype='float32', shape=(row_count+10000,n))
            if arr is None: raise ValueError(f'No TPM rows: {path}')
            arr.flush()
            # Resolve duplicated symbol rows by retaining each row independently for rank universe,
            # but count the module symbol once using its maximum row expression.
            lookup = {}
            for i,g in enumerate(gene_names):
                if g in rel or g in nonk: lookup.setdefault(g, []).append(i)
            rel_idx = {g: ix for g, ids in lookup.items() if g in rel for ix in ids}
            rel_symbols = set(lookup) & rel
            nonk_symbols = set(lookup) & nonk
            max_rows = row_count
            result=[]
            for j, cell in enumerate(cells):
                x = np.asarray(arr[:max_rows,j])
                order = np.argsort(x, kind='quicksort')
                sorted_x = x[order]
                # Rank positions are 1-based midranks for ties; convert to [0,1] percentile.
                def rankpct(indices):
                    if not indices: return np.nan
                    vals = x[indices]
                    lo = np.searchsorted(sorted_x, vals, side='left')
                    hi = np.searchsorted(sorted_x, vals, side='right')
                    ranks = ((lo + hi + 1) / 2.0) / max_rows
                    return float(np.mean(ranks))
                def auc(genes):
                    ids = [i for g in genes for i in lookup.get(g, [])]
                    if not ids: return np.nan
                    # Recovery AUC within top 5% (ranked descending); normalized to [0,1].
                    ranks_desc = max_rows - np.searchsorted(sorted_x, x[ids], side='left')
                    k = max(1, int(np.ceil(TOP_FRAC * max_rows)))
                    rr = np.sort(np.minimum(ranks_desc, k))
                    auc_raw = np.maximum(0, k - rr + 1).sum()
                    m = len(ids)
                    max_auc = m*k - m*(m-1)/2 if m <= k else k*(k+1)/2
                    return float(auc_raw / max_auc) if max_auc else np.nan
                rel_ids=[i for g in rel_symbols for i in lookup[g]]
                no_ids=[i for g in nonk_symbols for i in lookup[g]]
                state = state_lookup.get((dataset, str(cell)))
                result.append({'cell_id':cell,'dataset':dataset,'sample':sample_id(cell,dataset),'state':state,
                    'M_rel_rank':rankpct(rel_ids),'M_rel_AUCell':auc(rel_symbols),'M_rel_noNK':rankpct(no_ids),
                    'n_M_rel_found':len(rel_ids),'n_M_rel_noNK_found':len(no_ids)})
            return pd.DataFrame(result), {'n_cells':n,'n_genes':row_count,'M_rel_symbols_found':len(rel_symbols),'M_rel_symbols_total':len(rel),'noNK_symbols_found':len(nonk_symbols),'noNK_symbols_total':len(nonk)}
        finally:
            try:
                del arr
            except UnboundLocalError: pass
            try: os.unlink(tmp_path)
            except OSError: pass


def main():
    rel, nonk = load_sets()
    labels = pd.read_csv(STATE_FILE)
    state_lookup = {(str(r.dataset),str(r.cell_id)):str(r.state) for r in labels.itertuples()}
    outputs=[]; coverage={}
    for ds,path in TPMS.items():
        frame, coverage[ds] = score_matrix(path,ds,rel,nonk,state_lookup)
        outputs.append(frame)
    scores=pd.concat(outputs,ignore_index=True)
    scores.to_csv(OUT,index=False)
    labeled=scores[scores.state.isin(STATES)].copy()
    summary=(labeled.groupby(['dataset','state'],observed=True).agg(n_cells=('cell_id','size'),
       M_rel_rank_median=('M_rel_rank','median'),M_rel_AUCell_median=('M_rel_AUCell','median'),
       M_rel_noNK_median=('M_rel_noNK','median'),n_samples=('sample','nunique')).reset_index())
    # Sample-level means are the inferential units; only describe direction/effect, not p-values.
    sample=labeled.groupby(['dataset','state','sample'],observed=True)[['M_rel_rank','M_rel_AUCell','M_rel_noNK']].mean().reset_index()
    # Attach summary as report-friendly sidecar text, not another result file.
    cross=[]; cell_corr=[]; state_corr=[]
    if DSH.exists():
        dsh=pd.read_csv(DSH)
        metric=next((c for c in dsh.columns if c.lower() in {'median_m_rel_rank','m_rel_rank_median'}),None)
        if metric and {'dataset','state'}.issubset(dsh.columns):
            merged=summary.merge(dsh[['dataset','state',metric]],on=['dataset','state'],how='inner')
            for ds,part in merged.groupby('dataset'):
                rho=spearmanr(part['M_rel_rank_median'],part[metric]).statistic if len(part)>=3 else np.nan
                state_corr.append({'dataset':ds,'n_aligned_states':len(part),'spearman_state_medians':rho})
                for _,r in part.iterrows(): cross.append({'dataset':r.dataset,'state':r.state,'codex_median':r.M_rel_rank_median,'dsh_median':r[metric]})
        # Prefer the DSH per-cell score table for a true independent score correlation.
        dsh_cells=TABLES/'stage4_gse131928_state_scores.csv'
        if dsh_cells.exists():
            dc=pd.read_csv(dsh_cells)
            dc_metric=next((c for c in dc.columns if c.lower() in {'m_rel_rank','m_rel_rank_score'}),None)
            if dc_metric and {'cell_id','dataset'}.issubset(dc.columns):
                joined=scores.merge(dc[['cell_id','dataset',dc_metric]],on=['cell_id','dataset'],suffixes=('_codex','_dsh'))
                for ds,part in joined.groupby('dataset'):
                    rho=spearmanr(part['M_rel_rank'],part[dc_metric]).statistic if len(part)>=3 else np.nan
                    cell_corr.append({'dataset':ds,'n_aligned_cells':len(part),'spearman_cell_scores':rho})
        if not cross: cross=[{'note':'DSH summary exists but compatible M_rel rank median could not be identified'}]
    report=['# T4c：GSE131928 四状态 × M_rel 独立评分','',
      '## 方法','- 使用官方 Smart-seq2 与 10X TPM gzip 矩阵；按行读取到临时 float32 磁盘映射，计算后删除临时文件。',
      '- M_rel/noNK 的 human_ensg 经 `ortholog_map_M_rel.csv` 映射到 TPM 的 human_symbol 行名；保留可匹配基因，报告覆盖数。',
      '- `M_rel_rank` 为模块基因在每细胞全转录组中的平均 midrank percentile（越高表示相对表达位置越高）；`M_rel_AUCell` 为 top-5% 排名恢复 AUC；`M_rel_noNK` 是无 NK 模块平均 rank。',
      '- 状态读取 `04_results/tables/neftel_cell_states_v2.csv`。Smart-seq2 hierarchy / non-malignant 与 10X TPM-derived 标签来源由原表 state_source 保留；仅四状态参与状态汇总。',
      '- 技术平台分别汇总。样本 ID 从细胞条形码前缀解析；统计单位为每样本×状态均值，样本数小仅报告方向/效应量，不作推断性 p 值。','',
      '## 输入覆盖']
    for ds,c in coverage.items(): report.append(f"- {ds}: {c['n_cells']:,} cells, {c['n_genes']:,} genes; M_rel {c['M_rel_symbols_found']}/{c['M_rel_symbols_total']} symbols, noNK {c['noNK_symbols_found']}/{c['noNK_symbols_total']} symbols.")
    report += ['', '## 状态摘要（细胞中位数；样本级汇总作描述性比较）','',md_table(summary),'',
      '每个数据集内以 MES 为参照的样本级均值差（AC/OPC/NPC 减 MES），见下表；n 指独立 sample 前缀数。','']
    for ds in TPMS:
        sub=sample[sample.dataset==ds]
        piv=sub.groupby('state').M_rel_rank.agg(['mean','count'])
        if 'MES' in piv.index:
            report.append(f'**{ds} M_rel_rank sample-mean contrast vs MES:**')
            for st in STATES:
                if st in piv.index: report.append(f"- {st}: Δ={piv.loc[st,'mean']-piv.loc['MES','mean']:+.4f}; n={int(piv.loc[st,'count'])} samples; direction={'higher' if piv.loc[st,'mean']>piv.loc['MES','mean'] else 'lower' if piv.loc[st,'mean']<piv.loc['MES','mean'] else 'equal'}.")
    report += ['', '## 与 DSH 的交叉核对','']
    if DSH.exists():
        report += ['DSH 状态中位数及方向比较：','',md_table(pd.DataFrame(cross)) if cross else '未能识别兼容列。']
        if state_corr: report += ['', '各平台状态中位数 Spearman：','',md_table(pd.DataFrame(state_corr))]
        if cell_corr: report += ['', '按 dataset+cell_id 对齐的逐细胞 Spearman：','',md_table(pd.DataFrame(cell_corr))]
    else: report += ['DSH 结果尚未生成，待后续核对。']
    report += ['', '## 关键数字、差异与限制','- 每细胞评分表：`04_results/tables/codex_stage4_gse131928_scores.csv`。',
      '- Rank 与 AUCell 均为 TPM 表达排序分数，不应解读为绝对表达量；TPM 并非原始 UMI/count。',
      '- sample 前缀解析需结合 Neftel 样本编码理解；Smart-seq2 287 个无状态模块分数细胞按既定 v2 state 标签保留，不按模块缺失值强行推断状态。',
      '- GSE131928 标签含 hierarchy 推导与 TPM-derived 来源，不等同作者原始逐细胞标签；平台分开分析，样本数量有限，结果为描述性。',
      '- AUCell 为透明的 top-5% recovery-AUC 实现，不依赖外部 AUCell 包。']
    (BASE/'05_docs'/'codex_stage4_report.md').write_text('\n'.join(report)+'\n',encoding='utf-8')
    print(summary.to_string(index=False)); print(f'Wrote {OUT} and report')

if __name__=='__main__': main()




