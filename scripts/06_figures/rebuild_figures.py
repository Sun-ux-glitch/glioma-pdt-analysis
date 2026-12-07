"""T9b: regenerate Figures 1–6 from frozen analysis data with Matplotlib."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
from textwrap import fill

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch
from matplotlib.ticker import FixedLocator, NullLocator, StrMethodFormatter
from matplotlib.transforms import offset_copy
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
TABLES = ROOT / '04_results/tables'
OUTPUT = ROOT / '04_results/figures_v2'
COUNTS = ROOT.parent / 'glioma_pdt_public_data/GSE218081/GSE218081_gene_count_matrix.txt.gz'
WIDTH, DPI = 180 / 25.4, 300
BLUE, ORANGE, GREEN = '#0072B2', '#D55E00', '#009E73'
SKY, GOLD, PINK = '#56B4E9', '#E69F00', '#CC79A7'
INK, MUTED, PALE, RULE = '#222222', '#54585C', '#B5B8BB', '#777C81'
GROUPS = {'DC': (MUTED, 'o'), 'DC+PS-PDT': (BLUE, '^'), 'DC+MTX': (ORANGE, 's')}
COHORTS = ['TCGA', 'TCGA-GBM', 'TCGA-LGG', 'CGGA-693', 'CGGA-325']
STATES = ['MES', 'AC', 'OPC', 'NPC']
REGIONS = {'bulk': ('Bulk', BLUE, 'o'), 'T1 contrast-enhancing': ('T1 enhancing', ORANGE, 's'),
           'infiltrating': ('Infiltrating', GREEN, '^'), 'necrotic': ('Necrotic', PINK, 'D'),
           'unannotated': ('Unannotated', MUTED, 'X')}


def style():
    from matplotlib import font_manager
    font_manager.findfont('Arial', fallback_to_default=False)
    mpl.rcParams.update({
        'font.family': 'Arial', 'font.size': 7, 'text.color': INK,
        'axes.labelsize': 8, 'axes.titlesize': 8, 'axes.labelpad': 3,
        'axes.labelcolor': INK, 'axes.edgecolor': RULE, 'axes.linewidth': .55,
        'axes.spines.top': False, 'axes.spines.right': False,
        'xtick.labelsize': 7, 'ytick.labelsize': 7, 'xtick.color': INK, 'ytick.color': INK,
        'xtick.major.size': 2.4, 'ytick.major.size': 2.4, 'xtick.major.width': .55,
        'ytick.major.width': .55, 'xtick.major.pad': 2.5, 'ytick.major.pad': 2.5,
        'legend.fontsize': 7, 'legend.frameon': False, 'legend.borderaxespad': 0,
        'figure.facecolor': 'white', 'axes.facecolor': 'white', 'figure.dpi': DPI,
        'pdf.fonttype': 42, 'pdf.compression': 9, 'svg.fonttype': 'none', 'savefig.dpi': DPI,
        'image.composite_image': False,
    })


def table(name):
    return pd.read_csv(TABLES / f'{name}.csv')


def canvas(height, **kwargs):
    fig = plt.figure(figsize=(WIDTH, height / 25.4), layout='constrained', **kwargs)
    fig.get_layout_engine().set(w_pad=4/72, h_pad=4/72, wspace=.055, hspace=.095)
    return fig


def point_offset(ax, x=0, y=0):
    return offset_copy(ax.transAxes, fig=ax.figure, x=x, y=y, units='points')


def panel(ax, letter, title):
    ax.text(0, 1, letter, transform=point_offset(ax, y=8), fontsize=9, fontweight='bold',
            ha='left', va='bottom')
    ax.text(0, 1, title, transform=point_offset(ax, x=14, y=8), fontsize=8, fontweight='bold',
            ha='left', va='bottom')


def reference(ax, x=None, y=None):
    props = dict(color=RULE, ls=(0, (3, 2.5)), lw=.65, zorder=0)
    if x is not None:
        ax.axvline(x, **props)
    if y is not None:
        ax.axhline(y, **props)


def marker(color, label, symbol='o'):
    return Line2D([], [], color=color, marker=symbol, linestyle='none', ms=4, label=label)


def no_y_ticks(ax):
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y', length=0)


def figure1():
    fig = canvas(83)
    axes = fig.subplots(2, 1)
    top, lower = axes
    for ax in axes:
        ax.set_axis_off()
    panel(top, 'a', 'Mouse discovery and human orthologue mapping')
    panel(lower, 'b', 'Human validation and clinical association')

    def card(ax, x, y, w, h, title, desc, edge, tint):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size=.016',
                                    transform=ax.transAxes, facecolor=tint, edgecolor=edge, lw=.8))
        ax.text(x + w/2, y + h*.69, title, transform=ax.transAxes, ha='center', va='center',
                fontsize=8, fontweight='bold')
        ax.text(x + w/2, y + h*.34, desc, transform=ax.transAxes, ha='center', va='center',
                linespacing=1.22)

    def arrow(ax, start, stop):
        ax.add_patch(FancyArrowPatch(start, stop, transform=ax.transAxes,
                                    arrowstyle='-|>', mutation_scale=9, lw=.8, color=RULE,
                                    shrinkA=0, shrinkB=0))

    card(top, .008, .245, .330, .67, 'GSE218081',
         'Mouse GL261 glioma DC co-culture\nDC alone / PS-PDT / MTX · 4 mice per group', BLUE, '#EEF5FA')
    card(top, .384, .245, .257, .67, 'Mouse expression modules',
         'M_shared: 69 genes\nM_rel: 240 genes', BLUE, '#EEF5FA')
    card(top, .687, .245, .305, .67, 'Human M_rel signature',
         '174 mapped human genes\nScored in independent datasets', GREEN, '#EFF7F4')
    arrow(top, (.343, .58), (.376, .58))
    arrow(top, (.646, .58), (.679, .58))
    # The returned arrow links the mapped signature to all four validation cards.
    validation = [
        ('GSE197543', 'Myeloid pseudobulk\n5 patients · 14 samples'),
        ('Adult GBM atlas', 'DCs from 13 donors\n12 after LODO'),
        ('GSE131928', 'Malignant states\n28 S2 / 10 10X samples'),
        ('GSE237183', 'Visium spatial profiles\n13 slices · 5 patients'),
    ]
    for i, (title, desc) in enumerate(validation):
        card(lower, .008 + i*.193, .16, .182, .73, title, desc, GREEN, '#EFF7F4')
    arrow(lower, (.773, .525), (.809, .525))
    card(lower, .817, .16, .175, .73, 'TCGA / CGGA',
         '682 TCGA patients\n693 / 325 CGGA patients', ORANGE, '#FAF1EA')
    return fig, list(axes), []


def place_volcano_labels(ax, hits, xlim, ylim):
    # Put labels in the empty headroom above the cloud, with one leader per hit.
    for side in (-1, 1):
        sub = hits[hits.log2FoldChange * side > 0].sort_values('log2FoldChange')
        anchors = [-.80, -.32] if side == -1 else [.32, .80]
        for a, row in zip(anchors, sub.itertuples()):
            ax.annotate(row.gene, (row.log2FoldChange, row.y), (a*xlim, ylim*.925),
                        textcoords='data', ha='center', va='bottom', color=INK,
                        arrowprops=dict(arrowstyle='-', color=RULE, lw=.5, shrinkA=2, shrinkB=2))


def figure2(counts_path):
    fig = canvas(133)
    axes = fig.subplots(2, 2, gridspec_kw={'height_ratios': [1, 1.22]})
    a, b, c, d = axes.flat
    for ax, letter, title in zip(axes.flat, 'abcd', ('Sample separation', 'PS-PDT versus MTX',
                                                   'Representative module genes', 'KEGG over-representation')):
        panel(ax, letter, title)
    design = table('gse218081_sample_design')
    pca = table('gse218081_pca').merge(design, left_on='sample', right_on='matrix_column', validate='1:1')
    if len(pca) != len(design) or set(pca.group) != set(GROUPS):
        raise ValueError('PCA and sample design do not match')
    for group, (color, symbol) in GROUPS.items():
        sub = pca[pca.group == group]
        a.scatter(sub.PC1, sub.PC2, s=22, color=color, marker=symbol, label=f'{group} (n={len(sub)})', zorder=3)
    audit = json.loads((ROOT / '04_results/logs/gse218081_audit.json').read_text(encoding='utf-8-sig'))
    pc1, pc2 = audit['pca_explained'][:2]
    a.set(xlabel=f'PC1 ({pc1:.1%})', ylabel=f'PC2 ({pc2:.1%})')
    # A top-left legend is clear of the 12 PCA points.
    a.legend(loc='upper left', bbox_to_anchor=(.045, .95), handletextpad=.35, labelspacing=.38)

    de = table('deseq2_full_PS_vs_MTX').dropna(subset=['log2FoldChange', 'padj']).copy()
    positive_q = de.loc[de.padj > 0, 'padj']
    de['y'] = -np.log10(de.padj.clip(lower=positive_q.min()))
    sig = (de.padj < .05) & (de.log2FoldChange.abs() >= 1)
    for selector, color in [(~sig, PALE), (sig & (de.log2FoldChange < 0), BLUE),
                            (sig & (de.log2FoldChange > 0), ORANGE)]:
        part = de.loc[selector]
        b.scatter(part.log2FoldChange, part.y, s=2.8, c=color, alpha=.40, lw=0)
    for x in [-1, 1]:
        reference(b, x=x)
    reference(b, y=-np.log10(.05))
    top = pd.concat([de.loc[sig & (side*de.log2FoldChange > 0)].nsmallest(2, 'padj') for side in [-1, 1]])
    xlim, ylim = de.log2FoldChange.abs().max()*1.055, de.y.max()*1.29
    b.scatter(top.log2FoldChange, top.y, s=13, facecolors='none', edgecolors=INK, lw=.65, zorder=5)
    place_volcano_labels(b, top, xlim, ylim)
    b.set(xlim=(-xlim, xlim), ylim=(-3, ylim), xlabel='log2 fold change (PS-PDT / MTX)', ylabel='-log10 adjusted P')

    counts = pd.read_csv(counts_path, sep='\t', index_col=0)
    order = [sample for group in GROUPS for sample in design.loc[design.group.eq(group)].sort_values('replicate').matrix_column]
    counts = counts.loc[:, order]
    if not counts.index.is_unique or len(order) != 12 or (counts.sum() <= 0).any():
        raise ValueError('Expected a unique-gene, 12-sample count matrix with nonzero libraries')
    shared = table('module_shared').mouse_gene.tolist()
    relative = table('module_pdt_relative').mouse_gene.tolist()
    genes = [g for g in shared if g in counts.index][:6] + [g for g in relative if g not in shared and g in counts.index][:6]
    if len(genes) != 12:
        raise ValueError('Insufficient representative module genes in count matrix')
    log = np.log2(1 + 1e6 * counts.loc[genes] / counts.sum())
    z = log.sub(log.mean(axis=1), axis=0).div(log.std(axis=1).replace(0, 1), axis=0)
    c.set_axis_off()
    hm = c.inset_axes([.20, .11, .64, .78])
    cb = c.inset_axes([.865, .22, .036, .50])
    cmap = LinearSegmentedColormap.from_list('gene-z', [BLUE, '#F6F6F6', ORANGE])
    im = hm.pcolormesh(z.to_numpy(), cmap=cmap, vmin=-2.5, vmax=2.5, edgecolors='white', linewidth=.20)
    hm.invert_yaxis()
    hm.set(xticks=np.arange(12)+.5, yticks=np.arange(12)+.5, yticklabels=genes)
    hm.set_xticklabels([str(r) for group in GROUPS for r in design.loc[design.group.eq(group)].sort_values('replicate').replicate])
    hm.tick_params(length=0)
    for spine in hm.spines.values():
        spine.set_visible(False)
    hm.axhline(6, color='white', lw=1.4)
    for j, (group, (color, _)) in enumerate(GROUPS.items()):
        hm.text((j+.5)/3, 1.036, group, transform=hm.transAxes, ha='center', va='bottom', color=color)
        if j:
            hm.axvline(4*j, color='white', lw=1.4)
    for y, name, color in [(.75, 'M_shared', MUTED), (.25, 'M_rel', BLUE)]:
        hm.text(-.282, y, name, transform=hm.transAxes, rotation=90, ha='center', va='center', color=color)
    colorbar = fig.colorbar(im, cax=cb, ticks=[-2, 0, 2])
    colorbar.set_label('Row z-score', labelpad=3)
    colorbar.outline.set_linewidth(.5)
    hm.set_xlabel('Replicate')

    d.set_axis_off()
    ora = d.inset_axes([.49, .10, .50, .85])
    for module, heading, color, y in [('M_shared', 7.65, BLUE, [6.78, 5.63, 4.48]),
                                      ('M_rel', 3.25, ORANGE, [2.39, 1.24, .02])]:
        enriched = table(f'gsea_kegg_ORA_{module}').nsmallest(3, 'fdr')
        ora.text(0, heading, module, color=color, fontweight='bold', va='center')
        for yi, row in zip(y, enriched.itertuples()):
            ora.barh(yi, -np.log10(row.fdr), height=.53, color=color)
            ora.text(-.25, yi, fill(row.pathway, width=27), ha='right', va='center', linespacing=1.03)
    ora.set(xlim=(0, 6), ylim=(-.62, 8.15), yticks=[], xlabel='−log10 FDR')
    no_y_ticks(ora)
    return fig, list(axes.flat), []


def figure3():
    fig = canvas(64)
    a, b, c = fig.subplots(1, 3)
    my = table('gse197543_myeloid_scores_M_rel')
    my['z'] = (my.ssgsea-my.ssgsea.mean())/my.ssgsea.std(ddof=0)
    reg = my.pivot(index='patient_id', columns='region', values='z')
    colors = dict(zip(reg.index, [BLUE, ORANGE, GREEN, PINK, MUTED]))
    paired = [('Center vs periphery', reg[['center', 'periphery']].dropna(), ['Center', 'Periphery']),
              ('Tumor vs PBMC', reg.assign(tumor=reg[['center', 'periphery']].mean(axis=1))
               [['tumor', 'PBMC']].dropna(), ['Tumor', 'PBMC'])]
    for ax, letter, (title, data, labels) in zip([a, b], 'ab', paired):
        panel(ax, letter, title)
        for patient, vals in data.iterrows():
            ax.plot([0, 1], vals.to_numpy(), 'o-', color=colors[patient], ms=3.4, lw=.85, alpha=.90)
        reference(ax, y=0)
        ax.set(xlim=(-.35, 1.35), ylim=(-2.65, 2.75), xticks=[0, 1], xticklabels=labels,
               yticks=[-2, -1, 0, 1, 2], ylabel='M_rel ssGSEA z-score')
        text = f'n = {len(data)} pairs' + (f' / {len(reg)} patients' if letter == 'a' else '')
        ax.text(.04, .97, text, transform=ax.transAxes, va='top', color=MUTED)
    panel(c, 'c', 'Adult atlas: donor-level contrasts')
    atlas = table('stage4_atlas_dc_scores')
    atlas = atlas[atlas.in_LODO.astype(str).str.lower().eq('true')].copy()
    min_cells = np.where(atlas.cell_type.eq('dendritic cell'), 3, 10)
    atlas = atlas[atlas.n_cells >= min_cells].pivot(index='donor_id', columns='cell_type', values='mean_M_rel')
    rng = np.random.default_rng(197543)
    labels = []
    reference(c, y=0)
    for j, (cell, name, color) in enumerate([('macrophage', 'Macro-\nphage', BLUE),
                                             ('microglial cell', 'Microglia', GREEN),
                                             ('cycling myeloid cell', 'Cycling\nmyeloid', ORANGE)]):
        delta = (atlas['dendritic cell']-atlas[cell]).dropna()
        labels.append(f'{name}\nn={len(delta)}')
        c.scatter(j+rng.uniform(-.12, .12, len(delta)), delta, color=color, s=17, lw=.4, ec='white', zorder=3)
        c.hlines(delta.mean(), j-.235, j+.235, color=INK, lw=1.2, zorder=4)
    c.set(xlim=(-.52, 2.52), xticks=range(3), xticklabels=labels, ylabel='DC − comparator (M_rel)')
    c.set_ylim(top=max(c.get_ylim()[1]*1.23, .021))
    c.text(.04, .97, 'LODO subset', transform=c.transAxes, va='top', color=MUTED)
    return fig, [a, b, c], [{'panels': ['c'], 'checks': ['horizontal-gutter'],
                 'reason': 'The atlas panel retains its donor-contrast y-axis label within a three-panel row.'}]


def figure4():
    fig = canvas(64)
    axes = fig.subplots(1, 2, gridspec_kw={'width_ratios': [1, 1], 'wspace': .06})
    data = table('stage4_gse131928_state_scores').dropna(subset=['M_rel_rank'])
    group = data[data.state.isin(STATES)].groupby(['dataset', 'sample', 'state']).M_rel_rank.agg(['mean', 'size'])
    group = group[group['size'] >= 5].reset_index()
    rng = np.random.default_rng(131928)
    for ax, letter, dataset, title in zip(axes, 'ab', ['Smartseq2', '10X'], ['Smart-seq2 (S2)', '10X']):
        panel(ax, letter, title)
        sub = group[group.dataset == dataset]
        labels = []
        for j, (state, color) in enumerate(zip(STATES, [ORANGE, BLUE, GREEN, PINK])):
            vals = sub.loc[sub.state == state, 'mean']
            labels.append(f'{state}\nn={len(vals)}')
            ax.scatter(j+rng.uniform(-.16, .16, len(vals)), vals, s=17, color=color, ec='white', lw=.42, zorder=3)
            ax.hlines(vals.mean(), j-.26, j+.26, color=INK, lw=1.2, zorder=4)
        ax.set(xlim=(-.48, 3.48), ylim=(.79, 1.02), xticks=range(4), xticklabels=labels,
               yticks=np.arange(.80, 1.001, .05), ylabel='Sample × state mean M_rel rank')
        ax.yaxis.set_major_formatter(StrMethodFormatter('{x:.2f}'))
        ax.text(.98, .965, f'{sub["sample"].nunique()} samples · ≥5 cells per sample × state',
                transform=ax.transAxes, color=MUTED, ha='right', va='top')
    return fig, list(axes), []


def figure5():
    fig = canvas(136)
    axes = fig.subplots(2, 2)
    a, b, c, d = axes.flat
    spots = table('stage5_spot_scores')
    moran = table('stage5_moran').sort_values(['patient', 'region', 'slice']).set_index('slice')
    spot_counts = spots.groupby('slice').size().reindex(moran.index)
    if not np.array_equal(spot_counts, moran.n_spots):
        raise ValueError('Spot counts disagree with the Moran table')
    panel(a, 'a', 'Representative Visium slices')
    panel(b, 'b', 'Spatial autocorrelation')
    panel(c, 'c', 'High–high neighborhood enrichment')
    panel(d, 'd', 'Myeloid neighbor co-localization')
    a.set_axis_off()
    a.text(.5, .96, f'{len(moran)} slices · {moran.patient.nunique()} patients · {len(spots):,} spots',
           transform=a.transAxes, ha='center', va='top', color=MUTED)
    examples = ['GSM7596590', 'GSM7596596', 'GSM7596588']  # bulk, T1, infiltrating
    all_xy = []
    for gsm in examples:
        sub = spots[spots.slice.eq(gsm)]
        x, y = sub.array_col, -np.sqrt(3)*sub.array_row
        all_xy.append((x-(x.min()+x.max())/2, y-(y.min()+y.max())/2, sub.M_rel))
    extent = max(max(x.abs().max(), y.abs().max()) for x, y, _ in all_xy)+3
    low, high = min(s.min() for _, _, s in all_xy), max(s.max() for _, _, s in all_xy)
    norm = Normalize(np.floor(low/.05)*.05, np.ceil(high/.05)*.05)
    for j, (gsm, (x, y, s)) in enumerate(zip(examples, all_xy)):
        ax = a.inset_axes([.333*j, .28, .322, .57], aspect='equal')
        cloud = ax.scatter(x, y, c=s, s=2.9, cmap='viridis', norm=norm, lw=0)
        ax.set(xlim=(-extent, extent), ylim=(-extent, extent))
        ax.set_axis_off()
        region = REGIONS[moran.loc[gsm, 'region']][0]
        a.text(.333*j+.161, .29, f'{region}\n{gsm.replace("GSM7596", "G")}', transform=a.transAxes, ha='center', va='top', linespacing=1.12)
    cb = a.inset_axes([.22, .115, .56, .033])
    cc = fig.colorbar(cloud, cax=cb, orientation='horizontal')
    cc.set_ticks(np.linspace(norm.vmin, norm.vmax, 3), labels=[f'{v:.2f}' for v in np.linspace(norm.vmin, norm.vmax, 3)])
    cc.set_label('M_rel mean-rank score', labelpad=2)
    cc.outline.set_linewidth(.5)

    y = np.arange(len(moran))
    idx = list(moran.index)
    b.vlines(.5, -.54, len(idx)-.46, color=RULE, ls=(0, (3, 2.5)), lw=.65)
    handles = []
    for key, (name, color, symbol) in REGIONS.items():
        ok = moran.region.eq(key).to_numpy()
        b.scatter(moran.I_M_rel[ok], y[ok], c=color, marker=symbol, s=19, lw=0, zorder=3)
        handles.append(marker(color, name, symbol))
    slice_labels = [f"{row.patient} · {REGIONS[row.region][0]}" for row in moran.itertuples()]
    b.set(xlim=(0, 1), ylim=(len(idx)-.38, -3.35), yticks=y, yticklabels=slice_labels,
          xticks=[0, .25, .5, .75, 1], xlabel='Moran’s I (M_rel)')
    no_y_ticks(b)
    b.legend(handles=handles, loc='upper left', bbox_to_anchor=(.00, .992), ncol=3,
             handletextpad=.20, handlelength=1, columnspacing=.9, labelspacing=.42)

    variants = [('raw', 'Raw', BLUE), ('count_adjusted', 'Count-adjusted', ORANGE)]
    for ax, source, field, label in [(c, 'stage5_neighborhood', 'z_HH', 'High–high enrichment z'),
                                      (d, 'stage5_colocalization', 'excess_neighbor', 'Excess neighbor Spearman ρ')]:
        arr = table(source).pivot(index='slice', columns='version', values=field).reindex(idx)
        if arr.isna().any(axis=None):
            raise ValueError(f'Missing per-slice estimates in {source}')
        for (version, labelv, color), dy in zip(variants, [-.19, .19]):
            ax.barh(y+dy, arr[version], height=.34, color=color, label=labelv)
        if ax is d:
            ax.vlines(0, -.60, len(idx)-.42, color=RULE, lw=.6)
        ax.set(ylim=(len(idx)-.38, -2.80), yticks=y, yticklabels=slice_labels, xlabel=label)
        no_y_ticks(ax)
        ax.legend(loc='upper left', bbox_to_anchor=(0, .98), ncol=2, handlelength=1.05,
                  handletextpad=.4, columnspacing=.85)
        ax.text(.99, .936, '999 permutations', transform=ax.transAxes, ha='right', va='center', color=MUTED)
    return fig, list(axes.flat), []


def patient_scores():
    scores = table('stage6_scores').dropna(subset=['patient', 'z_rank_M_rel']).copy()
    # TCGA barcodes identify patients by their first 12 characters. CGGA IDs are kept intact.
    tcga = scores.cohort.str.startswith('TCGA')
    scores.loc[tcga, 'patient'] = scores.loc[tcga, 'patient'].str[:12]
    by_patient = scores.groupby(['cohort', 'patient'])
    if (by_patient[['idh_status', 'grade']].nunique() > 1).any(axis=None):
        raise ValueError('Conflicting IDH or grade annotations for a patient')
    return by_patient.agg(z=('z_rank_M_rel', 'mean'), idh=('idh_status', 'first'), grade=('grade', 'first')).reset_index()


def box_strata(ax, patients, field, cohorts, levels, title, *, show_ticks):
    colors = [BLUE, ORANGE] if field == 'idh' else [BLUE, GREEN, ORANGE]
    short = {'Mutant': 'Mut', 'Wildtype': 'WT'}
    data, ys, labs, color_list, headers = [], [], [], [], []
    row_y = 0
    for cohort in cohorts:
        headers.append((row_y, cohort))
        row_y += 1
        for level, color in zip(levels, colors):
            z = patients.loc[(patients.cohort == cohort) & (patients[field] == level), 'z']
            data.append(z.to_numpy())
            ys.append(row_y)
            labs.append(f'{short.get(level, level)}  n={len(z)}')
            color_list.append(color)
            row_y += 1
        row_y += .2
    bp = ax.boxplot(data, positions=ys, orientation='horizontal', widths=.60, patch_artist=True,
                    showfliers=False, manage_ticks=False, boxprops={'lw': .65, 'edgecolor': INK},
                    whiskerprops={'lw': .65, 'color': INK}, capprops={'lw': .65, 'color': INK},
                    medianprops={'lw': 1.0, 'color': INK})
    for box, color in zip(bp['boxes'], color_list):
        box.set_facecolor(mpl.colors.to_rgba(color, .36))
    for y, cohort in headers:
        ax.text(.015, y, cohort, ha='left', va='center', fontweight='bold', color=INK,
               transform=ax.get_yaxis_transform(), bbox={'facecolor': 'white', 'edgecolor': 'none', 'pad': .35})
    ax.set(ylim=(row_y-.45, -.80), yticks=ys, yticklabels=labs, xlim=(-5.25, 3.65), xticks=[-4, -2, 0, 2])
    ax.set_title(title, loc='left', pad=2, fontsize=7, fontweight='bold')
    ax.tick_params(axis='x', bottom=show_ticks, labelbottom=show_ticks)
    ax.spines['bottom'].set_visible(show_ticks)
    no_y_ticks(ax)
    reference(ax, x=0)


def figure6():
    fig = canvas(113)
    a, b, c = fig.subplots(1, 3, gridspec_kw={'width_ratios': [1, 1, 1.13]})
    panel(a, 'a', 'Cox models')
    panel(b, 'b', 'IDH and grade')
    panel(c, 'c', 'Median survival by tertile')
    cox = table('stage6_survival_cox').query('module == "M_rel" and term == "score"').set_index(['cohort', 'model'])
    offset = {'univariable': (-.22, BLUE, 'o', 'Univariable'), 'multivariable': (.22, ORANGE, 's', 'Multivariable')}
    labels = []
    for i, co in enumerate(COHORTS):
        labels.append(co)
        for model, (dy, color, symbol, _) in offset.items():
            row = cox.loc[(co, model)]
            err = [[row.HR_per_SD-row.CI_low], [row.CI_high-row.HR_per_SD]]
            a.errorbar(row.HR_per_SD, i+dy, xerr=err, fmt=symbol, color=color, ms=3.8,
                       elinewidth=.92, capsize=1.7, capthick=.7, zorder=3)
    a.vlines(1, -.46, len(COHORTS)-.47, color=RULE, ls=(0, (3, 2.5)), lw=.65)
    a.set(xscale='log', xlim=(.80, 2.18), ylim=(len(COHORTS)-.28, -1.0), yticks=range(5), yticklabels=labels,
          xlabel='HR per SD of M_rel (95% CI)')
    a.xaxis.set_major_locator(FixedLocator([.8, 1, 1.25, 1.6, 2]))
    a.xaxis.set_major_formatter(StrMethodFormatter('{x:g}'))
    a.xaxis.set_minor_locator(NullLocator())
    a.legend(handles=[marker(color, label, symbol) for _, color, symbol, label in offset.values()], loc='upper left',
             bbox_to_anchor=(.035, .985), handletextpad=.45, labelspacing=.4)
    no_y_ticks(a)

    b.set_axis_off()
    pats = patient_scores()
    idh = b.inset_axes([.37, .435, .61, .505])
    grade = b.inset_axes([.37, .055, .61, .338])
    box_strata(idh, pats, 'idh', ['TCGA-GBM', 'TCGA-LGG', 'CGGA-693', 'CGGA-325'],
               ['Mutant', 'Wildtype'], 'IDH status', show_ticks=False)
    box_strata(grade, pats, 'grade', ['CGGA-693', 'CGGA-325'], ['II', 'III', 'IV'], 'WHO grade', show_ticks=True)
    grade.set_xlabel('Patient-level M_rel z')

    km = table('stage6_survival_km').query('module == "M_rel"').set_index(['cohort', 'tertile'])
    tertiles = [('low', SKY, 'Low'), ('mid', BLUE, 'Middle'), ('high', ORANGE, 'High')]
    for i, co in enumerate(COHORTS):
        y0 = 1.2+4.45*i
        subset = km.loc[co]
        c.text(0, y0, co if co != 'TCGA' else 'TCGA (exploratory)', fontweight='bold', va='center')
        c.text(5450, y0, f'P = {subset.logrank_p.iloc[0]:.2g}', va='center', ha='right')
        for j, (key, color, _) in enumerate(tertiles):
            row = subset.loc[key]
            if pd.notna(row.median_OS_days):
                c.barh(y0+1.03+j*.86, row.median_OS_days, height=.58, color=color)
            else:
                c.text(12, y0+1.03+j*.86, 'Not reached', va='center', color=MUTED)
            c.text(5450, y0+1.03+j*.86, f'{row.n:.0f}/{row.events:.0f}', va='center', ha='right', color=MUTED)
    c.set(xlim=(0, 5550), ylim=(22.50, -.95), xticks=[0, 1000, 2000, 3000, 4000],
          yticks=[], xlabel='Median OS (days)')
    c.legend(handles=[Patch(fc=color, label=label) for _, color, label in tertiles],
             loc='upper left', bbox_to_anchor=(0, .992), ncol=3, handlelength=.85, handletextpad=.25, columnspacing=.65)
    c.text(5450, .22, 'n/events', va='center', ha='right', color=MUTED)
    no_y_ticks(c)
    exemption = {'panels': ['c'], 'checks': ['panel-width', 'horizontal-gutter'],
                 'reason': 'The survival summary reserves a right-side n/events column.'}
    return fig, [a, b, c], [exemption]


def export(number, figure, output, align):
    fig, panels, exemptions = figure
    # Constrained layout is solved once on Agg and then frozen to keep PNG and PDF identical.
    fig.canvas.draw()
    fig.set_layout_engine('none')
    if align is not None:
        report = align(fig, axes=panels, exemptions=exemptions, strict=True, require_panel_labels=True,
                       tolerance_pt=1.5, gutter_tolerance_pt=1.5)
        print(f'Figure {number}: alignment {report.get("status", "passed")}')
    base = output / f'Figure{number}'
    for ext in ['png', 'pdf', 'svg']:
        fig.savefig(base.with_suffix(f'.{ext}'), dpi=DPI)
    plt.close(fig)
    print(f'Figure {number}: PNG + PDF')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--counts', type=Path, default=COUNTS, help='GSE218081 gene-count matrix (.txt.gz)')
    p.add_argument('--output', type=Path, default=OUTPUT)
    p.add_argument('--only', nargs='+', type=int, choices=range(1, 7), default=list(range(1, 7)))
    p.add_argument('--alignment-scripts', type=Path, help='Optional directory containing audit_panel_alignment.py')
    args = p.parse_args()
    align = None
    if args.alignment_scripts:
        sys.path.insert(0, str(args.alignment_scripts.resolve()))
        from audit_panel_alignment import require_matplotlib_panel_alignment
        align = require_matplotlib_panel_alignment
    style()
    args.output.mkdir(parents=True, exist_ok=True)
    builders = [figure1, lambda: figure2(args.counts), figure3, figure4, figure5, figure6]
    for number in args.only:
        export(number, builders[number-1](), args.output, align)


if __name__ == '__main__':
    main()






