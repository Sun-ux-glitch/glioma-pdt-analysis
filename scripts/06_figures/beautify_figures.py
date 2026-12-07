from __future__ import annotations

"""Assemble manuscript figures 1-6 from frozen project PNGs.

Run from the repository root with .venv\\Scripts\\python.exe.
Existing quantitative panels are placed without retouching; Figure 1 is redrawn
as an editable Matplotlib study-design schematic. Outputs are preview/composite
files, not a claim of accepted-in-principle Nature production artwork.
"""
from pathlib import Path
import hashlib
import json
import math
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from PIL import Image

SKILL_SCRIPTS = Path(r"C:\Users\24439\.codex\skills\nature-figure\scripts")
sys.path.insert(0, str(SKILL_SCRIPTS))
from audit_panel_alignment import require_matplotlib_panel_alignment

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "04_results" / "figures"
OUT = ROOT / "04_results" / "figures_final"
NOTES = ROOT / "05_docs" / "figure_layout_notes.md"
DPI = 300
WIDTH_MM = 183
HEIGHT_MM = 170

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 7,
    "axes.linewidth": 0.55,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.facecolor": "white",
})

BLUE = "#4C78A8"
PALE = "#EAF1F8"
GREEN = "#72A77A"
PALE_GREEN = "#EAF3E9"
GOLD = "#D4A72C"
PALE_GOLD = "#FBF4D8"
INK = "#273746"
MUTED = "#607080"

FIGURES = {
    2: [
        ("gse218081_qc_pca.png", "PCA and sample QC"),
        ("gse218081_volcano_PS_vs_MTX.png", "PS versus MTX"),
        ("stage2_module_heatmap.png", "Module scores"),
        ("stage2_kegg_bar.png", "KEGG enrichment"),
    ],
    3: [
        ("stage4_gse197543_region_pairs.png", "Paired human tissue regions"),
        ("stage4_atlas_dc_delta.png", "Adult atlas DC contrast"),
    ],
    4: [("stage4_gse131928_state_scores.png", "Malignant-state scores")],
    5: [
        ("stage5_spatial_maps.png", "Spatial expression maps"),
        ("stage5_moran_by_slice.png", "Spatial autocorrelation"),
        ("stage5_neighborhood.png", "Neighborhood enrichment"),
        ("stage5_myeloid_coloc.png", "Myeloid co-localization"),
    ],
    6: [
        ("stage6_forest_survival.png", "Survival associations"),
        ("stage6_idh_grade.png", "IDH and grade"),
        ("stage6_km_median.png", "Median-stratified survival"),
    ],
}


def panel_image(ax, filename: str, label: str, title: str) -> None:
    path = SRC / filename
    if not path.is_file():
        raise FileNotFoundError(f"Required source panel missing: {path}")
    image = Image.open(path).convert("RGB")
    # Keep the source aspect ratio intact while fitting all panel slots to the
    # audited GridSpec rectangles; letterbox rather than stretching the data.
    fig = ax.figure
    bbox = ax.get_position()
    target_ratio = (bbox.width * fig.get_figwidth()) / (bbox.height * fig.get_figheight())
    iw, ih = image.size
    source_ratio = iw / ih
    if source_ratio > target_ratio:
        canvas_h = math.ceil(iw / target_ratio)
        canvas = Image.new("RGB", (iw, canvas_h), "white")
        canvas.paste(image, (0, (canvas_h - ih) // 2))
    else:
        canvas_w = math.ceil(ih * target_ratio)
        canvas = Image.new("RGB", (canvas_w, ih), "white")
        canvas.paste(image, ((canvas_w - iw) // 2, 0))
    ax.imshow(canvas, interpolation="none")
    ax.set_aspect("auto")
    ax.set_axis_off()
    ax.annotate(label, xy=(0, 1), xycoords="axes fraction", xytext=(0, 2),
                textcoords="offset points", fontsize=8, fontweight="bold",
                ha="left", va="bottom", color=INK, annotation_clip=False)
    ax.annotate(title, xy=(0, 0), xycoords="axes fraction", xytext=(0, -10),
                textcoords="offset points", fontsize=6.5, ha="left", va="top",
                color=MUTED, annotation_clip=False)


def draw_figure1():
    fig = plt.figure(figsize=(WIDTH_MM / 25.4, 112 / 25.4), facecolor="white")
    fig.text(0.04, 0.94, "Study design and evidence flow", fontsize=10,
             fontweight="bold", color=INK, ha="left")
    fig.text(0.04, 0.885, "Cross-species discovery linked to human tissue, spatial and clinical validation",
             fontsize=7, color=MUTED, ha="left")

    def box(x, y, w, h, title, body, fc, ec=BLUE, fs=7):
        patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.012",
                               transform=fig.transFigure, facecolor=fc, edgecolor=ec,
                               linewidth=0.9)
        fig.patches.append(patch)
        fig.text(x + w/2, y + h*0.68, title, ha="center", va="center",
                 fontsize=fs, fontweight="bold", color=INK)
        fig.text(x + w/2, y + h*0.32, body, ha="center", va="center",
                 fontsize=6.2, color=INK, linespacing=1.25)

    def arrow(a, b, color=BLUE, rad=0):
        fig.patches.append(FancyArrowPatch(a, b, transform=fig.transFigure,
                            arrowstyle="-|>", mutation_scale=9, linewidth=1,
                            color=color, connectionstyle=f"arc3,rad={rad}"))

    # Discovery lane
    fig.text(0.04, 0.80, "MOUSE DISCOVERY", fontsize=7, fontweight="bold", color=BLUE)
    box(.05, .61, .23, .14, "GSE218081 · mouse GL261 glioma", "DC ± PS-PDT / MTX co-culture\n4 independent mice per group", PALE)
    box(.38, .61, .23, .14, "Differential program", "DESeq2 contrasts\nmodule scores + pathway analysis", PALE)
    box(.72, .61, .23, .14, "Candidate M_rel program", "Cross-species orthologues\nprioritized for validation", PALE_GREEN, GREEN)
    arrow((.285,.68),(.375,.68)); arrow((.615,.68),(.715,.68))

    # Human validation lane
    fig.text(0.04, 0.51, "HUMAN VALIDATION", fontsize=7, fontweight="bold", color=GREEN)
    box(.04,.30,.20,.15,"GSE197543","Tumor center / periphery\nTumor / PBMC\n5 patients",PALE_GREEN,GREEN,6.6)
    box(.285,.30,.20,.15,"Adult atlas","DC versus myeloid\ncell-type specificity\n13 donors",PALE_GREEN,GREEN,6.6)
    box(.53,.30,.20,.15,"GSE131928","Malignant-cell state\nspecificity\n24,131 cells",PALE_GREEN,GREEN,6.6)
    box(.775,.30,.19,.15,"GSE237183","Spatial structure +\nmyeloid co-localization\n13 slides / 5 patients",PALE_GREEN,GREEN,6.6)

    # Clinical corroboration footer
    box(.23,.075,.54,.115,"TCGA / CGGA clinical cohorts","Patient-level survival, IDH and grade associations\nTCGA 673; CGGA 970 with survival\nObservational; not causal",PALE_GOLD,GOLD,7)
    for x in [.14,.385,.63,.87]:
        arrow((x,.29),(.5,.195),color=GOLD,rad=0.04 if x<.5 else -0.04)
    fig.text(.04,.015,"Evidence chain: discovery → independent human datasets → clinical association",
             fontsize=6.5,color=MUTED,ha="left")
    fig.savefig(OUT / "Figure1.png", dpi=DPI, bbox_inches="tight", pad_inches=.06)
    fig.savefig(OUT / "Figure1.pdf", bbox_inches="tight", pad_inches=.06)
    fig.savefig(OUT / "Figure1.svg", bbox_inches="tight", pad_inches=.06)
    plt.close(fig)


def assemble(num: int, panels: list[tuple[str,str]]) -> None:
    n = len(panels)
    if num == 2:
        fig, axs = plt.subplots(2, 2, figsize=(WIDTH_MM/25.4, 140/25.4), constrained_layout=True)
        order = axs.ravel()
    elif num == 3:
        fig, axs = plt.subplots(1, 2, figsize=(WIDTH_MM/25.4, 94/25.4), constrained_layout=True)
        order = list(axs)
    elif num == 4:
        fig, ax = plt.subplots(1, 1, figsize=(WIDTH_MM/25.4, 84/25.4), constrained_layout=True)
        order = [ax]
    elif num == 5:
        fig, axs = plt.subplots(2, 2, figsize=(WIDTH_MM/25.4, 140/25.4), constrained_layout=True)
        order = axs.ravel()
    else:
        fig = plt.figure(figsize=(WIDTH_MM/25.4, 140/25.4), constrained_layout=True)
        gs = fig.add_gridspec(2, 2, height_ratios=[1.0, .92])
        order = [fig.add_subplot(gs[0,0]), fig.add_subplot(gs[0,1]), fig.add_subplot(gs[1,:])]
    for i, ((filename, title), ax) in enumerate(zip(panels, order)):
        panel_image(ax, filename, chr(97+i), title)
    if num in (2, 3, 5, 6):
        fig.canvas.draw()
        require_matplotlib_panel_alignment(
            fig,
            json_out=OUT / f"Figure{num}.alignment.json",
            overlay_svg=OUT / f"Figure{num}.alignment.svg",
            tolerance_pt=1.5,
            gutter_tolerance_pt=1.5,
            require_panel_labels=True,
            strict=True,
        )
    fig.savefig(OUT / f"Figure{num}.png", dpi=DPI, bbox_inches="tight", pad_inches=.06)
    fig.savefig(OUT / f"Figure{num}.pdf", bbox_inches="tight", pad_inches=.06)
    fig.savefig(OUT / f"Figure{num}.svg", bbox_inches="tight", pad_inches=.06)
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    required = [name for group in FIGURES.values() for name, _ in group]
    missing = [name for name in required if not (SRC/name).is_file()]
    if missing:
        raise FileNotFoundError("Missing figure input(s): " + ", ".join(missing))
    draw_figure1()
    for n, panels in FIGURES.items():
        assemble(n, panels)
    records=[]
    for n in range(1,7):
        p=OUT/f"Figure{n}.png"
        im=Image.open(p)
        records.append({"file":p.name,"pixels":im.size,"dpi":im.info.get("dpi"),
                        "bytes":p.stat().st_size,"sha256":hashlib.sha256(p.read_bytes()).hexdigest()})
    print(json.dumps({"python":sys.executable,"matplotlib":mpl.__version__,"outputs":records},indent=2))

if __name__ == "__main__":
    main()


