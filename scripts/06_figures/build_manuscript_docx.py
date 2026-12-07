# -*- coding: utf-8 -*-
"""组装当前论文 Word 稿（frozen_v1 基础）。"""
import os
import re

from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor

BASE = r"E:\glioma_pdt_analysis"
DOC = os.path.join(BASE, "05_docs")
OUT = os.path.join(BASE, "06_manuscript")
os.makedirs(OUT, exist_ok=True)

intro_md = open(os.path.join(DOC, "manuscript_intro_methods_discussion.md"), encoding="utf-8").read()
res_md = open(os.path.join(DOC, "manuscript_results_draft.md"), encoding="utf-8").read()
ref_md = open(os.path.join(DOC, "references_numbered.md"), encoding="utf-8").read()


def section(md, start, ends):
    i = md.find(start)
    if i < 0:
        return ""
    i += len(start)
    j = len(md)
    for e in ends:
        k = md.find(e, i)
        if 0 <= k < j:
            j = k
    return md[i:j].strip()


def clean(s):
    s = s.replace("\r", "")
    s = re.sub(r"\*\*(.+?)\*\*", r"\1", s)
    s = re.sub(r"(?<!\*)\*(?!\*)(.+?)(?<!\*)\*(?!\*)", r"\1", s)
    s = s.replace("`", "").replace("–", "–").replace("—", "—")
    return s


def add_md_blocks(doc, text, base_level=2):
    for raw in text.splitlines():
        line = raw.rstrip()
        if not line.strip():
            continue
        if line.startswith("#"):
            level = min(len(line) - len(line.lstrip("#")), 4)
            title = line.lstrip("#").strip()
            h = doc.add_heading(clean(title), level=max(1, level - 1 + base_level - 1))
            continue
        if line.strip().startswith("|"):
            # skip markdown tables in body (references handled separately)
            continue
        if line.lstrip().startswith(("- ", "* ")):
            p = doc.add_paragraph(clean(line.lstrip()[2:]), style="List Bullet")
        else:
            p = doc.add_paragraph(clean(line))
        p.paragraph_format.space_after = Pt(4)
        p.paragraph_format.line_spacing = 1.15


doc = Document()
# page setup
for s in doc.sections:
    s.top_margin = Inches(0.9)
    s.bottom_margin = Inches(0.9)
    s.left_margin = Inches(1.0)
    s.right_margin = Inches(1.0)

styles = doc.styles
normal = styles["Normal"]
normal.font.name = "Times New Roman"
normal.font.size = Pt(11)
normal._element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")
normal.paragraph_format.line_spacing = 1.15
normal.paragraph_format.space_after = Pt(6)

for lvl, size in [(1, 15), (2, 13), (3, 11.5)]:
    st = styles["Heading %d" % lvl]
    st.font.name = "Times New Roman"
    st.font.size = Pt(size)
    st.font.bold = True
    st.font.color.rgb = RGBColor(0, 0, 0)

# footer page number
footer = doc.sections[0].footer
p = footer.paragraphs[0]
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
run = p.add_run()
fld1 = OxmlElement("w:fldChar"); fld1.set(qn("w:fldCharType"), "begin")
instr = OxmlElement("w:instrText"); instr.set(qn("xml:space"), "preserve"); instr.text = "PAGE"
fld2 = OxmlElement("w:fldChar"); fld2.set(qn("w:fldCharType"), "end")
run._r.append(fld1); run._r.append(instr); run._r.append(fld2)

# ---------------- title page ----------------
t = doc.add_paragraph()
t.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = t.add_run("A PDT-relative dendritic-cell transcriptional programme is definable in mouse glioma co-culture but lacks specific enrichment in human glioma")
r.bold = True
r.font.size = Pt(16)
t.paragraph_format.space_after = Pt(10)

p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = p.add_run("Draft manuscript v1 · working title · figure set frozen_v1")
r.italic = True
r.font.size = Pt(10)

p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = p.add_run("Prepared 7 December 2026 · assembled from frozen_v1 analysis outputs")
r.font.size = Pt(9)

p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = p.add_run("Authors and affiliations: [to be completed]")
r.font.size = Pt(10)

# ---------------- abstract ----------------
doc.add_heading("Abstract (draft)", level=1)
abstract = [
    ("Background: ", "Photodynamic therapy (PDT) can induce immunogenic cell death and dendritic-cell (DC) activation, but whether a PDT-relative DC programme maps onto human glioma DCs, myeloid cells, malignant states, spatial niches or clinical outcomes is unresolved."),
    ("Methods: ", "We defined a PDT-relative module in mouse DC co-cultures (GSE218081; four mice per group) and mapped it to human orthologues. We then tested it in human GBM single-cell data (GSE197543; five patients), an adult GBM atlas (13 donors), malignant-state data (GSE131928; 24,131 cells), spatial transcriptomics (GSE237183; 13 IDH-wild-type sections from five patients) and TCGA/CGGA clinical cohorts. Analyses were patient- or donor-level; cells were not treated as independent replicates."),
    ("Results: ", "The mouse programme comprised a shared co-culture response (M_shared, 69 genes) and a PDT-relative module (M_rel, 240 genes). In human myeloid cells, M_rel showed no consistent centre-versus-periphery difference (median paired difference −0.851 z-score units; 1/4 patients positive) or tumour-versus-PBMC difference (−0.006; 2/5 positive); DCs were not enriched in the adult atlas (pooled difference −0.0203; leave-one-donor-out −0.00003). No cross-platform malignant-state specificity was observed. M_rel was spatially clustered (Moran's I 0.204–0.818; 13/13 sections significant; 5/5 patients concordant), but myeloid co-localization was not specific (random-set excess positive in 0/13 sections). Clinical associations were present in univariable survival analyses (HR per SD 1.42–1.74) but attenuated after adjustment (CGGA-693 HR 1.08)."),
    ("Conclusions: ", "A PDT-relative DC programme is definable in mouse co-culture and scorable in human glioma, but we found no evidence of specific enrichment in human DCs, myeloid regions, malignant states, spatial myeloid niches or independent clinical association. These data dissociate programme definability from human specificity and define an exploratory, hypothesis-generating framework."),
]
for head, body in abstract:
    p = doc.add_paragraph()
    r = p.add_run(head); r.bold = True
    p.add_run(body)
    p.paragraph_format.line_spacing = 1.15
    p.paragraph_format.space_after = Pt(6)

# ---------------- introduction ----------------
doc.add_heading("1. Introduction", level=1)
add_md_blocks(doc, section(intro_md, "## Introduction", ["## Methods"]), base_level=2)

# ---------------- results ----------------
doc.add_heading("2. Results", level=1)
res_body = section(res_md, "## A PDT-relative", ["# Figure legends"])
doc.add_heading("A PDT-relative dendritic-cell programme was defined in mouse co-culture", level=2)
add_md_blocks(doc, res_body, base_level=2)

# ---------------- methods ----------------
doc.add_heading("3. Methods", level=1)
add_md_blocks(doc, section(intro_md, "## Methods", ["## Discussion"]), base_level=2)

# ---------------- discussion ----------------
doc.add_heading("4. Discussion", level=1)
add_md_blocks(doc, section(intro_md, "## Discussion", ["## References"]), base_level=2)

# ---------------- figure legends ----------------
doc.add_heading("5. Figure legends", level=1)
fig1_legend = ("Figure 1 | Study design and evidence flow. Mouse GSE218081 DC co-culture (DC ± PS-PDT/MTX; four independent mice per group) "
               "defines the M_shared/M_rel programme, which is mapped to human orthologues and tested across independent human datasets: "
               "GSE197543 myeloid cells (5 patients), adult GBM atlas DCs (13 donors), GSE131928 malignant states (24,131 cells), "
               "GSE237183 spatial transcriptomics (13 IDH-wt sections/5 patients) and TCGA/CGGA clinical cohorts (TCGA 673; CGGA 970 with survival). "
               "All human analyses are observational and non-causal.")
p = doc.add_paragraph(); r = p.add_run("Figure 1 | "); r.bold = True; p.add_run(fig1_legend.split("| ", 1)[1])
p.paragraph_format.space_after = Pt(6)

legends = section(res_md, "# Figure legends", ["# Numbers not verifiable"])
for line in legends.splitlines():
    s = line.strip()
    if not s or s.startswith("#") or s.startswith("*Draft"):
        continue
    s = re.sub(r"^#+\s*", "", s)
    p = doc.add_paragraph(clean(s))
    p.paragraph_format.space_after = Pt(6)
    p.paragraph_format.line_spacing = 1.1

s1 = ("Supplementary Figure S1 | Positive control for DC scoring. Donor-level differences between dendritic cells and macrophages, microglia or cycling myeloid cells "
      "for M_rel, a DC identity signature and a DC activation signature. Each point is one donor (n=8 with DC>=3 and comparator>=10 cells; LODO n=7); horizontal bars are medians. "
      "DC identity was strongly enriched in DCs (median delta 0.146-0.170; 7/8 donors positive), whereas M_rel showed no enrichment (median delta -0.001 to -0.038).")
p = doc.add_paragraph(); r = p.add_run("Supplementary Figure S1 | "); r.bold = True; p.add_run(s1.split("| ",1)[1])
p.paragraph_format.space_after = Pt(6)

s2 = ("Supplementary Figure S2 | Cross-metric sensitivity. Key comparisons recomputed with mean-rank, ssGSEA, GSVA and AUCell where available: "
      "(a) GSE197543 paired regional differences (n=4-5 patients); (b) GSE131928 sample-level state differences; (c) TCGA/CGGA univariable Cox HR per SD. "
      "Direction is largely consistent, but magnitude and significance depend on the metric; atlas and spatial analyses used mean-rank only.")
p = doc.add_paragraph(); r = p.add_run("Supplementary Figure S2 | "); r.bold = True; p.add_run(s2.split("| ",1)[1])
s3 = ("Supplementary Figure S3 | Covariate-adjusted survival associations. Adjusted Cox HR per SD for M_rel in complete-case cohort models (TCGA age+cohort; TCGA-LGG/GBM age; CGGA age+IDH+MGMT+grade). Pooled TCGA and TCGA-LGG associations persisted after adjustment; CGGA-693 attenuated to null; n/events and BH q are in stage12_clinical_adjusted.md.")
p = doc.add_paragraph(); r = p.add_run("Supplementary Figure S3 | "); r.bold = True; p.add_run(s3.split("| ",1)[1])
s4 = ("Supplementary Figure S4 | Spatial robustness checks. Moran I for raw versus depth-residualized M_rel (13 sections); HH enrichment z before/after depth residualization; M_rel-myeloid Spearman versus expression-matched random gene sets (median of 20/section; 13 sections/5 patients; p floor 0.048). Depth residualization preserves spatial clustering; M_rel exceeds the matched null in only 8/13 sections.")
p = doc.add_paragraph(); r = p.add_run("Supplementary Figure S4 | "); r.bold = True; p.add_run(s4.split("| ",1)[1])
s5 = ("Supplementary Figure S5 | Independent DC signature and matched null. Observed donor-level DC-minus-comparator differences for a held-out DC lineage signature (ZBTB46, FLT3, IRF8, BATF3, XCR1, THBD, CLEC10A, CD1E) versus the median of 100 expression-matched random gene sets, for macrophages, microglia and cycling myeloid cells (n=8 donors). The partially held-out signature exceeds the matched null in 7/8 donors for each comparator (CLEC10A overlaps the project DC rule; p floor 0.0099).")
p = doc.add_paragraph(); r = p.add_run("Supplementary Figure S5 | "); r.bold = True; p.add_run(s5.split("| ",1)[1])
s6 = ("Supplementary Figure S6 | Specificity controls. Donor-level DC-minus-comparator differences for DC identity, macrophage identity and microglial identity signatures (n=8 donors; DC>=3, comparator>=10 cells). DC identity is higher in DCs, whereas macrophage and microglial identity signatures are lower in DCs than in the corresponding compartments.")
p = doc.add_paragraph(); r = p.add_run("Supplementary Figure S6 | "); r.bold = True; p.add_run(s6.split("| ",1)[1])
s7 = ("Supplementary Figure S7 | Strict held-out DC signature. Observed donor-level DC-minus-comparator differences for a strict DC signature (ZBTB46, FLT3, IRF8, BATF3, XCR1, THBD, CD1E, IRF4) versus the median of 100 expression-matched random gene sets (n=8 donors). The signature excludes CLEC10A and five project annotation markers; it remains positive in 6-7/8 donors (partially held-out; p floor 0.0099).")
p = doc.add_paragraph(); r = p.add_run("Supplementary Figure S7 | "); r.bold = True; p.add_run(s7.split("| ",1)[1])
s8 = ("Supplementary Figure S8 | Independent pediatric HGG validation. Observed donor-level DC-minus-comparator differences for the strict DC signature versus 100 expression-matched random gene sets in an independent pediatric HGG myeloid atlas (24,551 cells; 391 DCs/15 donors; 13 evaluable donors). The signature remains positive in 11/13 donors for both comparators (9/13 matched-null p<0.05; p floor 0.0099; dataset DOI 10.1016/j.xcrm.2026.102766).")
p = doc.add_paragraph(); r = p.add_run("Supplementary Figure S8 | "); r.bold = True; p.add_run(s8.split("| ",1)[1])
s9 = ("Supplementary Figure S9 | External published mregDC signature. Median donor-level DC-minus-comparator differences for an external mregDC/maturation-related signature adapted from Maier et al. 2020 (DOI 10.1038/s41586-020-2134-y; LAMP3, CCR7, CD83, CD40, CD86, CD80, IDO1, IL4I1, CD274, FSCN1, TIMP1) in the adult atlas (n=8 donors) and pediatric HGG atlas (n=13 donors). The external signature shows weak-to-moderate enrichment (limited adaptation to the atlas DC state), in contrast to the strict DC lineage signature.")
p = doc.add_paragraph(); r = p.add_run("Supplementary Figure S9 | "); r.bold = True; p.add_run(s9.split("| ",1)[1])
p.paragraph_format.space_after = Pt(6)

# ---------------- figures ----------------
doc.add_page_break()
doc.add_heading("6. Figures", level=1)
figdir = os.path.join(BASE, "04_results", "figures_v2")
for n in range(1, 7):
    fp = os.path.join(figdir, "Figure%d.png" % n)
    if not os.path.exists(fp):
        continue
    doc.add_picture(fp, width=Inches(6.4))
    cap = doc.add_paragraph()
    cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = cap.add_run("Figure %d" % n); r.bold = True
    r.font.size = Pt(9)
    cap.paragraph_format.space_after = Pt(10)
fp = os.path.join(figdir, "FigureS1_positive_control.png")
if os.path.exists(fp):
    doc.add_picture(fp, width=Inches(6.4))
    cap = doc.add_paragraph(); cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = cap.add_run("Supplementary Figure S1"); r.bold = True; r.font.size = Pt(9)
    cap.paragraph_format.space_after = Pt(10)
fp = os.path.join(figdir, "FigureS2_cross_metric.png")
if os.path.exists(fp):
    doc.add_picture(fp, width=Inches(6.4))
    cap = doc.add_paragraph(); cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = cap.add_run("Supplementary Figure S2"); r.bold = True; r.font.size = Pt(9)
    cap.paragraph_format.space_after = Pt(10)
fp = os.path.join(figdir, "FigureS3_adjusted_forest.png")
if os.path.exists(fp):
    doc.add_picture(fp, width=Inches(4.4))
    cap = doc.add_paragraph(); cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = cap.add_run("Supplementary Figure S3"); r.bold = True; r.font.size = Pt(9)
    cap.paragraph_format.space_after = Pt(10)
fp = os.path.join(figdir, "FigureS4_spatial_robustness.png")
if os.path.exists(fp):
    doc.add_picture(fp, width=Inches(6.4))
    cap = doc.add_paragraph(); cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = cap.add_run("Supplementary Figure S4"); r.bold = True; r.font.size = Pt(9)
    cap.paragraph_format.space_after = Pt(10)
fp = os.path.join(figdir, "FigureS5_independent_dc.png")
if os.path.exists(fp):
    doc.add_picture(fp, width=Inches(6.4))
    cap = doc.add_paragraph(); cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = cap.add_run("Supplementary Figure S5"); r.bold = True; r.font.size = Pt(9)
    cap.paragraph_format.space_after = Pt(10)
fp = os.path.join(figdir, "FigureS6_negative_controls.png")
if os.path.exists(fp):
    doc.add_picture(fp, width=Inches(6.4))
    cap = doc.add_paragraph(); cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = cap.add_run("Supplementary Figure S6"); r.bold = True; r.font.size = Pt(9)
    cap.paragraph_format.space_after = Pt(10)
fp = os.path.join(figdir, "FigureS7_strict_dc.png")
if os.path.exists(fp):
    doc.add_picture(fp, width=Inches(6.4))
    cap = doc.add_paragraph(); cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = cap.add_run("Supplementary Figure S7"); r.bold = True; r.font.size = Pt(9)
    cap.paragraph_format.space_after = Pt(10)
fp = os.path.join(figdir, "FigureS8_pediatric_dc.png")
if os.path.exists(fp):
    doc.add_picture(fp, width=Inches(4.4))
    cap = doc.add_paragraph(); cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = cap.add_run("Supplementary Figure S8"); r.bold = True; r.font.size = Pt(9)
    cap.paragraph_format.space_after = Pt(10)
fp = os.path.join(figdir, "FigureS9_external_mregdc.png")
if os.path.exists(fp):
    doc.add_picture(fp, width=Inches(5.2))
    cap = doc.add_paragraph(); cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = cap.add_run("Supplementary Figure S9"); r.bold = True; r.font.size = Pt(9)
    cap.paragraph_format.space_after = Pt(10)

# ---------------- references ----------------
doc.add_page_break()
doc.add_heading("7. References", level=1)
p = doc.add_paragraph()
r = p.add_run("References are numbered by order of first appearance. The list includes all cited entries; PyDESeq2, CGGA and Moran's I were added and cited inline. A repository DOI/URL remains to be inserted in Data and code availability.")
r.italic = True; r.font.size = Pt(9)

refs = []
for line in ref_md.splitlines():
    if re.match(r"^\|\s*\d+\s*\|", line):
        parts = [x.strip() for x in line.strip().strip("|").split("|")]
        if len(parts) >= 4:
            refs.append((parts[0], parts[3]))
for num, cit in refs:
    p = doc.add_paragraph()
    r = p.add_run("%s. " % num); r.bold = True
    p.add_run(cit)
    p.paragraph_format.space_after = Pt(3)
    p.paragraph_format.line_spacing = 1.0

# ---------------- notes ----------------
doc.add_page_break()
doc.add_heading("8. Notes for authors (not for submission)", level=1)
add_md_blocks(doc, section(intro_md, "## Assumptions or missing inputs", []).replace("## Assumptions or missing inputs", ""), base_level=2)
todo = [
    "Insert public repository URL/DOI in Code Availability (currently a placeholder).",
    "Resolve six [CITE NEEDED] placeholders (PyDESeq2, CGGA resource, GSE218081 platform details, Moran's I reference, 5-ALA background, photosensitizer identity) and renumber references by first appearance.",
    "Confirm photosensitizer identity in GSE218081 (currently described as PS-PDT).",
    "Run figure collision/label audit (PyMuPDF not installed at freeze; audit currently NOT AUDITABLE) and polish remaining label overlaps in Figures 2b/2d/3a/5a/5c.",
    "Add author list, affiliations, contributions, funding, competing interests and Acknowledgements.",
]
for item in todo:
    p = doc.add_paragraph(clean(item), style="List Number")
    p.paragraph_format.space_after = Pt(3)

out = os.path.join(OUT, "Glioma_PDT_manuscript_draft_v1.docx")
doc.save(out)
print("saved", out, os.path.getsize(out))
