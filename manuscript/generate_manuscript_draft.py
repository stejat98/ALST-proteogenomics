#!/usr/bin/env python3
"""Generate ALST lean-mass manuscript draft as a Word document."""

from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
import os

doc = Document()

style = doc.styles["Normal"]
font = style.font
font.name = "Calibri"
font.size = Pt(11)
style.paragraph_format.space_after = Pt(6)
style.paragraph_format.line_spacing = 1.5

# ── Helpers ─────────────────────────────────────────────────────────────────
def add_heading(text, level=1):
    h = doc.add_heading(text, level=level)
    for run in h.runs:
        run.font.color.rgb = RGBColor(0x1B, 0x1B, 0x1B)
    return h

def bold_run(paragraph, text):
    r = paragraph.add_run(text)
    r.bold = True
    return r

def italic_run(paragraph, text):
    r = paragraph.add_run(text)
    r.italic = True
    return r

def add_bullet(text, bold_prefix=None):
    p = doc.add_paragraph(style="List Bullet")
    if bold_prefix:
        bold_run(p, bold_prefix)
        p.add_run(text)
    else:
        p.add_run(text)
    return p

def add_table(headers, rows):
    t = doc.add_table(rows=1 + len(rows), cols=len(headers))
    t.style = "Light Grid Accent 1"
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    for j, h in enumerate(headers):
        cell = t.rows[0].cells[j]
        cell.text = h
        for p in cell.paragraphs:
            for r in p.runs:
                r.bold = True
                r.font.size = Pt(9)
    for i, row in enumerate(rows):
        for j, val in enumerate(row):
            cell = t.rows[i + 1].cells[j]
            cell.text = str(val)
            for p in cell.paragraphs:
                for r in p.runs:
                    r.font.size = Pt(9)
    return t

def placeholder(text):
    p = doc.add_paragraph()
    r = p.add_run(f"[{text}]")
    r.bold = True
    r.font.color.rgb = RGBColor(0xCC, 0x00, 0x00)
    return p


# ═══════════════════════════════════════════════════════════════════════════
#  TITLE PAGE
# ═══════════════════════════════════════════════════════════════════════════
tp = doc.add_paragraph()
tp.alignment = WD_ALIGN_PARAGRAPH.CENTER
tp.paragraph_format.space_before = Pt(72)
r = tp.add_run(
    "Molecular Targets for Preserving Muscle During GLP-1 Receptor\n"
    "Agonist Therapy Identified by Proteogenomic Triangulation"
)
r.bold = True
r.font.size = Pt(16)
r.font.color.rgb = RGBColor(0x1B, 0x1B, 0x1B)

alt = doc.add_paragraph()
alt.alignment = WD_ALIGN_PARAGRAPH.CENTER
r_alt = alt.add_run(
    "*Alternative title: GLP-1 receptor agonists perturb causal protein pathways "
    "of skeletal muscle mass: targets for combination therapy"
)
r_alt.italic = True
r_alt.font.size = Pt(10)
r_alt.font.color.rgb = RGBColor(0x66, 0x66, 0x66)

sub = doc.add_paragraph()
sub.alignment = WD_ALIGN_PARAGRAPH.CENTER
sub.add_run("MANUSCRIPT DRAFT — Working Document").font.size = Pt(12)

sub2 = doc.add_paragraph()
sub2.alignment = WD_ALIGN_PARAGRAPH.CENTER
r2 = sub2.add_run("Target: Nature Medicine / Lancet Diabetes & Endocrinology")
r2.italic = True
r2.font.size = Pt(11)

placeholder("Author list and affiliations to be added")

doc.add_page_break()


# ═══════════════════════════════════════════════════════════════════════════
#  OUTLINE
# ═══════════════════════════════════════════════════════════════════════════
add_heading("Manuscript Outline", level=1)

outline_items = [
    "Abstract",
    "Introduction",
    "Results",
    "  7.1  Proteome-wide association with lean mass identifies 1,511 proteins",
    "  7.2  Two-platform Mendelian randomization confirms causal effects for 25 proteins",
    "  7.3  Semaglutide moves 56 lean-mass proteins in the wrong direction",
    "  7.4  Seven proteins survive quad-concordant triangulation",
    "  7.5  Causalome integration and pharmacologic targeting",
    "Discussion",
    "Methods",
    "Main Figures 1–6",
    "Extended Data Figures 1–6",
    "Supplementary Tables S1–S13",
]
for item in outline_items:
    doc.add_paragraph(item, style="List Number" if not item.startswith("  ") else "List Bullet")

doc.add_page_break()


# ═══════════════════════════════════════════════════════════════════════════
#  ABSTRACT
# ═══════════════════════════════════════════════════════════════════════════
add_heading("Abstract", level=1)

placeholder("To be finalised after results are locked. Draft in Manuscript Plan document.")

doc.add_page_break()


# ═══════════════════════════════════════════════════════════════════════════
#  INTRODUCTION
# ═══════════════════════════════════════════════════════════════════════════
add_heading("Introduction", level=1)

placeholder("To be drafted. Key elements: GLP-1RA lean-mass loss clinical problem; "
            "gap in causal proteomic understanding; triangulation framework; hypotheses.")

doc.add_page_break()


# ═══════════════════════════════════════════════════════════════════════════
#  RESULTS
# ═══════════════════════════════════════════════════════════════════════════
add_heading("Results", level=1)

# ─── 7.1 ────────────────────────────────────────────────────────────────
add_heading(
    "Proteome-wide association study of appendicular lean mass identifies "
    "1,511 proteins associated with ALST independent of body size",
    level=2,
)

doc.add_paragraph(
    "To map the circulating protein landscape of lean mass, we performed a proteome-wide "
    "association study (PWAS) of appendicular lean soft tissue (ALST) across the full UK "
    "Biobank Olink Explore panel. We tested 2,923 proteins for association with ALST in "
    "a model adjusting for body mass index (BMI), age, sex, assessment centre, 40 genetic "
    "principal components, household income, and glycaemic status, so that reported effect "
    "sizes reflect the relationship between each protein and lean mass independent of body "
    "size (Methods). Analytic sample sizes ranged from 30,590 to 38,800 per protein "
    "depending on assay missingness."
)

doc.add_paragraph(
    "A total of 1,511 proteins (51.7%) reached Bonferroni significance "
    "(P < 1.71 \u00d7 10\u207b\u2075), and 2,006 (68.6%) were significant at a "
    "false-discovery rate (FDR) of 5%. The predominant direction of association was "
    "inverse: 1,251 of the 1,511 Bonferroni-significant proteins had negative betas "
    "(higher circulating protein associated with lower ALST), compared with 260 proteins "
    "with positive betas (higher protein associated with higher ALST). This asymmetry "
    "suggests that the majority of lean-mass-associated proteins reflect catabolic, "
    "inflammatory, or inhibitory pathways, with a smaller set marking anabolic or "
    "protective biology."
)

p = doc.add_paragraph(
    "The strongest associations spanned diverse biological domains. "
)
p.add_run(
    "Among proteins with large negative effect sizes, leptin (LEP; \u03b2 = \u22120.628, "
    "P = 1.3 \u00d7 10\u207b\u00b9\u2076\u2078) and neurocan (NCAN; \u03b2 = \u22120.525, "
    "P = 2.0 \u00d7 10\u207b\u00b2\u2078\u00b9) showed the largest magnitudes — reflecting "
    "adipokine and neural proteoglycan biology, respectively. Myelin oligodendrocyte "
    "glycoprotein (MOG; \u03b2 = \u22120.446, P = 1.8 \u00d7 10\u207b\u00b2\u00b9\u2076) and "
    "seizure-related 6 homolog-like (SEZ6L; \u03b2 = \u22120.440, P = 1.9 \u00d7 10\u207b\u00b2\u00b9\u00b9) "
    "extended the inverse signal to the neuroimmune axis. Among proteins with positive betas, "
    "myomesin-3 (MYOM3; \u03b2 = +0.554, P = 1.2 \u00d7 10\u207b\u00b2\u2077\u2076) and "
    "myosin-binding protein C1 (MYBPC1; \u03b2 = +0.423, P = 1.8 \u00d7 10\u207b\u00b9\u2075\u2079) "
    "are structural muscle proteins, and myosin light chain 3 (MYL3; \u03b2 = +0.468, "
    "P = 4.9 \u00d7 10\u207b\u00b9\u2079\u00b9) is a sarcomeric contractile protein — "
    "providing face validity that the ALST phenotype captures genuine muscle biology "
)
p.add_run("(Figure 2A)").bold = True
p.add_run(".")

doc.add_paragraph(
    "The breadth of signal — over half the measured proteome reaching genome-wide-equivalent "
    "significance — motivated the use of causal inference methods to distinguish proteins "
    "that drive lean mass variation from those that are merely correlated with it."
)

# ─── 7.2 ────────────────────────────────────────────────────────────────
add_heading(
    "Two-platform cis-pQTL Mendelian randomization confirms causal effects "
    "on lean mass for 25 proteins",
    level=2,
)

doc.add_paragraph(
    "To test whether the observed protein\u2013ALST associations reflect causal effects, we "
    "performed cis-pQTL Mendelian randomization (MR) using instruments from two independent "
    "proteomic platforms, providing cross-platform and cross-population replication of "
    "causal estimates."
)

p = doc.add_paragraph()
bold_run(p, "Tier 2 — UKB Pharma Proteomics Project (UKB-PPP). ")
p.add_run(
    "We extracted cis-pQTL instruments from Supplementary Table 10 of Sun et al. (Nature 2023) "
    "for 1,149 ALST Bonferroni-significant proteins with at least one cis instrument "
    "(P < 1.7 \u00d7 10\u207b\u00b9\u00b9). All 1,149 proteins had exactly one cis instrument, "
    "yielding Wald-ratio estimates throughout. The outcome was the BMI-adjusted ALST GWAS "
    "conducted in 412,246 UK Biobank participants in the held-out (non-proteomics) sample, "
    "ensuring zero sample overlap between exposure and outcome GWAS. Of 1,149 proteins tested, "
    "180 (15.7%) reached FDR < 0.05 and 67 (5.8%) reached Bonferroni significance."
)

p2 = doc.add_paragraph()
bold_run(p2, "Tier 3 — deCODE Genetics (external replication). ")
p2.add_run(
    "To provide a true two-sample design with no population overlap, we extracted cis-pQTL "
    "instruments from the deCODE Genetics Icelandic proteogenomics study (Ferkingstad et al., "
    "Nature Genetics 2021; N \u2248 35,000; SomaScan platform). 593 proteins had at least one "
    "cis-significant SNP within \u00b11 Mb of the transcription start site "
    "(P < 5 \u00d7 10\u207b\u2078; GENCODE v44, GRCh38 coordinates). Of these, 320 (54.0%) "
    "had \u22652 independent cis instruments after distance-based pruning (500 kb windows), "
    "enabling inverse-variance weighted MR with full sensitivity analyses (weighted median, "
    "MR-Egger). The remaining 273 proteins had a single instrument (Wald ratio). "
    "69 proteins (11.6%) reached FDR < 0.05 and 55 (9.3%) reached Bonferroni significance. "
    "Steiger directionality confirmed the correct causal direction (protein \u2192 ALST) for "
    "566 of 593 proteins (95.4%)."
)

doc.add_paragraph(
    "Across the 543 proteins tested on both platforms, 38 were FDR-significant in both "
    "ST10 and deCODE analyses. We applied a stringent triple-concordance criterion requiring "
    "(i) Bonferroni-significant PWAS association, (ii) FDR < 0.05 in the ST10 MR, and "
    "(iii) FDR < 0.05 in the deCODE MR, with concordant direction of effect across all three "
    "modalities. Twenty-five proteins met this criterion, establishing them as high-confidence "
    "causal determinants of lean mass with convergent evidence from observational, "
    "UKB-internal genetic, and external Icelandic genetic analyses."
)

p3 = doc.add_paragraph(
    "Among the triple-concordant proteins, several exhibited large and consistent causal "
    "effects across both platforms. "
)
p3.add_run(
    "Oligodendrocyte myelin glycoprotein (OMG) had the largest concordant MR effect sizes "
    "(\u03b2_ST10 = \u22120.474, P = 1.7 \u00d7 10\u207b\u00b9\u00b9; \u03b2_deCODE = \u22120.565, "
    "P = 1.3 \u00d7 10\u207b\u00b9\u2079), suggesting that genetically elevated OMG causally "
    "reduces lean mass. HEXIM1, a transcriptional regulator, showed even larger absolute "
    "magnitudes (\u03b2_ST10 = \u22120.867, P = 2.4 \u00d7 10\u207b\u00b2\u2070; "
    "\u03b2_deCODE = \u22120.768, P = 9.9 \u00d7 10\u207b\u00b9\u00b9). "
    "TNFRSF11B (osteoprotegerin; \u03b2_ST10 = \u22120.203, P = 3.8 \u00d7 10\u207b\u00b9\u2070; "
    "\u03b2_deCODE = \u22120.243, P = 1.0 \u00d7 10\u207b\u2077) and "
    "FGF2 (fibroblast growth factor 2; \u03b2_ST10 = \u22120.069, P = 3.2 \u00d7 10\u207b\u00b9\u00b3; "
    "\u03b2_deCODE = \u22120.045, P = 2.5 \u00d7 10\u207b\u00b3) linked bone/growth-factor "
    "signalling to lean-mass regulation. AGRN (agrin; \u03b2_ST10 = \u22120.103, "
    "P = 1.2 \u00d7 10\u207b\u2078; \u03b2_deCODE = \u22120.114, P = 3.9 \u00d7 10\u207b\u2078) "
    "— a proteoglycan essential for neuromuscular junction formation — provided direct "
    "mechanistic plausibility for an effect on skeletal muscle mass. The sole positive-direction "
    "triple-concordant protein was lymphotoxin-alpha (LTA; \u03b2_ST10 = +0.072, "
    "P = 3.9 \u00d7 10\u207b\u00b9\u2077; \u03b2_deCODE = +0.621, P = 1.3 \u00d7 10\u207b\u00b3), "
    "suggesting that genetically elevated LTA is associated with increased lean mass "
)
p3.add_run("(Figure 3)").bold = True
p3.add_run(".")

# ─── 7.3 ────────────────────────────────────────────────────────────────
add_heading(
    "Semaglutide moves 56 lean-mass-associated proteins in the direction "
    "harmful to lean mass",
    level=2,
)

doc.add_paragraph(
    "Having established the causal protein architecture of lean mass, we next asked whether "
    "semaglutide — the most widely prescribed GLP-1 receptor agonist — perturbs this "
    "architecture favourably or unfavourably. We integrated proteomic treatment-effect data "
    "from two semaglutide randomised controlled trials: STEP 1 (2.4 mg semaglutide in "
    "obesity without type 2 diabetes) and STEP 2 (1.0 mg or 2.4 mg semaglutide in obesity "
    "with type 2 diabetes). For each PWAS-significant protein, we classified the semaglutide "
    "effect as \u2018aggravating\u2019 if the drug shifted the protein in a direction "
    "harmful to lean mass: raising proteins whose higher levels causally decrease ALST "
    "(negative PWAS \u03b2), or lowering proteins whose higher levels causally increase ALST "
    "(positive PWAS \u03b2)."
)

doc.add_paragraph(
    "Fifty-six proteins met this criterion. They fell into two mechanistic classes: "
    "43 proteins were lean-mass-harmful proteins raised by semaglutide, and 13 were "
    "lean-mass-beneficial proteins lowered by semaglutide."
)

p = doc.add_paragraph()
bold_run(p, "Semaglutide raises lean-mass-harmful proteins. ")
p.add_run(
    "Among the 43 proteins in this class, the most pronounced semaglutide effects were "
    "observed for CPB1 (carboxypeptidase B1; PWAS \u03b2 = \u22120.072; STEP 1 "
    "\u03b2 = +0.976, P = 3.9 \u00d7 10\u207b\u2077\u2076; STEP 2 \u03b2 = +1.112, "
    "P = 8.8 \u00d7 10\u207b\u00b3\u2077), "
    "PRSS2 (trypsinogen-2; PWAS \u03b2 = \u22120.151; STEP 1 \u03b2 = +0.879, "
    "P = 2.5 \u00d7 10\u207b\u2076\u2076; STEP 2 \u03b2 = +0.942, "
    "P = 1.5 \u00d7 10\u207b\u00b3\u00b3), "
    "and GRN (progranulin; PWAS \u03b2 = \u22120.137; STEP 1 \u03b2 = +0.499, "
    "P = 1.3 \u00d7 10\u207b\u00b2\u2075; STEP 2 \u03b2 = +0.442, "
    "P = 2.8 \u00d7 10\u207b\u00b9\u00b2). "
    "SLITRK1 (PWAS \u03b2 = \u22120.422; STEP 1 \u03b2 = +0.435, "
    "P = 3.9 \u00d7 10\u207b\u00b2\u2070) had both the largest PWAS effect size "
    "among the 56 aggravated proteins and a substantial semaglutide-induced increase, "
    "making it among the most consequential aggravated targets. "
    "SERPINA3 (PWAS \u03b2 = \u22120.218; STEP 1 \u03b2 = +0.357; STEP 2 \u03b2 = +0.392) "
    "and ITIH3 (PWAS \u03b2 = \u22120.221; STEP 1 \u03b2 = +0.343; STEP 2 \u03b2 = +0.247) "
    "represent inflammatory and extracellular matrix biology, respectively."
)

p2 = doc.add_paragraph()
bold_run(p2, "Semaglutide lowers lean-mass-beneficial proteins. ")
p2.add_run(
    "Among the 13 proteins in this class, cartilage oligomeric matrix protein (COMP; "
    "PWAS \u03b2 = +0.328; STEP 1 \u03b2 = \u22120.531, P = 1.1 \u00d7 10\u207b\u00b2\u00b2; "
    "STEP 2 \u03b2 = \u22120.286) "
    "and secreted frizzled-related protein 4 (SFRP4; PWAS \u03b2 = +0.263; STEP 1 "
    "\u03b2 = \u22120.608, P = 3.6 \u00d7 10\u207b\u00b2\u2079; STEP 2 "
    "\u03b2 = \u22120.389) showed the largest reductions — proteins whose higher levels "
    "are beneficial for lean mass but are suppressed by semaglutide. "
    "Cadherin-5 (CDH5; PWAS \u03b2 = +0.114; STEP 1 \u03b2 = \u22120.187; STEP 2 "
    "\u03b2 = \u22120.188) and cerebellin-4 (CBLN4; PWAS \u03b2 = +0.123; STEP 1 "
    "\u03b2 = \u22120.268; STEP 2 \u03b2 = \u22120.171) further extended this class "
    "to vascular and synaptic biology "
)
p2.add_run("(Figure 4)").bold = True
p2.add_run(".")

doc.add_paragraph(
    "The identification of two distinct mechanistic classes — semaglutide raising harmful "
    "proteins and lowering beneficial ones — suggests that GLP-1RA-associated lean-mass "
    "loss is not a single-pathway phenomenon but involves the simultaneous perturbation of "
    "multiple independent causal axes."
)

# ─── 7.4 ────────────────────────────────────────────────────────────────
add_heading(
    "Seven proteins survive quad-concordant triangulation across all four "
    "evidence modalities",
    level=2,
)

doc.add_paragraph(
    "We next applied a fourth concordance gate, requiring that the semaglutide trial "
    "proteomics confirmed the aggravation in at least one trial arm (STEP 1 or STEP 2 "
    "nominal P < 0.05, concordant direction), in addition to the three prior gates "
    "(PWAS Bonferroni significance, ST10 MR FDR < 0.05, deCODE MR FDR < 0.05, concordant "
    "direction). Seven proteins survived this quad-concordant triangulation, representing "
    "the highest-confidence causal targets where all four independent evidence streams "
    "converge."
)

add_table(
    ["Protein", "PWAS \u03b2", "ST10 MR \u03b2", "deCODE MR \u03b2",
     "STEP 1 \u03b2", "STEP 2 \u03b2", "Biology"],
    [
        ["PROC", "\u22120.263", "\u22120.135", "\u22120.187",
         "+0.229", "+0.247", "Protein C; coagulation / inflammation"],
        ["ITIH3", "\u22120.221", "\u22120.082", "\u22120.034",
         "+0.343", "+0.247", "Inter-alpha-trypsin inhibitor; ECM stabilisation"],
        ["HYAL1", "\u22120.172", "\u22120.100", "\u22120.250",
         "+0.315", "+0.431", "Hyaluronidase 1; ECM degradation"],
        ["OMG", "\u22120.126", "\u22120.474", "\u22120.565",
         "+0.200", "+0.184", "Oligodendrocyte myelin glycoprotein"],
        ["ARSB", "\u22120.137", "\u22120.073", "\u22120.100",
         "+0.026", "+0.129", "Arylsulfatase B; lysosomal sulfatase"],
        ["TF", "\u22120.133", "\u22120.055", "\u22120.162",
         "+0.252", "+0.086", "Transferrin; iron transport"],
        ["ENSA", "\u22120.078", "\u22120.514", "\u22120.446",
         "+0.093", "\u22120.052", "Endosulfine alpha; cAMP-regulated phosphoprotein"],
    ],
)

doc.add_paragraph(
    "All seven proteins had negative PWAS betas (higher protein levels associated with "
    "lower ALST), negative MR betas on both genetic platforms (genetically elevated protein "
    "causally decreases lean mass), and were raised by semaglutide in at least one trial arm. "
    "The convergence of evidence across four modalities — observational proteomics, "
    "UKB-internal Mendelian randomization, external Icelandic Mendelian randomization, and "
    "randomised semaglutide trial data — cannot be explained by any single source of bias, "
    "as each modality is vulnerable to distinct threats (confounding, instrument invalidity, "
    "reverse causation, and trial-specific effects, respectively)."
)

p = doc.add_paragraph(
    "Among the quad-concordant proteins, HYAL1 (hyaluronidase 1) is of particular "
    "mechanistic interest. "
)
p.add_run(
    "It exhibited the strongest deCODE MR effect (\u03b2 = \u22120.250, "
    "P = 2.7 \u00d7 10\u207b\u2077; 3 instruments; Cochran's Q P = 0.90, no heterogeneity; "
    "MR-Egger intercept P = 0.33, no directional pleiotropy; Steiger correct direction) and "
    "the largest STEP 2 increase (\u03b2 = +0.431, P = 8.1 \u00d7 10\u207b\u2078), suggesting "
    "that semaglutide-induced HYAL1 elevation degrades hyaluronan in the extracellular "
    "matrix, potentially contributing to connective tissue loss that accompanies "
    "lean-mass reduction."
)

doc.add_paragraph(
    "OMG had the largest absolute MR effect sizes across both platforms "
    "(\u03b2_ST10 = \u22120.474; \u03b2_deCODE = \u22120.565) and was also raised by "
    "semaglutide in both STEP 1 (\u03b2 = +0.200, P = 8.8 \u00d7 10\u207b\u2075) and "
    "STEP 2 (\u03b2 = +0.184, P = 0.020), implicating neural\u2013muscle crosstalk in "
    "GLP-1RA-associated lean-mass vulnerability."
)

p2 = doc.add_paragraph(
    "PROC (Protein C) links the coagulation cascade to lean-mass biology: genetically "
    "elevated PROC reduces lean mass (concordant across both MR platforms), and semaglutide "
    "raises PROC in both STEP 1 (\u03b2 = +0.229, P = 1.1 \u00d7 10\u207b\u2074) and STEP 2 "
    "(\u03b2 = +0.247, P = 6.2 \u00d7 10\u207b\u00b3), potentially through weight-loss-induced "
    "changes in hepatic protein synthesis "
)
p2.add_run("(Figure 5)").bold = True
p2.add_run(".")


# ─── 7.5 ────────────────────────────────────────────────────────────────
add_heading(
    "Causalome integration and pharmacologic targeting",
    level=2,
)

placeholder(
    "PENDING — Causalome DB analysis. This section will cross-reference the 56 "
    "semaglutide-aggravated proteins against the Causalome database of published MR "
    "results linking circulating proteins to diverse clinical outcomes. Will identify "
    "shared causal nodes (proteins with MR evidence for both lean mass and other disease "
    "axes), contextualise aggravated proteins within the broader causal landscape, and "
    "report DrugBank pharmacologic matches for actionable targets. Figures 6A–C."
)


# ═══════════════════════════════════════════════════════════════════════════
#  DISCUSSION
# ═══════════════════════════════════════════════════════════════════════════
doc.add_page_break()
add_heading("Discussion", level=1)

placeholder("To be drafted after Results section is reviewed and Causalome analysis is complete.")


# ═══════════════════════════════════════════════════════════════════════════
#  METHODS
# ═══════════════════════════════════════════════════════════════════════════
doc.add_page_break()
add_heading("Methods", level=1)

placeholder("To be drafted. Outline in Manuscript Plan document (sections 9.1–9.12).")


# ═══════════════════════════════════════════════════════════════════════════
#  FIGURE LEGENDS
# ═══════════════════════════════════════════════════════════════════════════
doc.add_page_break()
add_heading("Figure Legends", level=1)

for fig_num, legend in [
    ("Figure 1", "Study design and five-modality triangulation framework."),
    ("Figure 2", "Proteome-wide association study of appendicular lean soft tissue."),
    ("Figure 3", "Two-platform cis-pQTL Mendelian randomization: UKB-PPP ST10 and deCODE."),
    ("Figure 4", "Semaglutide aggravates 56 lean-mass-associated proteins."),
    ("Figure 5", "Quad-concordant proteins: convergent evidence across four modalities."),
    ("Figure 6", "Causalome integration and pharmacologic targeting."),
]:
    p = doc.add_paragraph()
    bold_run(p, fig_num + ". ")
    p.add_run(legend)
    placeholder(f"Full legend for {fig_num} to be written with final figure.")


# ═══════════════════════════════════════════════════════════════════════════
#  SAVE
# ═══════════════════════════════════════════════════════════════════════════
outpath = os.path.join(
    os.environ.get("ALST_REPO", "."),
    "ALST_Manuscript_Draft.docx",
)
doc.save(outpath)
print(f"Saved to {outpath}")
