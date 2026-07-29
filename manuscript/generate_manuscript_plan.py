#!/usr/bin/env python3
"""Generate ALST lean-mass manuscript plan as a Word document."""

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
style.paragraph_format.space_after = Pt(4)
style.paragraph_format.line_spacing = 1.15

# ── Helper ──────────────────────────────────────────────────────────────────
def add_heading(text, level=1):
    h = doc.add_heading(text, level=level)
    for run in h.runs:
        run.font.color.rgb = RGBColor(0x1B, 0x1B, 0x1B)
    return h

def bold_run(paragraph, text):
    r = paragraph.add_run(text)
    r.bold = True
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
                r.font.size = Pt(10)
    for i, row in enumerate(rows):
        for j, val in enumerate(row):
            cell = t.rows[i + 1].cells[j]
            cell.text = str(val)
            for p in cell.paragraphs:
                for r in p.runs:
                    r.font.size = Pt(10)
    return t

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

sub = doc.add_paragraph()
sub.alignment = WD_ALIGN_PARAGRAPH.CENTER
sub.add_run("Manuscript Plan — Working Document").font.size = Pt(12)

sub2 = doc.add_paragraph()
sub2.alignment = WD_ALIGN_PARAGRAPH.CENTER
r2 = sub2.add_run("Target: Nature Medicine / Lancet Diabetes & Endocrinology")
r2.italic = True
r2.font.size = Pt(11)

sub3 = doc.add_paragraph()
sub3.alignment = WD_ALIGN_PARAGRAPH.CENTER
sub3.add_run("May 2026").font.size = Pt(11)

doc.add_page_break()

# ═══════════════════════════════════════════════════════════════════════════
#  1. SCIENTIFIC NARRATIVE
# ═══════════════════════════════════════════════════════════════════════════
add_heading("1  Scientific Narrative and Positioning", level=1)

doc.add_paragraph(
    "GLP-1 receptor agonists such as semaglutide produce substantial weight loss, but a "
    "clinically significant fraction of the lost mass is lean tissue — a liability for "
    "sarcopenia, frailty, and long-term metabolic health. Which circulating proteins "
    "causally influence lean mass, and which of those proteins are worsened rather than "
    "improved by semaglutide? Answering this question would identify the molecular "
    "mechanisms underlying GLP-1RA-induced lean-mass loss and nominate adjunctive "
    "therapeutic targets."
)

doc.add_paragraph(
    "This manuscript combines five independent lines of evidence — observational "
    "proteomics (PWAS), two-platform cis-pQTL Mendelian randomization (UKB-PPP and "
    "deCODE), semaglutide trial proteomics (STEP 1/2), and the Causalome database of "
    "published MR results — to identify 56 proteins for which semaglutide moves the "
    "proteome in a direction that is unfavourable for lean mass. For seven of these "
    "proteins, all four primary evidence streams converge, and Causalome integration "
    "places them within a broader multi-trait causal architecture, establishing them as "
    "high-confidence targets for adjunctive intervention."
)

p = doc.add_paragraph()
bold_run(p, "One-sentence thesis: ")
p.add_run(
    "Proteogenomic triangulation across observational, genetic, and experimental "
    "modalities reveals that semaglutide aggravates a specific subset of the causal "
    "protein architecture of lean mass — identifying actionable targets for combination "
    "therapy to preserve muscle during GLP-1RA treatment."
)

# ═══════════════════════════════════════════════════════════════════════════
#  2. KEY RESULTS IN NUMBERS
# ═══════════════════════════════════════════════════════════════════════════
add_heading("2  Key Results at a Glance", level=1)

add_table(
    ["Evidence layer", "N proteins / detail", "Source"],
    [
        ["PWAS (ALST | BMI, full Olink panel)", "2,923 tested; 1,511 Bonferroni-significant (51.7%)",
         "UKB Olink, N ≈ 30,500–38,700 per protein"],
        ["Tier 2 MR: UKB-PPP ST10 cis-pQTL → ALST", "1,149 proteins with instruments",
         "Sun et al. Nature 2023"],
        ["Tier 3 MR: deCODE cis-pQTL → ALST", "~1,001 proteins with instruments",
         "Ferkingstad et al. Nat Genet 2021"],
        ["Triple concordant (PWAS + ST10 MR + deCODE MR)", "25 proteins",
         "Direction-concordant, both MR FDR < 0.05"],
        ["Quad concordant (+ STEP 1 or STEP 2)", "7 proteins",
         "PROC, ITIH3, HYAL1, OMG, ARSB, TF, ENSA"],
        ["Semaglutide-aggravated lean-mass proteins", "56 proteins",
         "PWAS Bonf + semaglutide moves protein in ALST-harmful direction"],
    ],
)

# ═══════════════════════════════════════════════════════════════════════════
#  3. STUDY DESIGN OVERVIEW
# ═══════════════════════════════════════════════════════════════════════════
doc.add_page_break()
add_heading("3  Study Design — Five-Modality Triangulation", level=1)

doc.add_paragraph(
    "The analysis flows through five interconnected layers, each addressing a distinct "
    "threat to causal inference. The strength of the manuscript lies in the convergence "
    "of results across layers that share no common biases."
)

add_heading("3.1  Layer 1 — Observational PWAS (association)", level=2)

add_bullet("ALST ~ I(scale(protein)) + age + sex + centre + 40 PCs + income + BMI + GlycemicStatus",
           bold_prefix="Model: ")
add_bullet("2,923 proteins (full Olink Explore panel); N ≈ 30,500–38,700 per protein",
           bold_prefix="Scale: ")
add_bullet("Bonferroni P < 1.71 × 10⁻⁵; Benjamini–Hochberg FDR < 0.05",
           bold_prefix="Thresholds: ")
add_bullet(
    "Establishes the observational effect-size landscape. The BMI-adjusted model "
    "ensures the estimand is protein–lean-mass conditional on body size — not a "
    "surrogate for body weight.",
    bold_prefix="Rationale: "
)

add_heading("3.2  Layer 2 — Tier 2 MR: UKB-PPP ST10 cis-pQTL → ALST", level=2)

add_bullet("Sun et al. Nature 2023, Supplementary Table 10 cis-pQTLs (P < 1.7 × 10⁻¹¹)",
           bold_prefix="Instruments: ")
add_bullet("BMI-adjusted ALST GWAS (REGENIE) in the UKB held-out (non-proteomics) sample, "
           "N ≈ 412,000. Zero overlap by design between pQTL and outcome GWAS.",
           bold_prefix="Outcome: ")
add_bullet("Predominantly Wald ratio (single cis instrument per protein); IVW where ≥ 2 SNPs",
           bold_prefix="Method: ")
add_bullet("F-statistics, Steiger directionality, Cochran's Q, MR-Egger intercept",
           bold_prefix="Sensitivity: ")
add_bullet("1,149 proteins tested; FDR and Bonferroni correction applied",
           bold_prefix="Coverage: ")

add_heading("3.3  Layer 3 — Tier 3 MR: deCODE cis-pQTL → ALST (external replication)", level=2)

add_bullet("deCODE Genetics Icelandic cohort (SomaScan; N ≈ 35,000); genome-wide summary stats. "
           "Cis window ±1 Mb of TSS (GENCODE v44, GRCh38); P < 5 × 10⁻⁸ (fallback 5 × 10⁻⁶).",
           bold_prefix="Instruments: ")
add_bullet("Same UKB ALST|BMI GWAS (held-out). Zero sample overlap (Iceland vs UK).",
           bold_prefix="Outcome: ")
add_bullet("IVW / Wald ratio; distance-based pruning (500 kb). Many proteins yield multiple "
           "independent cis instruments → full sensitivity suite (weighted median, MR-Egger).",
           bold_prefix="Method: ")
add_bullet(
    "Cross-platform (SomaScan vs Olink) and cross-population (Iceland vs UK) replication "
    "eliminates platform artefact and within-UKB structure as explanations.",
    bold_prefix="Value: "
)

add_heading("3.4  Layer 4 — STEP 1/2 semaglutide trial proteomics", level=2)

add_bullet("Proteomic change (β, SE, P) under semaglutide vs placebo for each protein, "
           "from STEP 1 (obesity, non-T2D) and STEP 2 (T2D).",
           bold_prefix="Data: ")
add_bullet(
    "The experimental direction of protein change under pharmacotherapy provides a "
    "modality that shares no bias with observational or genetic designs. If semaglutide "
    "moves a protein in the direction that is harmful for lean mass (per PWAS and MR), "
    "that protein is 'semaglutide-aggravated'.",
    bold_prefix="Logic: "
)

add_heading("3.5  Layer 5 — Concordance and triangulation", level=2)

doc.add_paragraph(
    "Proteins are classified by nested concordance across layers:"
)

add_table(
    ["Tier", "Requires", "N proteins"],
    [
        ["Triple concordant", "PWAS Bonf + ST10 MR FDR < 0.05 + deCODE MR FDR < 0.05, same direction", "25"],
        ["Quad concordant", "Triple + STEP 1 or STEP 2 nominal P < 0.05, concordant direction", "7"],
        ["Semaglutide-aggravated", "PWAS Bonf + semaglutide shifts protein in ALST-harmful direction", "56"],
    ],
)

doc.add_paragraph(
    "The 56 semaglutide-aggravated proteins are the translational centrepiece: they have "
    "strong observational evidence for an effect on lean mass, and semaglutide pushes "
    "them the wrong way. The subset with MR support (quad-concordant) have the strongest "
    "causal warrant."
)

# ═══════════════════════════════════════════════════════════════════════════
#  4. PROPOSED FIGURES
# ═══════════════════════════════════════════════════════════════════════════
doc.add_page_break()
add_heading("4  Proposed Main Figures", level=1)

add_table(
    ["Figure", "Panel(s)", "Content", "Message"],
    [
        ["1", "A–B",
         "A: Study design schematic (five-modality triangulation flow). "
         "B: Venn/UpSet showing protein overlap across evidence layers.",
         "Sets up the analytical logic; reader immediately sees the convergent design."],
        ["2", "A–C",
         "A: Volcano plot of the full-panel PWAS (2,923 proteins; ALST|BMI). "
         "B: Lollipop or bar chart of top 25 triple-concordant proteins ranked by PWAS |β|, "
         "with MR direction indicators. "
         "C: Variance-decomposition or R² panel showing protein panel explains X% of ALST variance.",
         "Establishes the observational landscape and identifies the strongest candidates."],
        ["3", "A–C",
         "A: Forest plot comparing ST10 MR vs deCODE MR betas for the 25 triple-concordant proteins. "
         "B: Scatter of ST10 MR β vs deCODE MR β across all overlapping proteins (cross-platform agreement). "
         "C: Steiger directionality summary (% correct direction).",
         "Demonstrates causal evidence and cross-platform replication."],
        ["4", "A–C",
         "A: Quadrant scatter — PWAS β (x) vs STEP 1 semaglutide β (y); colour by MR support. "
         "B: Same for STEP 2. "
         "C: Stacked bar showing protein counts in each quadrant (beneficial-reversed, "
         "beneficial-not-reversed, harmful-raised, harmful-not-raised).",
         "The central translational figure: semaglutide aggravates specific lean-mass proteins."],
        ["5", "A–B",
         "A: Heatmap of the 56 semaglutide-aggravated proteins × evidence streams "
         "(PWAS β, ST10 MR β, deCODE MR β, STEP 1 β, STEP 2 β). "
         "B: Highlight the 7 quad-concordant proteins with forest-plot insets.",
         "Comprehensive per-protein evidence display; the 'money figure' for reviewers."],
        ["6", "A–C",
         "A: Causalome mashup — cross-reference 56 aggravated proteins against the Causalome DB "
         "(prior MR evidence for the same proteins on other traits/exposures); heatmap or tile "
         "plot of causal evidence breadth per protein. "
         "B: DrugBank / pharmacologic targeting: existing drugs matched to aggravated proteins "
         "→ candidates for adjunctive therapy. "
         "C: Summary network: aggravated proteins × causalome traits × drug matches.",
         "Translational endgame: causalome context shows these are not orphan findings — they "
         "sit within a broader causal architecture — and DrugBank identifies actionable agents."],
    ],
)

# ═══════════════════════════════════════════════════════════════════════════
#  5. PROPOSED EXTENDED DATA FIGURES
# ═══════════════════════════════════════════════════════════════════════════
add_heading("5  Proposed Extended Data Figures", level=1)

add_table(
    ["ED Figure", "Content"],
    [
        ["ED 1", "Manhattan plot of the ALST|BMI GWAS (REGENIE, held-out sample) — face validity"],
        ["ED 2", "Instrument strength: F-statistic distribution for ST10 and deCODE instruments"],
        ["ED 3", "MR sensitivity analyses: MR-Egger intercepts, Cochran's Q, leave-one-out "
                  "(for multi-instrument proteins from deCODE)"],
        ["ED 4", "Comparison of MR estimates from BMI-adjusted vs unadjusted ALST GWAS outcome "
                  "(sensitivity for collider bias)"],
        ["ED 5", "Full PWAS β vs STEP 1/2 β for all 2,923 proteins (not just Bonferroni-significant)"],
        ["ED 6", "Causalome context: for each of the 56 aggravated proteins, tile plot of "
                  "prior MR evidence across traits (cardiometabolic, renal, hepatic, neurological) "
                  "from the Causalome DB — highlights shared causal nodes"],
    ],
)

# ═══════════════════════════════════════════════════════════════════════════
#  6. PROPOSED SUPPLEMENTARY TABLES
# ═══════════════════════════════════════════════════════════════════════════
add_heading("6  Proposed Supplementary Tables", level=1)

add_table(
    ["Table", "Description"],
    [
        ["S1", "Full PWAS results: 2,923 proteins × ALST|BMI (β, SE, P, FDR, Bonferroni, N)"],
        ["S2", "ST10 cis-pQTL MR results: 1,149 proteins (method, N_SNP, β, SE, P, FDR, Bonferroni, "
               "F-stat, Steiger)"],
        ["S3", "deCODE cis-pQTL MR results (same columns; chunked analysis merged)"],
        ["S4", "Master evidence table: 2,923 proteins with all five evidence layers merged"],
        ["S5", "Triple-concordant proteins (25): full evidence detail"],
        ["S6", "Quad-concordant proteins (7): full evidence detail"],
        ["S7", "Semaglutide-aggravated proteins (56): the SuppTable with mechanism annotation, "
               "PWAS, both MR, STEP 1/2"],
        ["S8", "Instrument-level data: per-SNP β, SE, P, F-stat, rsID, cis/trans, alleles for "
               "all MR analyses"],
        ["S9", "MR sensitivity: heterogeneity (Cochran's Q), pleiotropy (MR-Egger intercept), "
               "Steiger directionality for all proteins"],
        ["S10", "Sensitivity: MR with unadjusted ALST GWAS outcome (no BMI covariate) — "
                "concordance with primary analysis"],
        ["S11", "Causalome mashup: for each of the 56 aggravated proteins, all prior MR evidence "
                "from the Causalome DB (trait, exposure/outcome direction, β, P, source study)"],
        ["S12", "DrugBank pharmacologic matches for aggravated proteins"],
        ["S13", "GWAS summary statistics manifest (file paths, N, covariates, genome build)"],
    ],
)

# ═══════════════════════════════════════════════════════════════════════════
#  7. RESULTS SECTION OUTLINE
# ═══════════════════════════════════════════════════════════════════════════
doc.add_page_break()
add_heading("7  Results Section — Detailed Outline", level=1)

add_heading("7.1  Proteome-wide association with lean mass identifies 1,511 proteins", level=2)
doc.add_paragraph(
    "Open with the scale of discovery: 2,923 proteins tested, 1,511 Bonferroni-significant "
    "(51.7%), 2,006 FDR < 0.05 (68.6%). Emphasise the BMI-adjusted estimand — these are "
    "associations with lean mass independent of body size. Highlight the top proteins by "
    "effect size: SLITRK1 (β = −0.42), COMP (β = +0.33), MYOM2 (β = +0.30) — spanning "
    "neural, cartilage/ECM, and muscle biology. Note that the breadth of signal (>50% of "
    "the measured proteome) motivates causal inference to distinguish drivers from bystanders. "
    "→ Figure 2A."
)

add_heading("7.2  Mendelian randomization confirms causal effects for 25 proteins across two platforms", level=2)
doc.add_paragraph(
    "Two-platform MR design: (i) UKB-PPP ST10 cis-pQTLs (1,149 proteins tested), "
    "(ii) deCODE cis-pQTLs (~1,001 proteins; Icelandic cohort, SomaScan platform). "
    "Both use the same BMI-adjusted ALST GWAS outcome in the UKB held-out sample. "
    "25 proteins are triple-concordant: PWAS direction matches MR direction in both "
    "platforms, with FDR < 0.05 in each. Cross-platform and cross-population concordance "
    "rules out platform artefact and population stratification. Highlight biologically "
    "interpretable exemplars: OMG (oligodendrocyte myelin glycoprotein; β_ST10 = −0.47, "
    "β_deCODE = −0.56), TNFRSF11B (OPG; β_ST10 = −0.20, β_deCODE = −0.24), "
    "FGF2 (β_ST10 = −0.07, β_deCODE = −0.04), HEXIM1 (β_ST10 = −0.87, β_deCODE = −0.77). "
    "All 25 have correct Steiger directionality (protein → ALST). "
    "→ Figure 3."
)

add_heading("7.3  Semaglutide moves 56 lean-mass proteins in the wrong direction", level=2)
doc.add_paragraph(
    "For each PWAS-significant protein, we classified the semaglutide effect from STEP 1 "
    "and STEP 2 as 'aggravating' if the drug shifted the protein in a direction harmful "
    "to lean mass — raising proteins whose higher levels associate with lower ALST, or "
    "lowering proteins whose higher levels associate with higher ALST. 56 proteins met this "
    "criterion across both trial arms. Two mechanistic classes emerge: (i) semaglutide "
    "raises lean-mass-harmful proteins (38 proteins, e.g. PRSS2 β_STEP1 = +0.88, "
    "GRN β_STEP1 = +0.50, SLITRK1 β_STEP1 = +0.44), and (ii) semaglutide lowers "
    "lean-mass-beneficial proteins (18 proteins, e.g. COMP β_STEP1 = −0.53, SFRP4 "
    "β_STEP1 = −0.61, CDH5 β_STEP1 = −0.19). "
    "→ Figure 4."
)

add_heading("7.4  Seven proteins survive quad-concordant triangulation", level=2)
doc.add_paragraph(
    "Adding STEP trial concordance as a fourth gate narrows the field to 7 quad-concordant "
    "proteins — PROC, ITIH3, HYAL1, OMG, ARSB, TF, ENSA — with convergent evidence from "
    "all four modalities. These are the highest-confidence causal targets. All have negative "
    "PWAS betas (higher protein → lower ALST), negative MR betas in both platforms, and "
    "are raised by semaglutide in STEP 1 and/or STEP 2. Biological annotation: PROC "
    "(Protein C, coagulation/inflammation), ITIH3 (inter-alpha-trypsin inhibitor, ECM "
    "stabilisation), HYAL1 (hyaluronidase, ECM degradation), OMG (myelin biology), "
    "ARSB (lysosomal sulfatase), TF (transferrin, iron transport), ENSA (cAMP-regulated "
    "phosphoprotein). "
    "→ Figure 5B."
)

add_heading("7.5  Causalome integration and pharmacologic targeting", level=2)
doc.add_paragraph(
    "To contextualise the 56 semaglutide-aggravated lean-mass proteins within the broader "
    "landscape of causal protein–trait relationships, we cross-referenced them against the "
    "Causalome database — a curated compendium of published Mendelian randomization results "
    "linking circulating proteins to diverse clinical outcomes (cardiometabolic, "
    "musculoskeletal, inflammatory, neurological). This 'mashup' reveals which of the 56 "
    "aggravated proteins have established causal roles beyond lean mass, identifying shared "
    "causal nodes that connect lean-mass vulnerability to other disease axes. Proteins with "
    "broad causal footprints across multiple traits (e.g. involvement in both lean mass and "
    "cardiovascular or renal outcomes) represent especially high-value therapeutic targets, "
    "as intervening on them could confer benefits across multiple organ systems — or, "
    "conversely, flag safety liabilities if semaglutide-driven changes propagate to other "
    "causal pathways. DrugBank cross-referencing identifies approved or investigational "
    "agents targeting the aggravated proteins, providing a pharmacologically tractable set "
    "of candidates for adjunctive therapy during GLP-1RA treatment. The convergence of "
    "lean-mass MR evidence, semaglutide trial data, causalome context, and existing drug "
    "annotations creates a five-layer translational funnel — from association through "
    "causation to druggability. "
    "→ Figure 6."
)

# ═══════════════════════════════════════════════════════════════════════════
#  8. DISCUSSION OUTLINE
# ═══════════════════════════════════════════════════════════════════════════
add_heading("8  Discussion — Key Points", level=1)

add_heading("8.1  Central advance", level=2)
doc.add_paragraph(
    "First systematic identification of circulating proteins that are (a) causally linked "
    "to lean mass via multi-platform MR, and (b) moved in the harmful direction by "
    "semaglutide. This reframes GLP-1RA-associated lean-mass loss as a targetable "
    "molecular process, not merely a side-effect of caloric restriction."
)

add_heading("8.2  Triangulation strength", level=2)
doc.add_paragraph(
    "The four evidence modalities — observational PWAS, UKB-PPP MR, deCODE MR, and STEP "
    "trial proteomics — share no common biases: confounding (observational), invalid "
    "instruments or pleiotropy (genetic), and reverse causation (trial) threaten different "
    "modalities. Concordance across all four cannot be explained by any single bias. "
    "This is the Lawlor et al. (2016) triangulation paradigm applied to body composition "
    "pharmacogenomics."
)

add_heading("8.3  Clinical implications", level=2)

add_bullet(
    "The 56 aggravated proteins define a 'lean-mass vulnerability signature' during "
    "GLP-1RA therapy. Monitoring these proteins during treatment could identify patients "
    "at highest risk for clinically significant lean-mass loss.",
    bold_prefix="Biomarker: "
)
add_bullet(
    "The 7 quad-concordant proteins — particularly PROC, HYAL1, and ARSB — are candidates "
    "for adjunctive pharmacotherapy. Existing agents (e.g. hyaluronidase inhibitors, "
    "recombinant protein C) could be repurposed.",
    bold_prefix="Drug targets: "
)
add_bullet(
    "Causalome integration reveals that several aggravated proteins have established "
    "causal roles across multiple disease axes (cardiovascular, renal, hepatic), "
    "suggesting that semaglutide-driven perturbation of these proteins may propagate "
    "beyond lean mass — both a therapeutic opportunity (multi-trait targets) and a "
    "safety consideration.",
    bold_prefix="Causalome context: "
)

add_heading("8.4  Relationship to the MAP-D parent study", level=2)
doc.add_paragraph(
    "This manuscript extends the MAP-D framework (BMI/HbA1c/TG-HDL causal proteomics) "
    "to a new outcome — lean mass — and introduces a new analytical concept: identifying "
    "proteins for which a specific drug aggravates the causal architecture. While the "
    "parent study asked 'which proteins drive metabolic disease?', this study asks "
    "'which causal proteins does semaglutide make worse for muscle?' — a complementary "
    "but clinically distinct question."
)

add_heading("8.5  Limitations", level=2)

add_bullet("Single-instrument MR for most proteins (Wald ratio from ST10); mitigated by "
           "deCODE replication with multi-SNP instruments for many proteins.")
add_bullet("ST10 pQTLs are not BMI-adjusted; estimand mismatch with BMI-adjusted ALST outcome. "
           "Mitigated by cis-only restriction and tier 1 validation (7-protein head-to-head).")
add_bullet("STEP trial proteomics reflect acute (68-week) pharmacologic effects; chronic effects "
           "on lean mass may differ.")
add_bullet("Olink and SomaScan platform differences may cause protein-specific discordance "
           "(addressed by requiring cross-platform concordance for the triple-concordant set).")
add_bullet("European-ancestry bias in UKB and deCODE; generalisability to other populations "
           "requires replication.")

# ═══════════════════════════════════════════════════════════════════════════
#  9. METHODS OUTLINE
# ═══════════════════════════════════════════════════════════════════════════
doc.add_page_break()
add_heading("9  Methods Section — Outline", level=1)

methods_items = [
    ("9.1  Study population",
     "UK Biobank (N ≈ 500K); Olink proteomics subsample (N ≈ 55K for PWAS); "
     "held-out non-proteomics sample (N ≈ 412K for outcome GWAS). Ancestry, consent, "
     "ethics approvals."),
    ("9.2  ALST phenotype definition",
     "ALST = 0.958 × Field 23129 − 0.166 × sex − 0.308 (DEXA-derived fat-free mass "
     "of arms + legs). Cite primary sarcopenia/body-composition literature."),
    ("9.3  Proteome-wide association study",
     "ALST ~ I(scale(protein)) + covariates (age, sex, centre, 40 PCs, income, BMI, "
     "GlycemicStatus). 2,923 proteins. Bonferroni and FDR thresholds."),
    ("9.4  GWAS of ALST (outcome for MR)",
     "REGENIE v4.x; BMI-adjusted; held-out sample; step 1 (chr22 null model) + "
     "step 2 (chr 1–22). Covariates match PWAS adjustment set."),
    ("9.5  Mendelian randomization — UKB-PPP ST10 (Tier 2)",
     "Instrument source, cis window, clumping parameters, MR methods (Wald/IVW), "
     "multiple testing, harmonisation, Steiger directionality."),
    ("9.6  Mendelian randomization — deCODE (Tier 3)",
     "Instrument extraction, genome build handling (rsID matching), distance-based "
     "pruning, parallelised SLURM execution, chunk merging."),
    ("9.7  STEP 1/2 semaglutide trial proteomics",
     "Data source, protein-level treatment effects (β, SE, P), mapping to Olink "
     "gene symbols."),
    ("9.8  Semaglutide-aggravated protein classification",
     "Definition: PWAS Bonferroni-significant AND semaglutide shifts protein in "
     "ALST-harmful direction. Two sub-classes: raises harmful / lowers beneficial."),
    ("9.9  Concordance tiers",
     "Triple concordant: PWAS + ST10 MR + deCODE MR, same direction, both MR FDR < 0.05. "
     "Quad concordant: triple + STEP 1 or STEP 2 nominal P < 0.05 concordant."),
    ("9.10  Sensitivity analyses",
     "(a) Unadjusted ALST GWAS (no BMI covariate); (b) MR-Egger / weighted median / "
     "Cochran's Q for multi-SNP proteins; (c) In-house BMI-adjusted pQTL vs ST10 "
     "unadjusted comparison for 7 pre-specified proteins."),
    ("9.11  Causalome integration and pharmacologic mapping",
     "Cross-reference the 56 semaglutide-aggravated proteins against the Causalome "
     "DuckDB (curated MR evidence linking proteins to clinical outcomes across published "
     "studies). Query: for each aggravated gene, retrieve all significant MR associations "
     "(exposure or outcome) with effect sizes, P-values, and source studies. Summarise "
     "causal breadth per protein (number of distinct traits with MR support). DrugBank "
     "cross-reference for approved/investigational agents targeting aggravated proteins."),
    ("9.12  Software and reproducibility",
     "R 4.4.2, REGENIE, TwoSampleMR, data.table, PLINK 1.9. Code and summary "
     "statistics availability statement."),
]

for title, content in methods_items:
    add_heading(title, level=2)
    doc.add_paragraph(content)

# ═══════════════════════════════════════════════════════════════════════════
#  10. ABSTRACT DRAFT
# ═══════════════════════════════════════════════════════════════════════════
doc.add_page_break()
add_heading("10  Draft Abstract", level=1)

doc.add_paragraph(
    "GLP-1 receptor agonists produce clinically significant weight loss, but up to "
    "one-third of the lost mass may be lean tissue — a liability for sarcopenia and "
    "long-term metabolic health. Which circulating proteins causally influence lean mass, "
    "and which are worsened by semaglutide? We performed a proteome-wide association study "
    "of appendicular lean soft tissue (ALST, adjusted for BMI) across 2,923 Olink proteins "
    "in up to 38,700 UK Biobank participants, identifying 1,511 Bonferroni-significant "
    "associations. To establish causality, we conducted cis-pQTL Mendelian randomization "
    "using instruments from two independent platforms: UKB Pharma Proteomics Project "
    "(1,149 proteins) and deCODE Genetics (1,001 proteins), with a BMI-adjusted ALST GWAS "
    "in 412,000 held-out UKB participants as the outcome. Twenty-five proteins were "
    "triple-concordant across observational and both MR platforms. Integration with "
    "semaglutide trial proteomics (STEP 1/2) revealed 56 proteins for which semaglutide "
    "moves the circulating proteome in a direction harmful to lean mass — either raising "
    "proteins causally linked to lower ALST (38 proteins) or lowering proteins linked to "
    "higher ALST (18 proteins). Seven proteins (PROC, ITIH3, HYAL1, OMG, ARSB, TF, ENSA) "
    "survived quad-concordant triangulation across all four evidence modalities. "
    "Cross-referencing these proteins against the Causalome database of published MR "
    "evidence revealed that many aggravated proteins have established causal roles across "
    "cardiovascular, renal, and metabolic outcomes, identifying shared causal nodes with "
    "implications beyond lean mass. Pharmacologic cross-referencing identified existing "
    "agents targeting aggravated proteins, nominating candidates for combination therapy "
    "to preserve lean mass during GLP-1RA treatment."
)

# ═══════════════════════════════════════════════════════════════════════════
#  11. WRITING PLAN AND TIMELINE
# ═══════════════════════════════════════════════════════════════════════════
add_heading("11  Writing Plan and Timeline", level=1)

add_table(
    ["Phase", "Deliverable", "Status"],
    [
        ["Data complete", "PWAS, ST10 MR, deCODE MR, master evidence table, "
         "semaglutide-aggravated table", "Done"],
        ["Phase 1: Figures", "Main Figs 1–6, ED Figs 1–6", "To do"],
        ["Phase 2: Results + Methods", "Full draft text with all numbers embedded", "To do"],
        ["Phase 3: Abstract + Intro + Discussion", "Complete manuscript draft", "To do"],
        ["Phase 4: Supplementary", "Tables S1–S13, Supplementary Note if needed", "To do"],
        ["Phase 5: Internal review", "Co-author circulation, Patel lab review", "To do"],
        ["Phase 6: Submission", "Cover letter, STAR Methods or reporting checklist, "
         "data/code availability", "To do"],
    ],
)

# ═══════════════════════════════════════════════════════════════════════════
#  12. TITLE OPTIONS
# ═══════════════════════════════════════════════════════════════════════════
add_heading("12  Working Title Options", level=1)

titles = [
    "Proteogenomic triangulation identifies circulating proteins causally linked to lean mass that are aggravated by semaglutide",
    "Semaglutide worsens the causal protein architecture of lean mass: a multi-platform Mendelian randomization and trial triangulation study",
    "Circulating proteins causally linked to appendicular lean mass and adversely affected by GLP-1 receptor agonist therapy",
    "Four-modality proteogenomic evidence reveals lean-mass vulnerability proteins during semaglutide treatment",
]
for i, t in enumerate(titles, 1):
    p = doc.add_paragraph()
    bold_run(p, f"Option {i}: ")
    p.add_run(t)

# ═══════════════════════════════════════════════════════════════════════════
#  13. RELATIONSHIP TO PARENT MANUSCRIPT
# ═══════════════════════════════════════════════════════════════════════════
add_heading("13  Relationship to the MAP-D Parent Manuscript", level=1)

doc.add_paragraph(
    "The parent manuscript (MAP-D, targeting Lancet Diabetes & Endocrinology) establishes "
    "the causal proteogenomic architecture of metabolic disease progression — BMI, HbA1c, "
    "and TG/HDL ratio. This ALST manuscript is a companion/standalone paper that applies "
    "the same triangulation philosophy to a distinct outcome (body composition rather than "
    "metabolic traits) and asks a distinct question (which causal proteins does semaglutide "
    "aggravate, rather than which does it reverse). Key differences:"
)

add_table(
    ["Dimension", "MAP-D parent", "ALST lean-mass paper (this plan)"],
    [
        ["Outcome", "BMI, HbA1c, TG/HDL ratio", "ALST (lean mass | BMI)"],
        ["Causal question", "Forward vs reverse causation for metabolic hallmarks",
         "Which causal lean-mass proteins are aggravated by semaglutide?"],
        ["MR design", "Split-sample within UKB (349 proteins)",
         "Two-platform external: UKB-PPP ST10 + deCODE (>1,000 proteins)"],
        ["PWAS scale", "405 validated proteins", "2,923 full Olink panel"],
        ["Trial integration", "STEP 1/2 triangulation (reverse concordance)",
         "STEP 1/2 aggravation classification (harmful direction)"],
        ["Translational hook", "Therapeutic intransigence / residual risk",
         "Adjunctive targets to preserve lean mass during GLP-1RA therapy"],
    ],
)

# ═══════════════════════════════════════════════════════════════════════════
#  SAVE
# ═══════════════════════════════════════════════════════════════════════════
outpath = os.path.join(
    os.environ.get("ALST_REPO", "."),
    "ALST_Manuscript_Plan.docx"
)
doc.save(outpath)
print(f"Saved to {outpath}")
