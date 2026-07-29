# Pipeline

Stages run in order; each one consumes the outputs of the ones before it. All
commands are issued from the repository root. `sbatch` targets are SLURM jobs
whose resource requests are declared in the script headers; the `Rscript`
targets finish in minutes on a login node.

Only stages 1–3 need UK Biobank individual-level data. If you have the
`results/` directory shipped with this repository, stages 5–9 can be re-run
as-is, which is the quickest way to check the published numbers and figures.

## Stage 1 — Phenotype construction and split sample

```bash
Rscript gwas_regenie/scripts/preflight_checks.R      # verify inputs and zero overlap
sbatch  gwas_regenie/scripts/run_generate_inputs.sh  # or: Rscript .../generate_inputs.R
```

Derives ALST from DEXA field 23129 as
`ALST = 0.958 × f.23129 − 0.166 × sex − 0.308`, assembles the covariate matrix
(age, sex, assessment centre, PC1–PC40, household income, BMI, glycaemic
status), and partitions participants into the Olink proteomics subsample
(N ≈ 47,000) and its complement, the held-out subsample (N ≈ 412,000).

`preflight_checks.R` asserts that the two subsamples do not intersect. Every
later stage depends on that guarantee, so do not skip it.

Writes REGENIE phenotype and covariate files to `$ALST_REGENIE_INPUTS`.
`generate_inputs_memory_efficient.R` is a chunked substitute for hosts with
less RAM.

## Stage 2 — Genome-wide association analysis (REGENIE)

First build the chromosome 22 SNP list used by the step 1 null model. REGENIE
fails on low-variance variants, so step 1 is restricted to variants with minor
allele count ≥ 100:

```bash
bash gwas_regenie/scripts/prefilter_snps.sh   # -> $ALST_FILTERED_SNPS_DIR
```

This needs to run only once; set `ALST_FILTERED_SNPS_DIR` to reuse an existing
copy. The lists are derived and large, so they are not tracked in git.

```bash
sbatch gwas_regenie/scripts/submit_regenie_alst_full_bmiadj.sh    # primary outcome GWAS
sbatch gwas_regenie/scripts/submit_regenie_alst_full_noBMIadj.sh  # collider-bias sensitivity

Rscript gwas_regenie/scripts/generate_regenie_inputs_prespec7_protein_bmi.R
sbatch  gwas_regenie/scripts/run_regenie_array.sh                 # 7 pre-specified pQTL GWAS
```

ALST GWAS runs in the held-out subsample; the pQTL GWAS for ACAN, FGF21, GDF15,
GHR, IGFBP2, IGFBP3 and LEP run in the proteomics subsample. Both use the same
BMI-adjusted covariate model, which is what makes the tier-1 MR estimand
internally consistent.

Step 1 fits the ridge null model on chromosome 22 directly genotyped calls;
step 2 tests chromosomes 1–22 on imputed genotypes with MAC < 5 excluded.
Genome build is GRCh37/hg19 (UK Biobank imputation v3).

Expect several days per genome-wide phenotype. Both submit scripts support
resuming without discarding completed work:

```bash
sbatch --export=ALL,REGENIE_RESUME_ALST_BMIADJ=1 \
       gwas_regenie/scripts/submit_regenie_alst_full_bmiadj.sh
```

Results land under `$ALST_REGENIE_SCRATCH/<phenotype>/full/step2/`, one file per
chromosome. `combine_regenie_results.sh` concatenates and sorts them;
`step1_concatenate_hallmarks.sh` through `step3_filter_p0.1.sh` and
`convert_to_fuma_format.py` prepare FUMA uploads, and
`regenie_to_ldsc_munge_input.py` prepares LDSC input. None of these are
required by the MR stages, which read the per-chromosome step-2 files directly.

## Stage 3 — Proteome-wide association study

```bash
sbatch pwas/scripts/submit_pwas_alst_all_proteins.sh
```

Fits `ALST ~ scale(protein) + covariates` for each of 2,923 Olink analytes in
the proteomics subsample. Significance is Bonferroni (P < 1.71 × 10⁻⁵) and
Benjamini–Hochberg FDR.

Output: `results/ALST_PWAS_all_proteins_adj_BMI_GlycStatus.csv` — required by
every MR and figure stage that follows.

```bash
Rscript pwas/scripts/pwas_mstn_bmi_sensitivity.R   # MSTN with and without BMI adjustment
```

`pwas/scripts/pwas_linear_alst_adj_bmi*.R` are the earlier single-protein and
all-protein variants, retained because the volcano and quadrant figures read
their output format.

## Stage 4 — Mendelian randomization

Requires `OPENGWAS_JWT` for any stage that clumps or fetches outcome GWAS.

### Tier 1 — in-house BMI-adjusted cis-pQTLs (7 proteins)

```bash
sbatch mr/scripts/submit_mr_forward_cis.sh             # protein -> ALST
sbatch mr/scripts/submit_mr_forward_cis_LEP_rescue.sh  # LEP palindromic-SNP rescue
sbatch mr/scripts/submit_mr_reverse_alst_array.sh      # ALST -> protein, array 1-7
```

Zero sample overlap by construction: instruments come from the proteomics
subsample, the outcome from the held-out subsample. The LEP rescue re-runs the
sole instrument rs10487505 under `harmonise_data(action = 1)`, pre-specified
because that SNP is palindromic with intermediate allele frequency and both
datasets derive from the same UK Biobank imputation.

Outputs under `results/mr_protein_to_alst/`.

`mr/scripts/mr_pqtl_to_alst_bmiadj.R` only prints usage; it is a dispatcher
kept for provenance.

### Tier 2 — UKB-PPP published cis-pQTLs (about 1,202 proteins)

```bash
sbatch mr/scripts/submit_mr_st10_cis_to_alst.sh
```

Reads Supplementary Table 10 of Sun et al. and tests every PWAS
Bonferroni-significant protein with at least one cis instrument. Set
`MR_RESTRICT_BONF=0` to test all proteins instead.

Outputs under `results/mr_st10_cis_to_alst/`.

### Tier 3 — deCODE external cis-pQTLs (about 1,001 proteins)

```bash
sbatch  mr/scripts/submit_mr_decode_cis_to_alst.sh   # SLURM array, 20 chunks
Rscript mr/scripts/merge_decode_mr_chunks.R          # merge and re-apply FDR
```

A true two-sample design: Icelandic SomaScan exposures against UK Biobank Olink
outcomes. Instruments are pruned by distance (500 kb) rather than by the
OpenGWAS API, and exposure/outcome are matched on rsID because the two builds
differ (GRCh38 versus GRCh37).

Multiple-testing correction is applied **after** merging, so run the merge step
before reading any P-values. Outputs under `results/mr_decode_cis_to_alst/`;
`master_evidence_table.R` reads the per-chunk primary files directly.

### Reverse MR for the candidate targets

```bash
sbatch  mr/scripts/submit_mr_reverse_alst_to_mstn.sh
Rscript mr/scripts/mr_reverse_alst_to_targets_decode.R
```

## Stage 5 — Evidence integration

```bash
Rscript evidence/scripts/master_evidence_table.R
Rscript evidence/scripts/derive_concordant_tables.R
```

Joins the five evidence streams — PWAS, tier-2 MR, tier-3 MR, STEP 1 and
STEP 2 semaglutide trial protein changes — on gene symbol and computes the
direction and significance flags that define concordance
(`docs/METHODS_NATURE_MED_DRAFT.md`).

| Output | Contents |
|---|---|
| `results/ALST_master_evidence_table.csv` | All 2,923 proteins, 50 columns, all flags |
| `results/ALST_master_evidence_table_quad_concordant.csv` | Quadruple concordant |
| `results/ALST_master_evidence_table_triple_concordant.csv` | Triple concordant, all three streams significant (25 proteins) |
| `results/SuppTable_sema_aggravated_lean_mass_proteins.csv` | Semaglutide-aggravated lean-mass proteins (56 proteins) |

The last two are filtered views produced by `derive_concordant_tables.R`, and
stage 6 depends on them.

## Stage 6 — Clinical endpoint and downstream trait MR

```bash
sbatch  mr/scripts/submit_mr_clinical_endpoints.sh   # hip fracture, falls, osteoporosis, T2D
sbatch  mr/scripts/submit_mr_decode_grip.sh          # grip strength
sbatch  mr/scripts/submit_mr_decode_falls.sh         # FinnGen R10 falls and fracture
Rscript mr/scripts/mr_decode_grip_activin.R          # incumbent MSTN / activin comparison
```

Carries the concordant proteins forward to clinical outcomes. The clinical
endpoint and grip-strength scripts pull outcomes from OpenGWAS (`finn-b-*`,
`ukb-b-10215`, `ukb-a-374`); the falls and fracture script reads the local
FinnGen R10 files, so run `bash data/download_finngen_endpoints.sh` first.

## Stage 7 — PheWAS safety scan

```bash
Rscript phewas/scripts/phewas_safety_scan_v2.R
Rscript phewas/scripts/forest_plot_safety_benefits.R
Rscript phewas/scripts/coloc_itih3_scz.R          # 3p21 shared-variant versus LD
Rscript phewas/scripts/write_safety_profile_docx.R
```

Two-sample MR of ITIH3 and HYAL1 instruments against the OpenGWAS phenome, with
UKB-PPP instruments withheld from UK Biobank outcomes to avoid sample overlap.
The colocalization step distinguishes a shared causal variant (H4) from linkage
disequilibrium (H3) at the ITIH3–schizophrenia signal.

Outputs under `results/phewas/`.

## Stage 8 — DrugBank target screening

```bash
python3 drugbank/scripts/parse_drugbank_xml_to_tsv.py
```

Flattens the DrugBank XML release into gene–drug–action rows, which are then
queried for PROC and ITIH3 across targets, enzymes, carriers and transporters.
Requires a DrugBank academic licence (see `data/README.md`).

## Stage 9 — Figures and manuscript

```bash
Rscript figures/scripts/generate_figures_nm.R         # Figures 1-5 and FigS heatmap
Rscript figures/scripts/generate_phewas_figures_nm.R  # Extended Data Figures 1-4
Rscript figures/scripts/fig_targets_vs_incumbents.R
Rscript figures/scripts/fig_protein_correlation_heatmap.R
```

Writes vector PDF plus 400 dpi PNG to `figures/output/`. `nm_theme.R` holds the
shared ggplot2 theme and is sourced by the others.

`figures/scripts/fig_alst_quadrant_stacked*.R` and `fig_alst_pwas_volcano_NM.R`
additionally read the bidirectional BMI and HbA1c MR tables from
`$ALST_MR_TABLE_DIR`, produced by the companion
[MAP-D](https://github.com/stejat98/MAP-D) pipeline. Every other figure is
self-contained.

Figure 5 (MoTrPAC rat endurance training) uses values transcribed into
`generate_figures_nm.R` from the published MoTrPAC pass1b-06 release, so it
needs no external download.

```bash
python3 manuscript/generate_alst_docx.py    # docs/ARTICLE markdown -> .docx
```
