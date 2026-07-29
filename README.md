# Proteogenomics of appendicular lean soft tissue (ALST)

Analysis code for a triangulated study of circulating plasma proteins and lean
body mass in the UK Biobank, combining a proteome-wide association study, a
three-tier Mendelian randomization framework, and semaglutide trial proteomics
to identify proteins that may mediate lean mass loss during GLP-1 receptor
agonist treatment.

The design turns on one idea: because the UK Biobank proteomics subsample and
its complement are disjoint, protein instruments and the lean-mass outcome can
be drawn from the same cohort with **zero sample overlap**, and both can be
adjusted for BMI so that the causal estimand is lean mass independent of overall
adiposity.

| | |
|---|---|
| Exposure | 2,923 Olink Explore plasma proteins (UKB-PPP), N ≈ 47,000 |
| Outcome | ALST from DEXA field 23129, held-out subsample, N ≈ 412,000 |
| MR tiers | in-house BMI-adjusted pQTLs (7 proteins) · UKB-PPP cis-pQTLs (≈1,202) · deCODE cis-pQTLs (≈1,001) |
| Integration | PWAS + both MR tiers + STEP 1 and STEP 2 semaglutide trial proteomics |

## Getting started

```bash
git clone <this repository> && cd <this repository>

cp config/config.example.sh config/config.local.sh
$EDITOR config/config.local.sh      # point at your UK Biobank and download paths
source config/config.local.sh
```

Every script resolves its paths through `config/config.R` (R) or
`config/config.sh` (shell), both driven by the environment variables documented
in `config/config.example.sh`. **Run all commands from the repository root**, or
export `ALST_REPO=/path/to/repo`.

Check that the configuration resolves:

```bash
Rscript -e 'source("config/config.R"); cat(RESULTS_DIR, "\n", CODING143, "\n")'
```

Then follow **[docs/PIPELINE.md](docs/PIPELINE.md)**, which lists every stage in
dependency order with the exact command to run it.

### Reproducing the published numbers without UK Biobank access

`results/` and `figures/output/` ship with this repository, so the evidence
integration, downstream MR, and all figures can be re-run from the committed
summary statistics:

```bash
Rscript evidence/scripts/master_evidence_table.R        # needs ALST_STEP1_CSV/STEP2_CSV
Rscript evidence/scripts/derive_concordant_tables.R
Rscript figures/scripts/generate_figures_nm.R
```

Stages 1–3 (phenotype construction, GWAS, PWAS) require approved UK Biobank
access.

## Layout

```
config/          Path and parameter configuration; edit config.local.sh only
data/            External data: download helpers and small tracked references
docs/            Methods, figure captions, and the stage-by-stage pipeline
gwas_regenie/    Stage 1-2: phenotype, split sample, REGENIE GWAS
pwas/            Stage 3: proteome-wide association study
mr/              Stage 4 and 6: three-tier, reverse, and clinical-endpoint MR
evidence/        Stage 5: master evidence table and concordance filtering
phewas/          Stage 7: PheWAS-MR safety scan and colocalization
drugbank/        Stage 8: pharmacologic target screening
figures/         Stage 9: figure scripts and their PDF/PNG output
manuscript/      Manuscript assembly from the markdown drafts
results/         Committed summary-level outputs (no individual-level data)
```

## Requirements

**R 4.4.2** with `TwoSampleMR`, `ieugwasr`, `coloc`, `data.table`, `dplyr`,
`broom`, `readxl`, `ggplot2`, `ggrepel`, `patchwork`, `scales`, `RColorBrewer`,
`reshape2`, `officer`.

**Python 3.9+** with `pandas` and `python-docx`.

**REGENIE 4.1.2** and **PLINK 1.9b7.7** on `PATH`, or set `REGENIE_BIN` and
`PLINK_BIN`. A conda environment providing REGENIE can be given as
`ALST_CONDA_ENV`.

**OpenGWAS token.** LD clumping, the grip-strength MR and the PheWAS safety scan
query the API. Register at [api.opengwas.io](https://api.opengwas.io/) and
export `OPENGWAS_JWT`.

**A SLURM cluster.** The GWAS stages request multi-day jobs and roughly 1 TB of
scratch. Resource requests are declared in each `submit_*.sh` header; job logs
go to `logs/`.

## Data availability

UK Biobank individual-level data are controlled access and are not in this
repository — apply through the
[Access Management System](https://www.ukbiobank.ac.uk/enable-your-research/apply-for-access).
`data/README.md` lists every external input, what it contains, and where to get
it, including the public FinnGen, deCODE, and UKB-PPP summary statistics.

Nothing tracked here is individual level. `.gitignore` blocks the serialized and
genotype formats (`*.RDS`, `*.fst`, `*.bed`) that could carry participant data.

> **Outstanding before publication.** The ALST GWAS summary statistics are too
> large to commit, and the working copies under `$ALST_REGENIE_SCRATCH` were
> purged by the cluster's scratch policy. They need to be regenerated and
> deposited (for example in the GWAS Catalog or Zenodo), with the DOI recorded
> here and in the manuscript's data-availability statement.
>
> Regenerating them does not require repeating stage 1: the exact `pheno.txt`
> (412,246 participants) and BMI-adjusted `covar.txt` from the original run are
> still on disk under `$ALST_REGENIE_INPUTS/full/hallmarks_heldout/ALST/`, and
> REGENIE 4.1.2 — the version used originally — is still installed. Re-running
> stage 2 alone therefore reproduces the published summary statistics, at an
> analysed N of 344,792 after complete-case filtering on the covariates.

## Methods

`docs/METHODS_NATURE_MED_DRAFT.md` is the manuscript methods section and the
authoritative description of the phenotype definition, covariate sets,
instrument selection, and the concordance definitions used to build the master
evidence table. `docs/METHODS_GWAS_ALST.md` documents the REGENIE configuration
in more detail, and `docs/FIGURE_TABLE_CAPTIONS.md` maps every display item to
the script that produces it.
