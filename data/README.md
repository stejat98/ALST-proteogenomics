# Input data

Nothing in this directory except `reference/` is tracked by git: the UK Biobank
inputs are controlled-access and the third-party summary statistics are large
public downloads. Point `config/config.local.sh` at your own copies (see
`config/config.example.sh`) and the pipeline will pick them up.

## Tracked in this repository

| File | Description |
|---|---|
| `reference/coding143.tsv` | UK Biobank data-coding 143: Olink assay index to `GENE;description`. The `protein_x.N` identifiers used throughout the pipeline are these coding values, so this file is what maps results back to gene symbols. |
| `reference/gencode_v44_hg38_protein_coding_genes.tsv` | GENCODE v44 GRCh38 protein-coding gene coordinates. Defines the ±1 Mb cis window for deCODE instrument selection. |

## Controlled access: UK Biobank

Individual-level UK Biobank data cannot be redistributed. Apply through the
[Access Management System](https://www.ukbiobank.ac.uk/enable-your-research/apply-for-access).
The original analysis used application 22881 genotypes and the `ukb34521`
phenotype release. Four inputs are required:

| Config variable | Content |
|---|---|
| `ALST_UKB_MAIN_FST` | Main phenotype table including DEXA field 23129, from which ALST is derived. |
| `ALST_PEWAS_DATA_RDS` | Analysis-ready table: one row per participant, Olink NPX columns `protein_x.1` … `protein_x.2923`, plus age, sex, assessment centre, PC1–PC40, household income, BMI and glycaemic status. |
| `ALST_OLINK_EIDS` | Participant IDs with Olink measurements. This single file defines the split-sample design — the PWAS and pQTL GWAS run inside this set, the ALST GWAS runs in its complement. |
| `ALST_UKB_GWAS_DIR`, `ALST_UKB_GENO_DIR` | Imputed (PLINK BED, per chromosome) and directly genotyped calls. |

## Public downloads

### FinnGen R10 (approximately 2.4 GB)

```bash
bash data/download_finngen_endpoints.sh
```

Fetches falls, osteoporosis and femur fracture summary statistics into
`finngen_r10/`. No registration required.

### deCODE pQTLs (`ALST_DECODE_DIR`)

SomaScan pQTL summary statistics from
[Ferkingstad et al. *Nat Genet* 2021](https://www.decode.com/summarydata/), one
gzipped file per aptamer, GRCh38. These supply the tier-3 (true two-sample)
instruments. The full release is several terabytes; only the aptamers for
proteins tested in the PWAS are read.

### UKB-PPP cis-pQTLs (`ALST_ST10_XLSX`)

Supplementary Table 10 of
[Sun et al. *Nature* 2023](https://www.nature.com/articles/s41586-023-06592-6),
file `41586_2023_6592_MOESM3_ESM.xlsx`. Supplies the tier-2 instruments. Place
it in `data/external/`.

### STEP 1 / STEP 2 trial proteomics (`ALST_STEP1_CSV`, `ALST_STEP2_CSV`)

Per-protein semaglutide-versus-placebo log2 fold changes, standard errors and
P-values, keyed by Olink assay code. Obtained from the published trial
proteomics; not redistributable here.

### DrugBank (`ALST_DRUGBANK_XML`)

Full database XML release, which requires a free academic licence from
[go.drugbank.com](https://go.drugbank.com/releases/latest).

### OpenGWAS API

LD clumping (tier-1 MR), the grip-strength MR and the PheWAS safety scan query
[OpenGWAS](https://api.opengwas.io/) directly. Register for a token and export
it as `OPENGWAS_JWT`; nothing is stored locally.

### MAP-D bidirectional MR tables (`ALST_MR_TABLE_DIR`)

Only the quadrant figures (`figures/scripts/fig_alst_quadrant_stacked*.R`) need
these. They are produced by the companion
[MAP-D](https://github.com/stejat98/MAP-D) pipeline, which shares the BMI and
HbA1c analyses. Every other figure is self-contained.
