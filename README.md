# SNP-Array Genetic Quality Control Pipeline

## 1. Project Overview

This repository contains a reproducible quality control (QC) workflow for SNP-array genotype data from the 1000 Genomes Project.

The objective is to assess genotype data quality, identify potentially problematic samples and variants, and prepare a reliable dataset for downstream genetic analyses.

The pipeline is organized into independent QC stages, with separate Bash scripts for genotype processing using PLINK 1.9 and Python scripts for statistical analysis, visualization, and reporting.

The QC procedures performed so far include:

1. Sample matching between genotype data and sample metadata.
2. Genotype and sample missingness assessment and filtering.
3. Genetic sex consistency assessment.
4. Heterozygosity assessment and population-stratified analysis.

The workflow is ongoing, and additional QC procedures will be incorporated as the project progresses.

---

## 2. Project Directory Structure

The project follows a modular directory organization that separates raw input data, metadata, executable scripts and generated results.

```text
genetic-qc/
│
├── snp_array/
│   │
│   ├── data/
│   │   ├── 1kg_omni_auto.bed
│   │   ├── 1kg_omni_auto.bim
│   │   ├── 1kg_omni_auto.fam
│   │   └── ... (other original genotype files)
│   │
│   ├── metadata/
│   │   └── metadata.psam
│   │
│   ├── scripts/
│   │   ├── 00_sample_matching.sh
│   │   │
│   │   ├── 01_missingness/
│   │   │   ├── 01_assessment/
│   │   │   ├── 02_analysis/
│   │   │   ├── 03_filtering/
│   │   │   ├── re_assessment/
│   │   │   └── re_analysis/
│   │   │
│   │   ├── 02_sex_check/
│   │   │   ├── 01_assessment/
│   │   │   ├── 02_analysis/
│   │   │   └── 03_filtering/
│   │   │
│   │   └── 03_heterozygosity/
│   │       ├── 01_assessment/
│   │       ├── 02_analysis/
│   │       ├── 03_filtering/
│   │       └── post_analysis/
│   │
│   ├── results/
│   │   ├── 00_sample_matching/
│   │   │
│   │   ├── 01_missingness/
│   │   │   ├── 01_assessment/
│   │   │   ├── 02_analysis/
│   │   │   └── 03_filtering/
│   │   │
│   │   ├── 02_sex_check/
│   │   │   ├── 01_assessment/
│   │   │   ├── 02_analysis/
│   │   │   └── 03_filtering/
│   │   │
│   │   └── 03_heterozygosity/
│   │       ├── 01_assessment/
│   │       ├── 02_analysis/
│   │       ├── 03_filtering/
│   │       └── post_analysis/
│   │
│   └── ...
│
└── README.md
```

### Directory Organization

| Directory | Purpose |
|---|---|
| `data/` | Original genotype datasets in PLINK binary format (`.bed`, `.bim`, `.fam`). |
| `metadata/` | Sample metadata, including population and sex information. |
| `scripts/` | Bash and Python scripts organized according to QC stages. |
| `results/` | Outputs generated during the QC procedures. |


### QC Stage Subdirectories

Each QC stage is organized into three main directories:

- **`01_assessment/`**: Initial QC assessment using PLINK and generation of intermediate QC files.
- **`02_analysis/`**: Statistical analysis, visualization, summary statistics, and interpretation using Python.
- **`03_filtering/`**: Application of filtering criteria and generation of filtered genotype datasets.

Additional directories are maintained where required:

- **`re_assessment/` and `re_analysis/`**: Additional missingness assessment and analysis after filtering.
- **`post_analysis/`**: Additional heterozygosity-related analysis.
- **`00_sample_matching`**: A standalone preliminary stage, separated from the subsequent QC stages.

---

## 3. Input Data

### Genotype Data

The original genotype files are stored directly inside:

```text
snp_array/data/
```

The dataset is provided in PLINK binary format:

- `.bed`: Binary genotype data.
- `.bim`: Variant information, including chromosome, SNP identifier, genetic position, base-pair position, and alleles.
- `.fam`: Sample information, including family ID, individual ID, parental IDs, sex, and phenotype.

The original genotype files are retained separately from the intermediate and filtered datasets generated during QC.

### Sample Metadata

The sample metadata file is stored at:

```text
snp_array/metadata/metadata.psam
```

It contains sample identifiers and associated population information.

The metadata is used to match genotype samples and assign ancestry super-population labels:

| Code | Super-population |
|---|---|
| AFR | African |
| AMR | Admixed American |
| EAS | East Asian |
| EUR | European |
| SAS | South Asian |

---

## 4. Quality Control Workflow

### 4.1. Sample Matching

**Script:** `scripts/00_sample_matching.sh`

**Output:** `results/00_sample_matching/`

The first stage establishes correspondence between genotype samples and the sample metadata.

Procedures:

1. Extract individual identifiers from `metadata.psam`.
2. Match metadata identifiers against genotype sample identifiers.
3. Retain genotype samples with corresponding metadata records.
4. Generate a matched genotype dataset in PLINK binary format.

The matching process ensures that subsequent population-stratified analyses use samples with available metadata.

**Initial dataset:** 2,318 individuals.

**Successfully matched individuals:** 2,145.

---

### 4.2. Genotype Missingness Assessment

**Scripts:** `scripts/01_missingness/`

**Results:** `results/01_missingness/`

This stage evaluates missing genotype calls at both the individual and variant levels.

Missingness assessment is performed separately for autosomal chromosomes and sex chromosomes where applicable.

#### A. Initial Assessment

Using PLINK, the following metrics are generated:

- Individual-level missingness (`.imiss`).
- Variant-level missingness (`.lmiss`).

These metrics quantify the proportion of missing genotype calls for each sample and SNP, respectively.

#### B. Statistical Analysis

Python is used to analyze the generated missingness statistics.

The analysis includes:

- Descriptive statistics.
- Distribution analysis.
- Histograms and visualizations.
- Identification of samples and variants with elevated missingness.

#### C. Filtering

Filtering criteria are applied to remove samples and variants exceeding the selected missingness thresholds.

The filtered autosomal dataset is subsequently used for downstream QC procedures.

#### D. Re-assessment and Re-analysis

Following filtering, missingness is assessed again to evaluate the resulting dataset.

Additional scripts are maintained in:

- `re_assessment/`
- `re_analysis/`

These procedures verify the missingness characteristics after the filtering stage.

---

### 4.3. Genetic Sex Consistency Check

**Scripts:** `scripts/02_sex_check/`

**Results:** `results/02_sex_check/`

This stage evaluates consistency between reported sample sex and genetically inferred sex.

The assessment uses sex-chromosome genotype information, particularly:

- X-chromosome heterozygosity.
- Y-chromosome genotype information and missingness.

PLINK is used to estimate genetic sex and generate sex-check results.

The analysis compares genetically inferred sex against reported sex in the sample metadata.

The purpose is to identify:

- Potential discrepancies between reported and inferred sex.
- Samples with unusual X-chromosome heterozygosity.
- Samples with unexpected Y-chromosome genotype patterns.

Potential discrepancies are flagged for further investigation rather than automatically treated as incorrect samples.

---

### 4.4. Heterozygosity Assessment

**Scripts:** `scripts/03_heterozygosity/`

**Results:** `results/03_heterozygosity/`

This stage evaluates individual-level heterozygosity to identify samples with unusually high or low heterozygosity, which may indicate potential genotyping problems or unusual biological characteristics.

#### A. Linkage Disequilibrium (LD) Pruning

Before estimating heterozygosity, LD pruning is performed using PLINK:

```bash
--indep-pairwise 50 5 0.2
```

Parameters:

| Parameter | Meaning |
|---|---|
| `50` | Sliding window size of 50 SNPs |
| `5` | Window shift of 5 SNPs |
| `0.2` | Maximum pairwise linkage disequilibrium threshold (r²) |

The resulting `.prune.in` file contains the retained approximately independent SNPs.

Heterozygosity is estimated using the LD-pruned SNP subset. PLINK loads the original filtered genotype dataset and uses the `.prune.in` file to extract only the retained approximately independent SNPs before calculating heterozygosity.

This avoids excessive influence from correlated variants during the assessment.

#### B. Heterozygosity Estimation

PLINK's `--het` command generates the following metrics:

| Metric | Description |
|---|---|
| `O(HOM)` | Observed number of homozygous genotypes |
| `E(HOM)` | Expected number of homozygous genotypes |
| `N(NM)` | Number of non-missing genotypes |
| `F` | Estimated inbreeding coefficient |

Observed heterozygosity is additionally calculated in Python:

\[
HET = \frac{N(NM)-O(HOM)}{N(NM)}
\]

#### C. Population-Stratified Analysis

The heterozygosity results are merged with the sample metadata using individual identifiers.

The analysis is performed separately for each ancestry super-population:

- AFR
- AMR
- EAS
- EUR
- SAS

The purpose of population stratification is to account for differences in genetic diversity and allele-frequency distributions between ancestry groups.

The statistical analysis includes:

- Mean and standard deviation.
- Minimum and maximum.
- Median.
- 1st, 5th, 25th, 75th, 95th, and 99th percentiles.
- Population-specific HET and F distributions.
- Histograms and distribution visualizations.

Potentially extreme individuals are investigated using their positions relative to the corresponding population distributions.

#### D. Post-analysis

Additional analyses are maintained under:

```text
scripts/03_heterozygosity/post_analysis/
```

This stage supports further examination of potentially unusual samples and interpretation of heterozygosity results.

Potential outliers are flagged for investigation and are not automatically excluded based on heterozygosity alone.

---

## 5. Tools and Technologies

| Tool | Application |
|---|---|
| PLINK 1.9 | Genotype processing, missingness assessment, filtering, LD pruning, and heterozygosity estimation |
| Bash | Pipeline execution and automation |
| Python | Statistical analysis and data processing |
| Pandas | Data manipulation and summary statistics |
| NumPy | Numerical calculations |
| Matplotlib | Data visualization |
| Seaborn | Statistical plots and distributions |

---

## 6. Current QC Status

| QC Stage | Main objective | Status |
|---|---|---|
| Sample matching | Match genotype samples with metadata | Performed |
| Missingness | Assess and filter samples and variants | Performed, including additional reassessment |
| Sex consistency | Compare reported and genetically inferred sex | Assessment and analysis performed |
| Heterozygosity | Estimate HET and F and investigate population-specific distributions | Assessment and analysis performed |
| Final QC integration | Combine QC evidence and establish the final sample set | Ongoing |

---

## 7. Important Considerations

- Original genotype files are preserved in `snp_array/data/`.
- Intermediate and filtered datasets are stored separately in the results hierarchy.
- Sample metadata is maintained independently under `snp_array/metadata/`.
- Population-specific analysis is used where appropriate to avoid interpreting natural ancestry-related differences as technical outliers.
- Statistical outliers are treated as candidates for investigation, not automatic exclusions.
- Filtering decisions should consider multiple QC indicators together rather than relying on a single metric.
- The workflow is modular, allowing individual QC stages to be executed and evaluated independently.

