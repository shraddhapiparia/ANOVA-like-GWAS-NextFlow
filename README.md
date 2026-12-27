# Endophenotype-Aware GWAS via Categorical ANCOVA

A scalable Nextflow DSL2 and R pipeline for asthma endophenotype-aware GWAS. Rather than comparing one subtype against all others, categorical ANCOVA tests allele-dosage differences across five PCA-derived clinical groups while adjusting for age, sex and ancestry. Supports local and SLURM execution.

## Published findings

### Clinical endophenotypes

PCA of standardized baseline clinical features defined five ordered endophenotypes (Q1–Q5) across three pediatric asthma cohorts: CAMP (n = 1,041), PACT (n = 230) and GACRS (n = 1,165).

- Atopy, lung function and demographics accounted for 67%, 49% and 60% of category-normalized PC1 loading contributions, respectively.
- Higher-order quintiles were associated with greater atopic burden and lower baseline lung function.
- Longitudinal lung function trends differed by inhaled corticosteroid treatment in CAMP and PACT.

![Clinical feature contributions to the first principal component](docs/figures/pca_feature_contributions.png)

*Clinical feature contributions to PC1 across cohorts. Reproduced from [Piparia et al., Respiratory Research (2025), Figure 1](https://doi.org/10.1186/s12931-025-03426-z), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).*

### Endophenotype-aware GWAS

The published GWAS analyzed **3,384,590 shared SNPs** after QC in CAMP (n = 792) and GACRS (n = 1,030). In CAMP, 244 SNPs met the genome-wide significance threshold (p ≤ 5 × 10⁻⁸). Six LD-independent loci showed nominal replication in GACRS (p < 0.05).

![CAMP GWAS Manhattan plot](docs/figures/CAMP_manhattan.png)

*Discovery ANCOVA results. Reproduced from [Piparia et al., Journal of Personalized Medicine (2026), Figure 1](https://doi.org/10.3390/jpm16010032), CC BY 4.0.*

![Minor allele frequency profiles across asthma endophenotypes](docs/figures/maf_six_snps_grid.png)

*Minor allele frequencies across Q1–Q5 in CAMP and GACRS for the six loci. Reproduced from [Piparia et al. (2026), Figure 2](https://doi.org/10.3390/jpm16010032), CC BY 4.0.*

## Workflow architecture

![Clinical PCA and Nextflow scatter–gather GWAS architecture](docs/figures/mermaid-diagram.png)

[Mermaid source](docs/figures/workflow_architecture.md)

Nextflow validates SNP IDs, stages inputs explicitly, scatters configurable SNP batches and merges results in deterministic order. PCA and post-hoc analysis run separately.

## Quick start

Create the Conda environment from the repository root. Nextflow must be installed separately and available on PATH.

```bash
conda env create -f environment-macos-arm64.yml
conda activate anova-gwas-nextflow

Rscript -e 'if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager", repos="https://cloud.r-project.org"); BiocManager::install("snpStats", version="3.18", ask=FALSE, update=FALSE)'

cd workflow
nextflow run main.nf -profile test
wc -l results/test/gwas_results.csv
```

Expected: **10 SNP rows plus a header**, from three batches (4, 4 and 2 SNPs).

### Tested dependencies

| Software | Locally verified version |
|---|---|
| Nextflow | 25.10.4 |
| Java | 17.0.18 |
| R | 4.3.3 |
| Bioconductor | 3.18 |
| data.table | 1.17.8 |
| snpStats | 1.52.0 |
| Matrix | 1.6-5 |
| survival | 3.8-3 |

The Conda file specifies the core environment; snpStats is installed separately through Bioconductor. The optional clinical PCA module requires Python 3.10+ with pandas, numpy, scikit-learn and PyYAML.

## Workflow validation

- Locally verified on macOS: one batching task, three parallel association tasks and one merge task.
- Nine Tukey regression tests cover phenotype row shuffling, hit reordering, missing or duplicate sample IDs, and other input edge cases.

From the repository root:

```bash
Rscript tests/test_tukey_posthoc.R
```

![Nextflow timeline for the three-batch synthetic GWAS example](docs/figures/execution_timeline.png)

*Local 10-SNP test: 2.8 seconds elapsed wall-clock time. The timeline illustrates parallel execution and aggregation, not a genome-wide performance benchmark. Memory metrics were not captured on macOS.*

## Analysis and inputs

For each SNP, the categorical ANCOVA model is:

```text
genotype dosage ~ Age + Sex + ancestry PC1–PC10 + Cluster (Q1–Q5)
```

The Cluster term is entered after covariates. Additional models test ordinal Q1–Q5 trends and continuous clinical PC1. Significant ANCOVA hits can be followed up with the standalone Tukey HSD script.

Required inputs:

| Input | Requirements |
|---|---|
| PLINK binary genotype data | A matching QC'd .bed, .bim and .fam fileset; unique SNP IDs |
| Phenotype file | Unique IID values matching the .fam file, Cluster (Q1–Q5), Age, Sex, PC1–PC10 and pc1_clinical |

Phenotype rows are aligned to PLINK sample order by IID; missing or ambiguous IDs fail validation.

### Clinical endophenotype derivation

The Python module transforms, mean-imputes and standardizes clinical features before PCA and PC1 quintile assignment.

```bash
python endophenotype_derivation/scripts/derive_pca.py --config endophenotype_derivation/config/camp_pca_variables.yaml
python endophenotype_derivation/scripts/derive_pca.py --config endophenotype_derivation/config/cra_pca_variables.yaml
```

Outputs in `endophenotype_derivation/outputs/`: PCA loadings and quintile summaries, explained variance and subject scores. Combine scores and labels with sample IDs and ancestry covariates for GWAS. PACT was part of the published study but has no config here.

## Run on your data

From the repository root, copy and edit the parameter template:

```bash
cp workflow/params-file.yaml workflow/my-params.yaml
cd workflow
nextflow run main.nf -params-file my-params.yaml
```

Set the PLINK prefix (without its extension), phenotype file, batch size and output directory in the YAML file. Results are published as `gwas_results.csv` in the configured output directory.

On an HPC cluster, use the SLURM profile:

```bash
nextflow run main.nf -params-file my-params.yaml -profile slurm
```

To submit via the driver, edit `params-file.yaml` and run `sbatch nextflow_cra.sh` from `workflow/`. Set `tmpdir`, modules, account and partition as required by your site; institutional cluster settings remain unverified.

### GWAS output columns

| Columns | Description |
|---|---|
| snp, chromosome, position, allele.1, allele.2, genetic_distance | Variant metadata |
| ANOVA_F, ANOVA_pvalue | Omnibus categorical association |
| Trend_Estimate, Trend_pvalue | Ordinal endophenotype association |
| PC1_Clinical_Estimate, PC1_Clinical_pvalue | Continuous clinical-PC1 association |

## Limitations and data availability

- PCA groups reflect clinical variation in the studied pediatric cohorts; cohort composition and available features may limit generalizability. 
- Restricted participant-level phenotype and genotype data are not distributed. Use the synthetic example for testing and obtain study data through authorized channels.
- This workflow begins with QC'd PLINK files, not raw sequencing reads. See [from-fastq-to-asthma-gwas](https://github.com/shraddhapiparia/from-fastq-to-asthma-gwas) for a companion preprocessing workflow.

## Publications

1. Piparia S, et al. *A principal component analysis-based endophenotype definition for change in lung function and inhaled corticosteroid treatment response in childhood asthma.* Respiratory Research 26, 351 (2025). [DOI](https://doi.org/10.1186/s12931-025-03426-z)
2. Piparia S, et al. *A Categorical ANCOVA Approach to Severity Endophenotype-Specific Genome-Wide Association Studies in Childhood Asthma.* Journal of Personalized Medicine 16(1), 32 (2026). [DOI](https://doi.org/10.3390/jpm16010032)

Code: [MIT license](LICENSE).
