```mermaid
flowchart TD
    A[Baseline clinical features] --> B[PCA endophenotype derivation]
    B --> C[Q1-Q5 endophenotypes and covariates]

    D[PLINK BED / BIM / FAM] --> E

    subgraph NF["Nextflow DSL2 Workflow"]
        E[SNP validation and batching]
        E --> F1[Association testing: Batch 1]
        E --> F2[Association testing: Batch 2]
        E --> F3[Association testing: Batch N]
        F1 --> G[Merge and validate results]
        F2 --> G
        F3 --> G
    end

    C --> F1
    C --> F2
    C --> F3

    G --> H[Genome-wide association results]
    H --> I[Significant SNPs]
    I --> J[Tukey post-hoc analysis]
    I --> K[Independent cohort replication]
```