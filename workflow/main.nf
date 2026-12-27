// DSL2 scatter-gather workflow. All file dependencies are staged by Nextflow.
nextflow.enable.dsl = 2

process SNP_BATCHES {
    tag "batch_size=${batch_size}"

    input:
    path 'genotype.bim'
    val batch_size

    output:
    path 'snp_batch_ranges.txt', emit: ranges

    script:
    """
    awk -v batch_size=${batch_size} '
        NF != 6 {
            print "ERROR: malformed BIM row " NR > "/dev/stderr"
            bad = 1; exit 1
        }
        (\$2 == "." || \$2 == "0" || \$2 == "-9" || \$2 == "NA") {
            print "ERROR: missing SNP ID at BIM row " NR > "/dev/stderr"
            bad = 1; exit 1
        }
        seen[\$2]++ {
            print "ERROR: duplicate SNP ID at BIM row " NR > "/dev/stderr"
            bad = 1; exit 1
        }
        { n++ }
        END {
            if (bad) exit 1
            if (n == 0) {
                print "ERROR: empty BIM file" > "/dev/stderr"
                exit 1
            }
            for (start = 1; start <= n; start += batch_size) {
                end = start + batch_size - 1
                if (end > n) end = n
                print start "," end "," ++batch
            }
        }
    ' genotype.bim > snp_batch_ranges.txt
    """
}

process RUN_BATCH {
    tag "batch ${batch_num}: ${start}-${end}"

    input:
    tuple val(start), val(end), val(batch_num)
    path 'genotype.bed'
    path 'genotype.bim'
    path 'genotype.fam'
    path 'phenotype_input'
    path 'snp_anova.R'

    output:
    tuple val(batch_num), path("gwas_results_batch${batch_num}.csv"), emit: results

    script:
    def expected = end - start + 1
    """
    Rscript snp_anova.R genotype phenotype_input ${start} ${end} ${batch_num}

    actual=\$(awk 'END {print NR-1}' gwas_results_batch${batch_num}.csv)
    if [ "\$actual" -ne ${expected} ]; then
        echo "ERROR: batch ${batch_num}: expected ${expected} SNPs, got \$actual" >&2
        exit 1
    fi
    """
}

process MERGE_RESULTS {
    tag "merge ${batch_count} batches"
    publishDir params.outdir, mode: 'copy'

    input:
    tuple val(batch_count), path(batch_files)

    output:
    path 'gwas_results.csv', emit: gwas

    script:
    """
    # Batch numbers, not completion order, determine the merged SNP order.
    header=\$(head -n 1 gwas_results_batch1.csv)
    printf '%s\\n' "\$header" > gwas_results.csv

    for ((i=1; i<=${batch_count}; i++)); do
        batch="gwas_results_batch\${i}.csv"
        if [ ! -f "\$batch" ] || [ "\$(head -n 1 "\$batch")" != "\$header" ]; then
            echo "ERROR: missing batch or inconsistent header: \$batch" >&2
            exit 1
        fi
        tail -n +2 "\$batch" >> gwas_results.csv
    done
    """
}

workflow GWAS {
    main:
    if (!params.plink_prefix) error "Specify --plink_prefix (without .bed/.bim/.fam)"
    if (!params.pheno_file) error "Specify --pheno_file"
    if (!params.r_script) error "Specify --r_script"
    if (!params.batch_size.toString().isInteger() || params.batch_size.toInteger() <= 0) {
        error "batch_size must be a positive integer"
    }

    // Single reusable values: every parallel task receives the same inputs.
    bed      = channel.value(file("${params.plink_prefix}.bed", checkIfExists: true, glob: false))
    bim      = channel.value(file("${params.plink_prefix}.bim", checkIfExists: true, glob: false))
    fam      = channel.value(file("${params.plink_prefix}.fam", checkIfExists: true, glob: false))
    pheno    = channel.value(file(params.pheno_file, checkIfExists: true, glob: false))
    r_script = channel.value(file(params.r_script, checkIfExists: true, glob: false))

    SNP_BATCHES(bim, params.batch_size.toInteger())

    batches = SNP_BATCHES.out.ranges
        .splitText()
        .map { line -> line.trim().split(',').collect { v -> v.toInteger() } }

    RUN_BATCH(batches, bed, bim, fam, pheno, r_script)

    // Gather completed batch files as one value; merge preserves batch order.
    completed = RUN_BATCH.out.results
        .collect(flat: false)
        .map { rows -> [rows.size(), rows.sort { row -> row[0] }.collect { row -> row[1] }] }

    MERGE_RESULTS(completed)

    emit:
    results = MERGE_RESULTS.out.gwas
}

workflow {
    GWAS()
}
