// Compatibility entry point: execute the production workflow, not a duplicate.
// Preferred: nextflow run main.nf -profile test
// Legacy:    nextflow run test.nf -params-file params-test.yaml
nextflow.enable.dsl = 2

include { GWAS } from './main'

workflow {
    GWAS()
}
