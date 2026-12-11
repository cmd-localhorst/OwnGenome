// Benchmark the shipped caller from a prealigned BAM. A chr20 BAM has no
// sex-chromosome reads for INDEXCOV, so pass the public sample's known sex.
include { DEEPVARIANT } from '../../modules/local/deepvariant/main'

workflow {
    samples = channel.fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            [[id: row.sample, sex: row.sex],
             file(row.bam, checkIfExists: true),
             file(row.bam_index, checkIfExists: true)]
        }
    reference = file(params.reference, checkIfExists: true)
    index = file("${reference}.fai", checkIfExists: true)
    par = file("${projectDir}/../../assets/par_grch38.bed", checkIfExists: true)
    validator = file("${projectDir}/../lib/input-validation.sh", checkIfExists: true)
    DEEPVARIANT(samples, reference, index, par, [], validator)
}
