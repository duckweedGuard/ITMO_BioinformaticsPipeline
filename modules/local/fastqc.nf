/*
 * A single quality control Process (FastQC) for raw and trimmed reeds.
 * Uses the optional qc_type parameter to separate the output folders.
 *
 * input:
 *   sample_id (val), r1 (path), r2 (path), qc_type (val) – 'raw' or 'trimmed'
 *
 * output:
 *   файлы fastqc.zip and fastqc.html
 */
process FastQC {
    publishDir "${params.outdir}/qc_${qc_type}", mode: 'copy'

    input:
        tuple val(sample_id), path(r1), path(r2), val(qc_type)

    output:
        path("*_fastqc.{zip,html}")

    script:
    """
    fastqc -t ${task.cpus} -q ${r1} ${r2}
    """
}