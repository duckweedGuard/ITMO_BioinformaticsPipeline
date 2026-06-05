/*
 * The process of downloading reads from the SRA using the SRR identifier.
 * Uses fastq-dump with the --split-files option.
 *
 * input:
 *   sample_id (val) example 'SRR25076306'
 *
 * output:
 *   tuple: sample_id (val), path to R1, path to R2
 */
process DownloadSRA {
    publishDir "${params.outdir}/raw_reads", mode: 'copy'

    input:
        val sample_id

    output:
        tuple val(sample_id), path("${sample_id}_1.fastq"), path("${sample_id}_2.fastq")

    script:
    """
    fastq-dump --split-files ${sample_id}
    """
}