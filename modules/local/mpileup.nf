/*
 * Pileup generation using bcftools mpileup.
 *
 * Вход:
 *   tuple (sample_id, bam, bai, reference)
 *
 * Выход:
 *   tuple (sample_id, pileup)
 */
process MPILEUP {
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
        tuple val(sample_id), path(bam), path(bai), path(reference)

    output:
        tuple val(sample_id), path("${sample_id}.pileup")

    script:
    """
    bcftools mpileup -f ${reference} ${bam} > ${sample_id}.pileup
    """
}