/*
 * Call options from pileup using bcftools call.
 * Generates a compressed VCF file.
 *
 * Вход:
 *   tuple (sample_id, pileup)
 *
 * Выход:
 *   vcf.gz file
 */
process CALL_VARIANTS {
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
        tuple val(sample_id), path(pileup)

    output:
        path("${sample_id}.vcf.gz")

    script:
    """
    bcftools call -mv -Oz -o ${sample_id}.vcf.gz ${pileup}
    """
}