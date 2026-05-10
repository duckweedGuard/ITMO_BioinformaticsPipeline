/*
 * Mapping using BWA-MEM.
 * Builds a reference index, performs alignment, sorts and indexes BAM.
 *
 * Вход:
 *   tuplke (sample_id, r1, r2, reference)
 *
 * Выход:
 *   tuple (sample_id, sorted_bam, sorted_bam.bai)
 */
process BWAmem {
    publishDir "${params.outdir}/mapped", mode: 'copy'

    input:
        tuple val(sample_id), path(r1), path(r2), path(reference)

    output:
        tuple val(sample_id), path("${sample_id}.sorted.bam"), path("${sample_id}.sorted.bam.bai")

    script:
    """
    bwa index ${reference}
    bwa mem -t ${task.cpus} ${reference} ${r1} ${r2} | \
        samtools view -bS - | \
        samtools sort -o ${sample_id}.sorted.bam
    samtools index ${sample_id}.sorted.bam
    """
}