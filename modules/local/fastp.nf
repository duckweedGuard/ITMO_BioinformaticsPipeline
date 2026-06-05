/*
 * Trimming of paired readings using fastp.
 * Removes adapters, cuts by quality, filters by length.
 *
 * Вход:
 *   tuple (sample_id, r1, r2)
 *
 * Выход:
 *   tuple (sample_id, trimmed_r1, trimmed_r2)
 */
process Fastp {
    publishDir "${params.outdir}/trimmed_reads", mode: 'copy'

    input:
        tuple val(sample_id), path(r1), path(r2)

    output:
        tuple val(sample_id), path("${sample_id}_R1_trimmed.fastq.gz"), path("${sample_id}_R2_trimmed.fastq.gz")

    script:
    """
    fastp -i ${r1} -I ${r2} \\
          -o ${sample_id}_R1_trimmed.fastq.gz -O ${sample_id}_R2_trimmed.fastq.gz \\
          --detect_adapter_for_pe \\
          --cut_front --cut_tail --cut_window_size 4 --cut_mean_quality 20 \\
          --length_required 36 \\
          --thread ${task.cpus}
    """
}