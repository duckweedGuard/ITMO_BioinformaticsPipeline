process FastQC {

    input:
        tuple val(sample_id), path(r1), path(r2), val(qc_type)

    output:
        path("*_fastqc.{zip,html}")

    publishDir "${params.outdir}/qc_${qc_type}", mode: 'copy'

    script:
    """
    fastqc -t ${task.cpus} -q ${r1} ${r2}
    """
}