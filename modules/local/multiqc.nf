/*
 * Aggregation of all FastQC QC reports using MultiQC.
 * Collects all FastQC zip/html files, runs multiqc, and publishes an HTML report.
 *
 * Entrance:
 * a channel containing all fastqc_data files.zip and/or html (collected via mix)
 *
 * Output:
 * multiqc_report.html and the multiqc_data directory/
 */
process MultiQC {
    publishDir "${params.outdir}/multiqc_report", mode: 'copy'

    input:
        path qc_files

    output:
        path "multiqc_report.html"
        path "multiqc_data/"

    script:
    """
    multiqc .
    """
}