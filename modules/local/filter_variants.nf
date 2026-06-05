/Filtering options: leaves only entries with QUAL > 30.
 *
* Entrance:
 * path(vcf) – input VCF file
 *
* Output:
* path("*.filtered.vcf.gz ") – filtered file
 */
process FILTER_VARIANTS {
    publishDir "${params.outdir}/filtered_variants", mode: 'copy'

    input:
        path(vcf)

    output:
        path("*.filtered.vcf.gz")

    stub:
    """
    touch ${vcf.baseName}.filtered.vcf.gz
    """

    script:
    """
    bcftools view -i 'QUAL>30' -Oz -o ${vcf.baseName}.filtered.vcf.gz ${vcf}
    """
}