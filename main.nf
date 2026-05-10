nextflow.enable.dsl = 2

// Import of all processes from modules
include { FastQC as FastQCRaw } from './modules/local/fastqc'
include { FastQC as FastQCTrimmed } from './modules/local/fastqc'
include { DownloadSRA }         from './modules/local/download_sra'
include { Fastp }               from './modules/local/fastp'
include { SPAdes }              from './modules/local/spades'
include { BWAmem }              from './modules/local/bwamem'
include { MPILEUP }             from './modules/local/mpileup'
include { CALL_VARIANTS }       from './modules/local/call_variants'
include { CoveragePlot }        from './modules/local/coverage_plot'
include { MultiQC }             from './modules/local/multiqc'

// Parameters
params.mode        = params.mode ?: 'local'
params.input_reads = params.input_reads ?: null
params.sample_id   = params.sample_id ?: null
params.reference   = params.reference ?: null
params.outdir      = params.outdir ?: "results"

workflow {
    if (params.mode == 'sra') {
        if (!params.sample_id)
            error "No --sample_id SRR"
        raw_reads_ch = DownloadSRA(params.sample_id)
    } else {
        if (!params.input_reads)
            error "No --input_reads \"data/*_{1,2}.fq\""
        reads_pair_ch = Channel.fromFilePairs(params.input_reads, flat: false, checkIfExists: true)
        raw_reads_ch = reads_pair_ch.map { sample_id, reads ->
            tuple(sample_id, reads[0], reads[1])
        }
    }

    // QC raw
    raw_qc_ch = FastQCRaw(raw_reads_ch.map { sample_id, r1, r2 -> tuple(sample_id, r1, r2, 'raw') })

    // Trimm
    trimmed_reads_ch = Fastp(raw_reads_ch)

    // QC trimmed reads
    trimmed_qc_ch = FastQCTrimmed(trimmed_reads_ch.map { sample_id, r1, r2 -> tuple(sample_id, r1, r2, 'trimmed') })

    // Assembly or selection reference 
    if (params.reference) {
        ref_ch = Channel.value(file(params.reference))
        bwa_in_ch = trimmed_reads_ch.combine(ref_ch).map { sample_id, r1, r2, ref ->
            tuple(sample_id, r1, r2, ref)
        }
    } else {
        assembly_ch = SPAdes(trimmed_reads_ch)
        bwa_in_ch = trimmed_reads_ch.join(assembly_ch).map { sample_id, r1, r2, contigs ->
            tuple(sample_id, r1, r2, contigs)
        }
    }

    // Mapping
    bam_ch = BWAmem(bwa_in_ch)

    // Variant calling
    if (params.reference) {
        vcf_ref = Channel.value(file(params.reference))
    } else {
        vcf_ref = assembly_ch.map { sample_id, contigs -> contigs }
    }
    bam_ref_ch = bam_ch.combine(vcf_ref)
    pileup_ch = MPILEUP(bam_ref_ch)
    CALL_VARIANTS(pileup_ch)

    // Coverage plot
    CoveragePlot(bam_ch.map { sample_id, bam, bai -> tuple(sample_id, bam) })

    // Aggregation of FastQC QC reports
    all_qc = raw_qc_ch.mix(trimmed_qc_ch).collect()
    MultiQC(all_qc)
}