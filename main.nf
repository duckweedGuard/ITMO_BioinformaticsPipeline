nextflow.enable.dsl = 2

// Import of all processes from modules
include { FastQC as FastQCRaw }     from './modules/local/fastqc'
include { FastQC as FastQCTrimmed } from './modules/local/fastqc'
include { DownloadSRA }             from './modules/local/download_sra'
include { Fastp }                   from './modules/local/fastp'

// for parralel
include { SPAdes as SPAdesA }       from './modules/local/spades'
include { SPAdes as SPAdesB }       from './modules/local/spades'
include { BWAmem as BWAmemA }       from './modules/local/bwamem'
include { BWAmem as BWAmemB }       from './modules/local/bwamem'
include { MPILEUP as MPILEUPA }     from './modules/local/mpileup'
include { MPILEUP as MPILEUPB }     from './modules/local/mpileup'
include { CALL_VARIANTS as CALL_VARIANTSA } from './modules/local/call_variants'
include { CALL_VARIANTS as CALL_VARIANTSB } from './modules/local/call_variants'
include { CoveragePlot as CoveragePlotA }   from './modules/local/coverage_plot'
include { CoveragePlot as CoveragePlotB }   from './modules/local/coverage_plot'

include { MultiQC }                 from './modules/local/multiqc'
include { FILTER_VARIANTS }         from './modules/local/filter_variants'

// Parameters
params.mode        = 'local'
params.sample_id   = null
params.input_reads = null
params.reference   = null
params.outdir      = "results"
params.input_csv   = null

workflow {
    if (params.input_csv) {
        // read CSV → two channels: meta & reads
        ch_meta = Channel.fromPath(params.input_csv, checkIfExists: true)
            .splitCsv(header: true)
            .map { row -> [row.sample_id, [id: row.sample_id, group: row.group]] }

        if (params.mode == 'sra') {
            ch_reads = ch_meta.map { sample_id, meta -> sample_id }
                | DownloadSRA
            ch_samples = ch_reads.join(ch_meta)
                .map { sample_id, r1, r2, meta -> tuple(meta, r1, r2) }
        } else {
            ch_samples = Channel.fromPath(params.input_csv, checkIfExists: true)
                .splitCsv(header: true)
                .map { row ->
                    def meta = [id: row.sample_id, group: row.group]
                    tuple(meta, file(row.reads_1), file(row.reads_2))
                }
        }

        // QC and reimm
        FastQCRaw(ch_samples.map { meta, r1, r2 -> tuple(meta.id, r1, r2, 'raw') })
        trimmed = Fastp(ch_samples.map { meta, r1, r2 -> tuple(meta.id, r1, r2) })
        FastQCTrimmed(trimmed.map { sample_id, r1, r2 -> tuple(sample_id, r1, r2, 'trimmed') })

        // metadata
        trimmed_meta = trimmed
            .join(ch_meta)
            .map { sample_id, r1, r2, meta -> tuple(sample_id, meta, r1, r2) }

        // grouping
        def branches = trimmed_meta
            .branch { sample_id, meta, r1, r2 ->
                groupA: meta.group == 'virus_A'
                groupB: true
            }

        // Group A
        if (params.reference) {
            refA = Channel.value(file(params.reference))
            bwa_in_A = branches.groupA
                .map { sample_id, meta, r1, r2 -> tuple(sample_id, r1, r2) }
                .combine(refA)
                .map { sample_id, r1, r2, ref -> tuple(sample_id, r1, r2, ref) }
        } else {
            assembly_A = SPAdesA(branches.groupA
                .map { sample_id, meta, r1, r2 -> tuple(sample_id, r1, r2) })
            bwa_in_A = branches.groupA
                .map { sample_id, meta, r1, r2 -> tuple(sample_id, r1, r2) }
                .join(assembly_A)
                .map { sample_id, r1, r2, contigs -> tuple(sample_id, r1, r2, contigs) }
        }
        bam_A = BWAmemA(bwa_in_A)
        if (params.reference) {
            vcf_ref_A = Channel.value(file(params.reference))
        } else {
            vcf_ref_A = assembly_A.map { sample_id, contigs -> contigs }
        }
        pileup_A = MPILEUPA(bam_A.combine(vcf_ref_A))
        vcf_A = CALL_VARIANTSA(pileup_A.map { sample_id, pileup -> tuple(sample_id, pileup) })
        CoveragePlotA(bam_A.map { sample_id, bam, bai -> tuple(sample_id, bam) })

        // Group B
        if (params.reference) {
            refB = Channel.value(file(params.reference))
            bwa_in_B = branches.groupB
                .map { sample_id, meta, r1, r2 -> tuple(sample_id, r1, r2) }
                .combine(refB)
                .map { sample_id, r1, r2, ref -> tuple(sample_id, r1, r2, ref) }
        } else {
            assembly_B = SPAdesB(branches.groupB
                .map { sample_id, meta, r1, r2 -> tuple(sample_id, r1, r2) })
            bwa_in_B = branches.groupB
                .map { sample_id, meta, r1, r2 -> tuple(sample_id, r1, r2) }
                .join(assembly_B)
                .map { sample_id, r1, r2, contigs -> tuple(sample_id, r1, r2, contigs) }
        }
        bam_B = BWAmemB(bwa_in_B)
        if (params.reference) {
            vcf_ref_B = Channel.value(file(params.reference))
        } else {
            vcf_ref_B = assembly_B.map { sample_id, contigs -> contigs }
        }
        pileup_B = MPILEUPB(bam_B.combine(vcf_ref_B))
        vcf_B = CALL_VARIANTSB(pileup_B.map { sample_id, pileup -> tuple(sample_id, pileup) })
        CoveragePlotB(bam_B.map { sample_id, bam, bai -> tuple(sample_id, bam) })

        // vcf unite and filtering
        vcf_all = vcf_A.mix(vcf_B)
        FILTER_VARIANTS(vcf_all)

    } else {
        // one sample
        if (params.mode == 'sra') {
            if (!params.sample_id)
                error "Specify --sample_id or --input_csv"
            ch_single = DownloadSRA(params.sample_id)
                .map { sample_id, r1, r2 -> tuple([id: sample_id, group: 'single'], r1, r2) }
        } else {
            if (!params.input_reads)
                error "Specify --input_reads or --input_csv"
            ch_single = Channel.fromFilePairs(params.input_reads, flat: false, checkIfExists: true)
                .map { sample_id, reads -> tuple([id: sample_id, group: 'single'], reads[0], reads[1]) }
        }

        FastQCRaw(ch_single.map { meta, r1, r2 -> tuple(meta.id, r1, r2, 'raw') })
        trimmed = Fastp(ch_single.map { meta, r1, r2 -> tuple(meta.id, r1, r2) })
        FastQCTrimmed(trimmed.map { sample_id, r1, r2 -> tuple(sample_id, r1, r2, 'trimmed') })

        if (params.reference) {
            ref = Channel.value(file(params.reference))
            bwa_in = trimmed.combine(ref).map { sample_id, r1, r2, ref -> tuple(sample_id, r1, r2, ref) }
        } else {
            assembly = SPAdesA(trimmed)   // используем первый алиас
            bwa_in = trimmed.join(assembly).map { sample_id, r1, r2, contigs -> tuple(sample_id, r1, r2, contigs) }
        }
        bam = BWAmemA(bwa_in)
        if (params.reference) {
            vcf_ref = Channel.value(file(params.reference))
        } else {
            vcf_ref = assembly.map { sample_id, contigs -> contigs }
        }
        pileup = MPILEUPA(bam.combine(vcf_ref))
        vcf = CALL_VARIANTSA(pileup.map { sample_id, pileup -> tuple(sample_id, pileup) })
        CoveragePlotA(bam.map { sample_id, bam, bai -> tuple(sample_id, bam) })

        FILTER_VARIANTS(vcf_all)
    }
}