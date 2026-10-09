// HerediScan pipeline: read QC (Part 4), alignment (Part 5), duplicates and coverage (Part 6)

// bring in the tools from the modules folder
include { FASTQC              } from './modules/fastqc'
include { FASTP               } from './modules/fastp'
include { BWA_MEM             } from './modules/bwa_mem'
include { SAMTOOLS_FLAGSTAT   } from './modules/samtools_flagstat'
include { GATK_MARKDUPLICATES } from './modules/gatk_markduplicates'   // NEW
include { MOSDEPTH            } from './modules/mosdepth'              // NEW
include { MULTIQC             } from './modules/multiqc'

workflow {
    // inputs: read pair(s), reference genome folder, gene panel
    reads_ch  = channel.fromFilePairs(params.reads, checkIfExists: true)
    ref_dir   = file(params.ref_dir,   checkIfExists: true)
    panel_bed = file(params.panel_bed, checkIfExists: true)                // NEW

    // 1. quality check of the raw reads
    FASTQC(reads_ch)

    // 2. trim adapters and low-quality ends
    FASTP(reads_ch)

    // 3. align the cleaned reads to GRCh38, then sort and index
    BWA_MEM(FASTP.out.reads, ref_dir)

    // 4. count mapped reads (mapping rate)
    SAMTOOLS_FLAGSTAT(BWA_MEM.out.bam)

    // 5. flag duplicate reads                                              // NEW
    GATK_MARKDUPLICATES(BWA_MEM.out.bam)                                    // NEW

    // 6. coverage per gene, using the duplicate-marked BAM                 // NEW
    MOSDEPTH(GATK_MARKDUPLICATES.out.bam, panel_bed)                        // NEW

    // 7. collect all results and build one combined report
    qc_files = FASTQC.out.zip
        .mix(FASTP.out.json,
             SAMTOOLS_FLAGSTAT.out.flagstat,
             GATK_MARKDUPLICATES.out.metrics,                               // NEW
             MOSDEPTH.out.qc)                                               // NEW
        .collect()
    MULTIQC(qc_files)
}