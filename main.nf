// HerediScan pipeline: read QC (Part 4) and alignment (Part 5)

// bring in the tools from the modules folder
include { FASTQC            } from './modules/fastqc'
include { FASTP             } from './modules/fastp'
include { BWA_MEM           } from './modules/bwa_mem'            // NEW
include { SAMTOOLS_FLAGSTAT } from './modules/samtools_flagstat'  // NEW
include { MULTIQC           } from './modules/multiqc'

workflow {
    // 1. find the read pair(s): gives [sample name, [R1, R2]]
    reads_ch = channel.fromFilePairs(params.reads, checkIfExists: true)

    // the reference genome folder, the same for every sample        // NEW
    ref_dir = file(params.ref_dir, checkIfExists: true)               // NEW

    // 2. quality check of the raw reads
    FASTQC(reads_ch)

    // 3. trim adapters and low-quality ends
    FASTP(reads_ch)

    // 4. align the CLEANED reads to GRCh38, then sort and index     // NEW
    BWA_MEM(FASTP.out.reads, ref_dir)                                 // NEW

    // 5. count mapped reads (mapping rate)                          // NEW
    SAMTOOLS_FLAGSTAT(BWA_MEM.out.bam)                                // NEW

    // 6. collect all results and build one combined report
    qc_files = FASTQC.out.zip.mix(FASTP.out.json, SAMTOOLS_FLAGSTAT.out.flagstat).collect()   // CHANGED
    MULTIQC(qc_files)
}