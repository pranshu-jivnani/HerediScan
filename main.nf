// HerediScan pipeline: Part 4 - read quality control

// bring in the three tools from the modules folder
include { FASTQC  } from './modules/fastqc'
include { FASTP   } from './modules/fastp'
include { MULTIQC } from './modules/multiqc'

workflow {
    // 1. find the read pair(s): gives [sample name, [R1, R2]]
    reads_ch = channel.fromFilePairs(params.reads, checkIfExists: true)

    // 2. quality check of the raw reads
    FASTQC(reads_ch)

    // 3. trim adapters and low-quality ends
    FASTP(reads_ch)

    // 4. collect both results and build one combined report
    qc_files = FASTQC.out.zip.mix(FASTP.out.json).collect()
    MULTIQC(qc_files)
}
