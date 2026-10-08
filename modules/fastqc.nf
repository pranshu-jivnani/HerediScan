// FastQC: quality check of the raw reads
process FASTQC {
    tag "${sample}"                                               // label shown while running
    container 'quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0'   // Docker box with FastQC 0.12.1
    publishDir "${params.outdir}/qc/fastqc", mode: 'copy'         // copy results to C:\HerediScan\results
    cpus 2
    memory '2 GB'

    input:
    tuple val(sample), path(reads)       // a sample name + its two FASTQ files (R1, R2)

    output:
    path "*_fastqc.zip",  emit: zip      // data file (MultiQC reads this later)
    path "*_fastqc.html", emit: html     // the report you can open

    script:
    """
    fastqc --threads ${task.cpus} ${reads}
    """
}
