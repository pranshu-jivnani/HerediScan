// fastp: trim adapters and low-quality ends, with a before/after report
process FASTP {
    tag "${sample}"
    container 'community.wave.seqera.io/library/fastp:1.3.6--4df8d6c11b471bde'   // Docker box with fastp 1.3.6
    publishDir "${params.outdir}/qc/fastp", mode: 'copy', pattern: '*.{json,html}'   // reports
    publishDir "${params.outdir}/trimmed",  mode: 'copy', pattern: '*.fastq.gz'      // cleaned reads
    cpus 4
    memory '4 GB'

    input:
    tuple val(sample), path(reads)       // sample name + R1 and R2

    output:
    tuple val(sample), path("${sample}_trimmed_R{1,2}.fastq.gz"), emit: reads   // cleaned reads (for alignment later)
    path "${sample}.fastp.json", emit: json                                     // numbers (MultiQC reads this)
    path "${sample}.fastp.html", emit: html                                     // report you can open

    script:
    """
    fastp \\
        --in1 ${reads[0]} --in2 ${reads[1]} \\
        --out1 ${sample}_trimmed_R1.fastq.gz \\
        --out2 ${sample}_trimmed_R2.fastq.gz \\
        --detect_adapter_for_pe \\
        --thread ${task.cpus} \\
        --json ${sample}.fastp.json \\
        --html ${sample}.fastp.html
    """
}
