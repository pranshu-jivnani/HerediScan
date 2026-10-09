// GATK MarkDuplicates: flag reads that are copies of the same DNA fragment (PCR duplicates)
process GATK_MARKDUPLICATES {
    tag "${sample}"
    container 'broadinstitute/gatk:4.6.1.0'          // official GATK image (GATK 4.6.1.0)
    publishDir "${params.outdir}/alignment", mode: 'copy'
    cpus 2
    memory '6 GB'

    input:
    tuple val(sample), path(bam), path(bai)          // sorted BAM + index from BWA_MEM

    output:
    tuple val(sample), path("${sample}.md.bam"), path("${sample}.md.bai"), emit: bam   // BAM with duplicates flagged
    path "${sample}.md.metrics.txt", emit: metrics                                     // duplicate rate (MultiQC reads this)

    script:
    """
    gatk --java-options "-Xmx4g" MarkDuplicates \\
        --INPUT ${bam} \\
        --OUTPUT ${sample}.md.bam \\
        --METRICS_FILE ${sample}.md.metrics.txt \\
        --CREATE_INDEX true \\
        --TMP_DIR .
    """
}