// SAMtools flagstat: count how many reads mapped to the genome (mapping rate)
process SAMTOOLS_FLAGSTAT {
    tag "${sample}"
    container 'community.wave.seqera.io/library/htslib_samtools:1.24--d697cfb9dce007cd'   // SAMtools 1.24
    publishDir "${params.outdir}/alignment", mode: 'copy'
    cpus 1
    memory '1 GB'

    input:
    tuple val(sample), path(bam), path(bai)     // the sorted BAM and its index from BWA_MEM

    output:
    path "${sample}.flagstat", emit: flagstat   // small text file with the counts

    script:
    """
    samtools flagstat ${bam} > ${sample}.flagstat
    """
}