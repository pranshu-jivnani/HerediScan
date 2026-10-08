// BWA-MEM: place each cleaned read on the human reference genome, then sort and index
process BWA_MEM {
    tag "${sample}"
    container 'community.wave.seqera.io/library/bwa_htslib_samtools:83b50ff84ead50d0'   // BWA 0.7.19 + SAMtools 1.22.1
    publishDir "${params.outdir}/alignment", mode: 'copy'
    cpus 4
    memory '9 GB'                          // the genome index alone needs about 5.5 GB

    input:
    tuple val(sample), path(reads)         // cleaned reads from fastp (R1, R2)
    path ref_dir                           // folder with GRCh38 and its BWA index

    output:
    tuple val(sample), path("${sample}.sorted.bam"), path("${sample}.sorted.bam.bai"), emit: bam

    script:
    """
    # find the index name: the file ending in .amb, without that ending
    INDEX=\$(find -L ${ref_dir}/ -name "*.amb" | sed 's/\\.amb\$//')

    # align, then sort by position in the genome
    bwa mem -t ${task.cpus} \\
        -R "@RG\\tID:${sample}\\tSM:${sample}\\tPL:ILLUMINA\\tLB:${sample}" \\
        \$INDEX ${reads[0]} ${reads[1]} \\
        | samtools sort -@ 2 -m 1G -o ${sample}.sorted.bam -

    # make the index (.bai) so other tools can jump to any gene
    samtools index ${sample}.sorted.bam
    """
}
