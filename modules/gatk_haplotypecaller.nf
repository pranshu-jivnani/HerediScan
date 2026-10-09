// GATK HaplotypeCaller: find variants (SNVs and small indels) in the six genes
process GATK_HAPLOTYPECALLER {
    tag "${sample}"
    container 'broadinstitute/gatk:4.6.1.0'          // same GATK version as MarkDuplicates
    publishDir "${params.outdir}/variants", mode: 'copy'
    cpus 2
    memory '6 GB'

    input:
    tuple val(sample), path(bam), path(bai)      // BAM with duplicates flagged
    path ref_dir                                 // folder with GRCh38 (.fna + .fai + .dict)
    path regions_bed                             // where to look: the six gene spans

    output:
    tuple val(sample), path("${sample}.hc.vcf.gz"), path("${sample}.hc.vcf.gz.tbi"), emit: vcf

    script:
    """
    REF=\$(ls ${ref_dir}/*.fna)
    gatk --java-options "-Xmx4g" HaplotypeCaller \\
        --reference \$REF \\
        --input ${bam} \\
        --intervals ${regions_bed} \\
        --native-pair-hmm-threads ${task.cpus} \\
        --output ${sample}.hc.vcf.gz
    """
}
