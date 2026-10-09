// GATK hard filters for HaplotypeCaller calls (GATK's published thresholds, not tuned)
process BCFTOOLS_HARDFILTER {
    tag "${sample}"
    publishDir "${params.outdir}/variants", mode: 'copy'
    cpus 1
    memory '1 GB'
    // no container: bcftools 1.24 comes from the herediscan conda environment

    input:
    tuple val(sample), path(vcf), path(tbi)      // raw HaplotypeCaller calls

    output:
    tuple val(sample), path("${sample}.hc.filtered.vcf.gz"), path("${sample}.hc.filtered.vcf.gz.tbi"), emit: vcf

    script:
    """
    bcftools filter \\
        --soft-filter HardFilter \\
        --mode + \\
        --exclude '(TYPE="snp" && (QD < 2 || FS > 60 || MQ < 40 || SOR > 3 || MQRankSum < -12.5 || ReadPosRankSum < -8)) || (TYPE!="snp" && (QD < 2 || FS > 200 || SOR > 10 || ReadPosRankSum < -20))' \\
        --output-type z \\
        --output ${sample}.hc.filtered.vcf.gz \\
        ${vcf}
    bcftools index --tbi ${sample}.hc.filtered.vcf.gz
    """
}