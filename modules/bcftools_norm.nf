// keep PASS calls, then normalise: split multi-allelic sites and left-align indels,
// so both callers (and later the truth set and ClinVar) write each variant the same way
process BCFTOOLS_NORM {
    tag "${sample} ${caller}"
    publishDir "${params.outdir}/variants", mode: 'copy'
    cpus 1
    memory '2 GB'
    // no container: bcftools 1.24 comes from the herediscan conda environment

    input:
    tuple val(sample), val(caller), path(vcf), path(tbi)   // caller = 'hc' (GATK) or 'dv' (DeepVariant)
    path ref_dir                                            // GRCh38, needed to left-align indels

    output:
    tuple val(sample), val(caller), path("${sample}.${caller}.norm.vcf.gz"), path("${sample}.${caller}.norm.vcf.gz.tbi"), emit: vcf

    script:
    """
    REF=\$(ls ${ref_dir}/*.fna)
    bcftools view --apply-filters PASS,. ${vcf} \\
        | bcftools norm --multiallelics -any --fasta-ref \$REF \\
            --output-type z --output ${sample}.${caller}.norm.vcf.gz
    bcftools index --tbi ${sample}.${caller}.norm.vcf.gz
    """
}