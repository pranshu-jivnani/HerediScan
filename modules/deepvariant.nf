// DeepVariant: find variants with a deep-learning model (second caller, compared with GATK)
process DEEPVARIANT {
    tag "${sample}"
    container 'google/deepvariant:1.10.0'
    publishDir "${params.outdir}/variants", mode: 'copy'
    cpus 4
    memory '8 GB'

    input:
    tuple val(sample), path(bam), path(bai)      // BAM with duplicates flagged
    path ref_dir                                 // folder with GRCh38 (.fna + .fai)
    path regions_bed                             // where to look: the six gene spans

    output:
    tuple val(sample), path("${sample}.dv.vcf.gz"), path("${sample}.dv.vcf.gz.tbi"), emit: vcf

    script:
    """
    export HOME=\$PWD                            # DeepVariant needs a writable home folder
    REF=\$(ls ${ref_dir}/*.fna)
    /opt/deepvariant/bin/run_deepvariant \\
        --model_type=WGS \\
        --ref=\$REF \\
        --reads=${bam} \\
        --regions=${regions_bed} \\
        --num_shards=${task.cpus} \\
        --intermediate_results_dir=dv_tmp \\
        --output_vcf=${sample}.dv.vcf.gz
    """
}
