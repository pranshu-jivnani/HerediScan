// hap.py: compare one caller's variants with the GIAB truth set (precision and recall)
process HAPPY {
    tag "${sample} ${caller}"
    container 'jmcdani20/hap.py:v0.3.12'
    publishDir "${params.outdir}/benchmark", mode: 'copy'
    cpus 2
    memory '4 GB'

    input:
    tuple val(sample), val(caller), path(vcf), path(tbi)   // clean calls from one caller ('hc' or 'dv')
    path truth_vcf                                          // GIAB v4.2.1 truth set
    path truth_tbi                                          // ...and its index
    path truth_bed                                          // confident regions inside the six genes
    path ref_dir                                            // GRCh38

    output:
    path "${sample}.${caller}.*", emit: results             // summary.csv, extended.csv, annotated VCF, ...

    script:
    """
    export HOME=\$PWD
    REF=\$(ls ${ref_dir}/*.fna)
    /opt/hap.py/bin/hap.py \\
        ${truth_vcf} \\
        ${vcf} \\
        -f ${truth_bed} \\
        -T ${truth_bed} \\
        -r \$REF \\
        --threads ${task.cpus} \\
        -o ${sample}.${caller}
    """
}
