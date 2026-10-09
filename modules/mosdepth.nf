// mosdepth: how many reads cover each position (depth), summarised for each gene
process MOSDEPTH {
    tag "${sample}"
    container 'community.wave.seqera.io/library/mosdepth_htslib:0f58993cb6d93294'   // mosdepth (as used by nf-core)
    publishDir "${params.outdir}/coverage", mode: 'copy'
    cpus 2
    memory '6 GB'

    input:
    tuple val(sample), path(bam), path(bai)      // BAM with duplicates flagged
    path panel_bed                               // the six gene regions

    output:
    path "${sample}.regions.bed.gz",    emit: regions      // mean depth per gene
    path "${sample}.thresholds.bed.gz", emit: thresholds   // bases covered at >=20x, >=30x, >=100x per gene
    path "${sample}.mosdepth.*",        emit: qc           // summary and distribution files (MultiQC reads these)

    script:
    """
    mosdepth \\
        --threads ${task.cpus} \\
        --by ${panel_bed} \\
        --thresholds 20,30,100 \\
        --no-per-base \\
        ${sample} ${bam}
    """
}