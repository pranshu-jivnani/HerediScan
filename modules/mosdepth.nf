// mosdepth: how many reads cover each position (depth), summarised per region (gene or exon)
process MOSDEPTH {
    tag "${sample} ${label}"                                                         // CHANGED
    container 'community.wave.seqera.io/library/mosdepth_htslib:0f58993cb6d93294'   // mosdepth (as used by nf-core)
    publishDir "${params.outdir}/coverage", mode: 'copy'
    cpus 2
    memory '6 GB'

    input:
    tuple val(sample), path(bam), path(bai)      // BAM with duplicates flagged
    path regions_bed                             // CHANGED: the regions to measure (genes or exons)
    val label                                    // NEW: short name for those regions: 'genes' or 'exons'

    output:
    path "${sample}.${label}.regions.bed.gz",    emit: regions      // mean depth per region
    path "${sample}.${label}.thresholds.bed.gz", emit: thresholds   // bases covered at >=20x, >=30x, >=100x per region
    path "${sample}.${label}.mosdepth.*",        emit: qc           // summary and distribution files (MultiQC reads these)

    script:
    """
    mosdepth \\
        --threads ${task.cpus} \\
        --by ${regions_bed} \\
        --thresholds 20,30,100 \\
        --no-per-base \\
        ${sample}.${label} ${bam}
    """
}
