// MultiQC: combine all QC results into one report
process MULTIQC {
    container 'community.wave.seqera.io/library/multiqc:1.35--c17fb751507e9dfc'   // Docker box with MultiQC 1.35
    publishDir "${params.outdir}/qc", mode: 'copy'                                // results -> results\hg002_300x\qc
    cpus 1
    memory '2 GB'

    input:
    path qc_files                        // all FastQC and fastp result files, together

    output:
    path "multiqc_report.html", emit: report   // the combined report you open
    path "multiqc_data",        emit: data     // the numbers behind it, as tables

    script:
    """
    multiqc --force .
    """
}
