// Ensembl VEP 116: annotate each variant (gene, effect, HGVS, gnomAD frequency, REVEL score)
// ClinVar labels are deliberately NOT written out, so the classifier can never see them
process VEP {
    tag "${sample} ${caller}"
    container 'ensemblorg/ensembl-vep:release_116.2'
    publishDir "${params.outdir}/annotation", mode: 'copy'
    cpus 2
    memory '4 GB'

    input:
    tuple val(sample), val(caller), path(vcf), path(tbi)   // clean calls from one caller
    path ref_dir                                            // GRCh38, needed for HGVS names
    path vep_cache                                          // offline Ensembl 116 cache
    path revel                                              // REVEL v1.3 scores
    path revel_tbi                                          // ...and their index

    output:
    tuple val(sample), val(caller), path("${sample}.${caller}.vep.vcf.gz"), emit: vcf
    path "${sample}.${caller}.vep_summary.html",                         emit: summary

    script:
    """
    export HOME=\$PWD
    REF=\$(ls ${ref_dir}/*.fna)
    vep \\
        --input_file ${vcf} \\
        --output_file ${sample}.${caller}.vep.vcf.gz \\
        --vcf --compress_output bgzip \\
        --stats_file ${sample}.${caller}.vep_summary.html \\
        --offline --cache --dir_cache ${vep_cache} --cache_version 116 \\
        --assembly GRCh38 --fasta \$REF \\
        --symbol --hgvs --canonical --mane_select --numbers --total_length \\
        --af_gnomade --af_gnomadg --max_af \\
        --dir_plugins /plugins --plugin REVEL,file=${revel},no_match=1 \\
        --fields "Allele,Consequence,IMPACT,SYMBOL,Gene,Feature,BIOTYPE,EXON,INTRON,HGVSc,HGVSp,Amino_acids,Protein_position,Existing_variation,CANONICAL,MANE_SELECT,gnomADe_AF,gnomADg_AF,MAX_AF,MAX_AF_POPS,REVEL" \\
        --fork ${task.cpus}
    """
}