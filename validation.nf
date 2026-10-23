// HerediScan validation workflow (Part 15): normalise and annotate the blind ClinVar
// expert-panel BRCA1/BRCA2 variants with exactly the same steps used for samples.
// Run:  nextflow run validation.nf -w ~/herediscan_work -resume --outdir /mnt/c/HerediScan/results/clinvar_validation

include { BCFTOOLS_NORM } from './modules/bcftools_norm'
include { VEP           } from './modules/vep'

workflow {
    // inputs: the blind ClinVar VCF (+ index), reference, VEP cache and REVEL
    clinvar_vcf = file(params.clinvar_vcf, checkIfExists: true)
    clinvar_tbi = file(params.clinvar_vcf + '.tbi', checkIfExists: true)
    ref_dir     = file(params.ref_dir,   checkIfExists: true)
    vep_cache   = file(params.vep_cache, checkIfExists: true)
    revel       = file(params.revel,     checkIfExists: true)
    revel_tbi   = file(params.revel + '.tbi', checkIfExists: true)

    // one item, labelled like a sample: name 'clinvar_expert', "caller" 'clinvar'
    clinvar_ch = channel.of(tuple('clinvar_expert', 'clinvar', clinvar_vcf, clinvar_tbi))

    // 1. split multi-allelic sites and left-align indels (same module as for HG002)
    BCFTOOLS_NORM(clinvar_ch, ref_dir)

    // 2. annotate with VEP 116 + REVEL, ClinVar fields excluded (same module as for HG002)
    VEP(BCFTOOLS_NORM.out.vcf, ref_dir, vep_cache, revel, revel_tbi)
}

