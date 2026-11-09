// HerediScan pipeline: read QC (Part 4), alignment (Part 5), duplicates and coverage (Parts 6-7)

// bring in the tools from the modules folder
include { FASTQC                       } from './modules/fastqc'
include { FASTP                        } from './modules/fastp'
include { BWA_MEM                      } from './modules/bwa_mem'
include { SAMTOOLS_FLAGSTAT            } from './modules/samtools_flagstat'
include { GATK_MARKDUPLICATES          } from './modules/gatk_markduplicates'
include { GATK_HAPLOTYPECALLER         } from './modules/gatk_haplotypecaller'   // NEW
include { DEEPVARIANT                  } from './modules/deepvariant'            // NEW
include { BCFTOOLS_HARDFILTER          } from './modules/bcftools_hardfilter'    // NEW
include { BCFTOOLS_NORM                } from './modules/bcftools_norm'          // NEW
include { HAPPY                        } from './modules/happy'                  // NEW
include { VEP                          } from './modules/vep'                    // NEW
include { MOSDEPTH as MOSDEPTH_GENES   } from './modules/mosdepth'   // NEW: same module, used for genes
include { MOSDEPTH as MOSDEPTH_EXONS   } from './modules/mosdepth'   // NEW: ...and again for exons
include { MULTIQC                      } from './modules/multiqc'

workflow {
    // inputs: read pair(s), reference genome folder, gene panel, exon panel
    reads_ch  = channel.fromFilePairs(params.reads, checkIfExists: true)
    ref_dir   = file(params.ref_dir,   checkIfExists: true)
    panel_bed = file(params.panel_bed, checkIfExists: true)
    exon_bed  = file(params.exon_bed,  checkIfExists: true)                // NEW

    vep_cache = file(params.vep_cache, checkIfExists: true)                // NEW
    revel     = file(params.revel,     checkIfExists: true)                // NEW
    revel_tbi = file(params.revel + '.tbi', checkIfExists: true)           // NEW: REVEL's index

    // 1. quality check of the raw reads
    FASTQC(reads_ch)

    // 2. trim adapters and low-quality ends
    FASTP(reads_ch)

    // 3. align the cleaned reads to GRCh38, then sort and index
    BWA_MEM(FASTP.out.reads, ref_dir)

    // 4. count mapped reads (mapping rate)
    SAMTOOLS_FLAGSTAT(BWA_MEM.out.bam)

    // 5. flag duplicate reads
    GATK_MARKDUPLICATES(BWA_MEM.out.bam)

    // 6. coverage per gene and per exon, using the duplicate-marked BAM
    MOSDEPTH_GENES(GATK_MARKDUPLICATES.out.bam, panel_bed, 'genes')        // NEW
    MOSDEPTH_EXONS(GATK_MARKDUPLICATES.out.bam, exon_bed,  'exons')        // NEW

     // 7. find variants (SNVs and small indels) across the six gene spans, with two callers
    GATK_HAPLOTYPECALLER(GATK_MARKDUPLICATES.out.bam, ref_dir, panel_bed)  // NEW
    DEEPVARIANT(GATK_MARKDUPLICATES.out.bam, ref_dir, panel_bed)           // NEW

    // 8. clean the calls: hard filters for GATK, then PASS-only + normalise for both callers
    BCFTOOLS_HARDFILTER(GATK_HAPLOTYPECALLER.out.vcf)                      // NEW
    calls_ch = BCFTOOLS_HARDFILTER.out.vcf
        .map { sample, vcf, tbi -> tuple(sample, 'hc', vcf, tbi) }         // NEW: label GATK calls 'hc'
        .mix( DEEPVARIANT.out.vcf
            .map { sample, vcf, tbi -> tuple(sample, 'dv', vcf, tbi) } )   // NEW: label DeepVariant calls 'dv'
    BCFTOOLS_NORM(calls_ch, ref_dir)                                        // NEW: runs once per caller

    // 9. OPTIONAL: accuracy of each caller against a truth set (e.g. GIAB HG002 for validation).
    //    Runs only when --truth_vcf and --truth_bed are given; for other samples there is no truth to compare with.
    if (params.truth_vcf) {
        if (!params.truth_bed) {
            error("--truth_vcf was given without --truth_bed: give both, or neither")
        }
        truth_vcf = file(params.truth_vcf, checkIfExists: true)
        truth_tbi = file(params.truth_vcf + '.tbi', checkIfExists: true)   // the truth set's index
        truth_bed = file(params.truth_bed, checkIfExists: true)
        HAPPY(BCFTOOLS_NORM.out.vcf, truth_vcf, truth_tbi, truth_bed, ref_dir)   // runs once per caller
    } else {
        log.info("No truth set given: benchmarking with hap.py is skipped")
    }

    // 10. annotate each caller's clean calls (gene, effect, HGVS, gnomAD, REVEL)
    VEP(BCFTOOLS_NORM.out.vcf, ref_dir, vep_cache, revel, revel_tbi)        // NEW

    // 11. collect all results and build one combined report
    qc_files = FASTQC.out.zip
        .mix(FASTP.out.json,
             SAMTOOLS_FLAGSTAT.out.flagstat,
             GATK_MARKDUPLICATES.out.metrics,
             MOSDEPTH_GENES.out.qc,
             MOSDEPTH_EXONS.out.qc)
        .collect()
    MULTIQC(qc_files)
}

