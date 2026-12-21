#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include { SETUP_PLASMODIUM_GENOMES } from './subworkflows/local/plasmodium_genomes.nf'
include { ILLUMINA_AMPLICON_CLUSTERING } from './subworkflows/local/SeekDeep/SeekDeep_Illumina_Clustering.nf'

workflow {

main:

    if (params.containsKey('amplicon_clustering_pop_clustering_extra_args')) {
        error "--amplicon_clustering_pop_clustering_extra_args was split into --illumina_clustering_pop_clustering_extra_args and --nanopore_clustering_pop_clustering_extra_args, use the one for this workflow"
    }

    //
    // Required params (for presence / non-blank checks only)
    //
    def required_params = [
        input_fastq_dir   : '--input_fastq_dir',
        primers_fnp       : '--primers_fnp',
        outdir            : '--outdir',
    ]
    def download_genomes = PlasmodiumGenomes.enabled(params)
    if (download_genomes && params.genome_ref_dir) {
        error "give one of --genome_ref_dir and --download_plasmodium_genomes, not both"
    }
    if (!download_genomes && !params.genome_ref_dir) {
        required_params.genome_dir = '--genome_dir (or --genome_ref_dir with --species)'
        required_params.gff_dir = '--gff_dir (or --genome_ref_dir with --species)'
    }

    def missing = required_params.findAll { key, _flag ->
        if (params[key] == null) return true
        def s = params[key].toString().trim()
        return s == ""
    }

    if (!missing.isEmpty()) {
        def missing_list = missing.collect {it -> it.value }.join('\n  ')
        error """
Input validation failed:

  Missing required parameters or blank values:
  ${missing_list}

Please provide non-empty values and re-run.
"""
    }

    def genomes_ready = channel.value(true)
    if (download_genomes) {
        def genomes_root = PlasmodiumGenomes.rootDir(params)
        if (params.genome_dir || params.gff_dir) {
            log.warn "--genome_dir and --gff_dir are ignored with --download_plasmodium_genomes, using ${genomes_root}"
        }
        SETUP_PLASMODIUM_GENOMES(genomes_root, params.plasmodium_genomes_version)
        genomes_ready = SETUP_PLASMODIUM_GENOMES.out.ready
    }

    //
    // The genomes, gffs and drug resistance positions from --genome_ref_dir and --species, the downloaded genomes or the
    // individual flags (see lib/GenomeRefs.groovy), after the download so its files are there
    //
    def genome_refs = GenomeRefs.resolve(params)

    //
    // Hand off to subworkflow — it can do the file()/existence checks
    //
    ILLUMINA_AMPLICON_CLUSTERING(
        params.input_fastq_dir,
        params.primers_fnp,
        genome_refs,
        genomes_ready,
        params.nanopore_primers_errors_allowed,
        params.illumina_clustering_paired_end_length,
        params.meta_fnp,
        params.outdir
    )
}
