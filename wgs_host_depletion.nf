#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
    Host read depletion only.

    Runs the filter chain from wgs_preprocess_one_species.nf -- the reagent contaminant/mycoplasma
    filter around the host passes (minimap2 + bwa against each host genome), then residual-host
    removal -- without fastp trimming and without the final mapping to a parasite reference, so the
    output is the input data with host, contaminant and residual-host reads removed and nothing else
    changed. A surviving read keeps its sequence and quality exactly; its header comment is dropped,
    since every pass goes through a bam and SAM's QNAME stops at the first whitespace.
    No parasite reference is mapped to, which is why this one needs no --species, though the
    contaminant and residual-host genomes do carry parasite contigs so that parasite reads win
    their comparisons.
    Any read whose mate got filtered off is discarded so the output stays strictly paired end.
    A library split over several lanes is one sample with --wgs_merge_same_sample_inputs.
*/

include { RUN_WGS_HOST_DEPLETION } from './subworkflows/local/WGS/run_wgs_host_depletion.nf'


workflow {

main:
    // each reference file from its own flag, else from --plasmodium_resource_dir
    def resources = PlasmodiumResources.resolve(params, { path -> file(path) })
    if (resources.errors) {
        error "--plasmodium_resource_dir is not usable:\n  ${resources.errors.join('\n  ')}"
    }
    def ref_files = resources.files

    def missing = ['input_fastq_dir', 'outdir'].findAll { name -> params[name] == null }
    missing += ['wgs_host1_filter_genome_fasta_fnp', 'wgs_host1_filter_contigs_fnp']
        .findAll { name -> ref_files[name] == null }
    if (missing) {
        error "flags ${missing.collect { name -> '--' + name }.join(', ')} must be specified! --plasmodium_resource_dir gives all the reference files"
    }

    // the second host genome, the contaminant filter and residual-host removal: each on unless its flag
    // is off, and then its reference files are required
    def opt = WgsFilterRefs.resolve(params, ref_files, { path -> file(path) })
    if (opt.errors) {
        error opt.errors.join('\n  ')
    }

    // Create output directory if not exists and overwrite if it does
    def results_dir_obj = file(params.outdir)
    if (!results_dir_obj.exists()){
        results_dir_obj.mkdirs()
    }

    RUN_WGS_HOST_DEPLETION(file(params.input_fastq_dir),
     file(params.outdir),
     file(ref_files.wgs_host1_filter_genome_fasta_fnp),
     file(ref_files.wgs_host1_filter_contigs_fnp),
     opt.host2_fasta,
     opt.host2_contigs,
     opt.contam_fasta,
     opt.contam_contigs,
     opt.residual_fasta,
     opt.residual_labels
     )
}
