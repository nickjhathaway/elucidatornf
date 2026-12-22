#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
    Host read depletion only.

    Runs the host-filter chain from wgs_preprocess_one_species.nf (minimap2 + bwa against each of
    two host genomes) without fastp trimming and without the final mapping to a parasite
    reference, so the output is the input data with host reads removed and nothing else
    changed. No parasite reference is read at all, which is why this one needs no --species.
    Any read whose mate got filtered off is discarded so the output stays strictly paired end.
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
    missing += [
        'wgs_host1_filter_genome_fasta_fnp', 'wgs_host1_filter_contigs_fnp',
        'wgs_host2_filter_genome_fasta_fnp', 'wgs_host2_filter_contigs_fnp']
        .findAll { name -> ref_files[name] == null }
    if (missing) {
        error "flags ${missing.collect { name -> '--' + name }.join(', ')} must be specified! --plasmodium_resource_dir gives all the reference files"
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
     file(ref_files.wgs_host2_filter_genome_fasta_fnp),
     file(ref_files.wgs_host2_filter_contigs_fnp)
     )
}
