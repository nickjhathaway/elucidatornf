#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
    WGS preprocessing for one species, named rather than worked out.

    fastp trimming, then the two host filter passes (minimap2 then bwa against each filter
    genome, keeping everything that is not on the genome's listed host contigs), then what
    survives is mapped to a single reference with markdup. The filter genomes of the
    resource package hold all six Plasmodium species, so the parasite half competes for
    reads and nothing up to the final mapping is species specific: --species only picks the
    reference the reads end up on.

    For samples whose species is not known, or that may hold more than one, use
    wgs_preprocess_plasmodium.nf, which screens each sample and maps each species' reads to
    its own reference.
*/

include {RUN_WGS_PREPROCESS_ONE_SPECIES} from './subworkflows/local/WGS/run_wgs_preprocess_one_species.nf'


workflow {

main:
    // each reference file from its own flag, else from --plasmodium_resource_dir
    def resources = PlasmodiumResources.resolve(params, { path -> file(path) })
    if (resources.errors) {
        error "--plasmodium_resource_dir is not usable:\n  ${resources.errors.join('\n  ')}"
    }
    def ref_files = resources.files

    // the one reference the reads are mapped to. A resource directory names the reference of each
    // species it covers, so --species has to say which of them this run is about.
    def species = params.species == null ? null : params.species.toString().tokenize(',')[0].trim()
    def final_genome = PlasmodiumResources.finalGenome(ref_files, species, { path -> file(path) })
    if (final_genome.errors) {
        error final_genome.errors.join('\n  ')
    }

    def missing = ['input_fastq_dir', 'outdir'].findAll { name -> params[name] == null }
    missing += [
        'wgs_host1_filter_genome_fasta_fnp', 'wgs_host1_filter_contigs_fnp',
        'wgs_host2_filter_genome_fasta_fnp', 'wgs_host2_filter_contigs_fnp']
        .findAll { name -> ref_files[name] == null }
    if (final_genome.path == null) {
        missing << 'wgs_final_genome_fasta_fnp'
    }
    if (missing) {
        error "flags ${missing.collect { name -> '--' + name }.join(', ')} must be specified! --plasmodium_resource_dir gives all the reference files"
    }
    if (ref_files.wgs_final_genome_fasta_fnp == null) {
        log.info "mapping ${species} reads to ${final_genome.path}, from ${ref_files.plasmodium_species_table}"
    }

    // Create output directory if not exists and overwrite if it does
    def results_dir_obj = file(params.outdir)
    if (!results_dir_obj.exists()){
        results_dir_obj.mkdirs()
    }

    RUN_WGS_PREPROCESS_ONE_SPECIES(file(params.input_fastq_dir),
     file(params.outdir),
     file(ref_files.wgs_host1_filter_genome_fasta_fnp),
     file(ref_files.wgs_host1_filter_contigs_fnp),
     file(ref_files.wgs_host2_filter_genome_fasta_fnp),
     file(ref_files.wgs_host2_filter_contigs_fnp),
     file(final_genome.path)
     )
}

