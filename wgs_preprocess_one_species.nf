#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
    WGS preprocessing for one species, named rather than worked out.

    The same filter chain as wgs_preprocess_plasmodium.nf -- fastp, then the reagent
    contaminant/mycoplasma filter around the host passes (minimap2 then bwa against each filter
    genome, keeping everything that is not on the genome's listed host contigs), then residual-host
    removal -- and then what survives is mapped to a single reference with markdup. The filter
    genomes of the reference tree hold all six Plasmodium species, so the parasite half competes
    for reads and nothing up to the final mapping is species specific: --species only picks the
    reference the reads end up on.

    A library split over several lanes is one sample with --wgs_merge_same_sample_inputs.

    For samples whose species is not known, or that may hold more than one, use
    wgs_preprocess_plasmodium.nf, which screens each sample and maps each species' reads to
    its own reference.
*/

include {RUN_WGS_PREPROCESS_ONE_SPECIES} from './subworkflows/local/WGS/run_wgs_preprocess_one_species.nf'


workflow {

main:
    def missing = ['input_fastq_dir', 'outdir'].findAll { name -> params[name] == null }
    if (missing) {
        error "flags ${missing.collect { name -> '--' + name }.join(', ')} must be specified!"
    }

    // the reference files this run needs, each from its own flag, else from --plasmodium_resource_dir
    // The one reference the reads are mapped to: its own flag, else the --species row of the species table
    // (a resource directory covers several species, so --species has to say which of them this run is about)
    def from_table = params.wgs_final_genome_fasta_fnp == null &&
        (params.plasmodium_resource_dir != null || params.plasmodium_species_table != null)
    def wanted = WgsFilterRefs.wanted(params) + [from_table ? 'plasmodium_species_table' : 'wgs_final_genome_fasta_fnp']
    def resources = PlasmodiumResources.resolve(params, wanted, { path -> file(path) })
    def ref_files = resources.files
    def species = params.species == null ? null : params.species.toString().tokenize(',')[0].trim()
    def final_genome = PlasmodiumResources.finalGenome(ref_files, species, { path -> file(path) })
    def ref_errors = FastqPairInput.errors(params.input_fastq_dir, { path -> file(path) }) + resources.errors + final_genome.errors
    if (from_table && final_genome.path != null) {
        ref_errors += PlasmodiumResources.speciesRefProblems(
            [(species): final_genome.path], ref_files.plasmodium_species_table, params, { path -> file(path) })
    }
    if (ref_errors) {
        error "Problems with the input files:\n  - ${ref_errors.join('\n  - ')}"
    }

    // the optional passes: the second host genome, the contaminant filter and residual-host removal
    def opt = WgsFilterRefs.resolve(params, ref_files, { path -> file(path) })
    if (from_table) {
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
     opt.host2_fasta,
     opt.host2_contigs,
     file(final_genome.path),
     opt.contam_fasta,
     opt.contam_contigs,
     opt.residual_fasta,
     opt.residual_labels
     )
}

