#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
    Species-aware WGS preprocess for Plasmodium, including co-infections.

    fastp → optional reagent-contaminant/mycoplasma filter (minimap2 against parasites +
    contaminants) → host filter (minimap2 + bwa against one or two host genomes, normally the
    combined all-species ones) → the contaminant filter's bwa pass on what the host filter
    left unplaced → residual-host removal
    (parasite vs the unmasked host by the same relative test, every sample) → species screen of the
    cleaned reads (or --species_calls) →
    co-infected samples' pairs assigned to species by species-level alignment score
    (elucidator BamAssignPairsBySpecies, no MAPQ) → each called species' pairs mapped to its
    reference with markdup, published under <outdir>/<species>/.
*/

include { RUN_WGS_PREPROCESS_PLASMODIUM } from './subworkflows/local/WGS/run_wgs_preprocess_plasmodium.nf'


workflow {

main:
    def missing = ['input_fastq_dir', 'outdir'].findAll { name -> params[name] == null }
    if (missing) {
        error "flags ${missing.collect { name -> '--' + name }.join(', ')} must be specified!"
    }

    // the reference files this run needs, each from its own flag, else from --plasmodium_resource_dir
    def wanted = WgsFilterRefs.wanted(params) +
        ['species_separation_genome_fasta_fnp', 'species_separation_contig_labels_fnp', 'plasmodium_species_table'] +
        (params.species_calls == null ? ['species_screen_db_dir'] : [])
    def resources = PlasmodiumResources.resolve(params, wanted, { path -> file(path) })
    def ref_files = resources.files
    def ref_errors = FastqPairInput.errors(params.input_fastq_dir, { path -> file(path) }) + resources.errors

    // species -> final reference
    def species_table = ref_files.plasmodium_species_table
    def species_refs = [:]
    if (species_table != null && file(species_table).exists()) {
        def fastas = PlasmodiumResources.speciesRefs(file(species_table))
        ref_errors += PlasmodiumResources.speciesRefProblems(fastas, species_table, params, { path -> file(path) })
        species_refs = fastas.collectEntries { species, fasta -> [species, file(fasta)] }
    }
    if (params.species_calls != null && !file(params.species_calls).exists()) {
        ref_errors << "--species_calls does not exist: ${params.species_calls}"
    }
    if (ref_errors) {
        error "Problems with the input files:\n  - ${ref_errors.join('\n  - ')}"
    }

    // the optional passes of the filter chain: the second host genome, the reagent contaminant/mycoplasma
    // filter and residual-host removal
    def opt = WgsFilterRefs.resolve(params, ref_files, { path -> file(path) })

    if (!((params.wgs_separate_species as String) in ['auto', 'always', 'never'])) {
        error "--wgs_separate_species must be auto, always or never, not ${params.wgs_separate_species}"
    }
    if (!((params.species_ambiguous_to as String) in ['most_abundant', 'primary', 'none'])) {
        error "--species_ambiguous_to must be most_abundant, primary or none, not ${params.species_ambiguous_to}"
    }

    def db_dir = file(params.species_calls == null ? ref_files.species_screen_db_dir : 'NO_SCREEN_DB')

    file(params.outdir as String).mkdirs()

    RUN_WGS_PREPROCESS_PLASMODIUM(
        file(params.input_fastq_dir as String),
        params.outdir as String,
        file(ref_files.wgs_host1_filter_genome_fasta_fnp),
        file(ref_files.wgs_host1_filter_contigs_fnp),
        opt.host2_fasta,
        opt.host2_contigs,
        species_refs,
        file(ref_files.species_separation_genome_fasta_fnp),
        file(ref_files.species_separation_contig_labels_fnp),
        db_dir,
        opt.contam_fasta,
        opt.contam_contigs,
        opt.residual_fasta,
        opt.residual_labels)
}
