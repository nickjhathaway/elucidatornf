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
    See docs/design/plasmodium_species_screen.md (Stages B and C).
*/

include { RUN_WGS_PREPROCESS_PLASMODIUM } from './subworkflows/local/WGS/run_wgs_preprocess_plasmodium.nf'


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
        'plasmodium_species_table', 'species_separation_genome_fasta_fnp', 'species_separation_contig_labels_fnp']
        .findAll { name -> ref_files[name] == null }
    if (params.species_calls == null && ref_files.species_screen_db_dir == null) {
        missing << 'species_screen_db_dir (or species_calls)'
    }
    if (missing) {
        error "flags ${missing.collect { name -> '--' + name }.join(', ')} must be specified! --plasmodium_resource_dir gives all the reference files"
    }
    // the second host genome: on unless turned off, and then both of its flags are required. A CLI --flag
    // arrives as a string, so compare on the rendered value.
    def run_host2 = "${params.wgs_host2_filter}".toBoolean()
    def host2_fasta = file('NO_HOST2_FILTER')
    def host2_contigs = file('NO_HOST2_FILTER_CONTIGS')
    if (run_host2) {
        def host2_missing = ['wgs_host2_filter_genome_fasta_fnp', 'wgs_host2_filter_contigs_fnp']
            .findAll { name -> ref_files[name] == null }
        if (host2_missing) {
            error "flags ${host2_missing.collect { name -> '--' + name }.join(', ')} must be specified when --wgs_host2_filter is on; --plasmodium_resource_dir gives them, or pass --wgs_host2_filter false to run the host1 pass alone"
        }
        host2_fasta = file(ref_files.wgs_host2_filter_genome_fasta_fnp, checkIfExists: true)
        host2_contigs = file(ref_files.wgs_host2_filter_contigs_fnp, checkIfExists: true)
    }

    if (!((params.wgs_separate_species as String) in ['auto', 'always', 'never'])) {
        error "--wgs_separate_species must be auto, always or never, not ${params.wgs_separate_species}"
    }
    if (!((params.species_ambiguous_to as String) in ['most_abundant', 'primary', 'none'])) {
        error "--species_ambiguous_to must be most_abundant, primary or none, not ${params.species_ambiguous_to}"
    }

    // species -> final reference
    def species_refs = PlasmodiumResources
        .speciesRefs(file(ref_files.plasmodium_species_table, checkIfExists: true))
        .collectEntries { species, fasta -> [species, file(fasta, checkIfExists: true)] }

    // residual-host removal after the contaminant filter: on unless turned off, and then its genome and
    // contig labels are required. A CLI --flag arrives as a string, so compare on the rendered value.
    def run_host_residual_filter = "${params.wgs_host_residual_filter}".toBoolean()
    def host_residual_fasta = file('NO_HOST_RESIDUAL_FILTER')
    def host_residual_labels = file('NO_HOST_RESIDUAL_FILTER_LABELS')
    if (run_host_residual_filter) {
        def host_residual_missing = ['wgs_host_residual_filter_genome_fasta_fnp', 'wgs_host_residual_filter_contig_labels_fnp']
            .findAll { name -> ref_files[name] == null }
        if (host_residual_missing) {
            error "flags ${host_residual_missing.collect { name -> '--' + name }.join(', ')} must be specified when --wgs_host_residual_filter is on; --plasmodium_resource_dir gives them, or pass --wgs_host_residual_filter false"
        }
        host_residual_fasta = file(ref_files.wgs_host_residual_filter_genome_fasta_fnp)
        host_residual_labels = file(ref_files.wgs_host_residual_filter_contig_labels_fnp)
        // a packaged directory names these but does not ship them: both halves are already shipped separately, so
        // make_host_residual_genome.sh joins them after download rather than the package carrying a third copy
        def host_residual_absent = [host_residual_fasta, host_residual_labels].findAll { f -> !f.exists() }
        if (host_residual_absent) {
            error "the residual-host filter genome is not built yet (${host_residual_absent.join(', ')}). Build it with make_host_residual_genome.sh --separation <wgs_resources/separation_genome/*.fasta> --separation-labels <its labels> --host <unmasked host genome, e.g. the reference tree's host/T2T-CHM13v2.0.fasta from the human archive>, or pass --wgs_host_residual_filter false"
        }
        ['amb', 'ann', 'bwt', 'pac', 'sa'].each { ext ->
            if (!file("${host_residual_fasta}.${ext}").exists()) {
                error "--wgs_host_residual_filter_genome_fasta_fnp needs its bwa index (${host_residual_fasta}.${ext}); make_host_residual_genome.sh builds it unless it was run with --no-index"
            }
        }
    }

    // the contaminant filter (its .mmi and bwa index beside it) and its contaminant contig list: on unless
    // turned off, and then both are required. Mycoplasma is not in the host filter genomes, so this is the
    // only pass that removes it. A CLI --flag arrives as a string, so compare on the rendered value.
    def run_contam_filter = "${params.wgs_contam_filter}".toBoolean()
    def contam_fasta = file('NO_CONTAM_FILTER')
    def contam_contigs = file('NO_CONTAM_FILTER_CONTIGS')
    if (run_contam_filter) {
        def contam_missing = ['wgs_contam_filter_genome_fasta_fnp', 'wgs_contam_filter_contigs_fnp']
            .findAll { name -> ref_files[name] == null }
        if (contam_missing) {
            error "flags ${contam_missing.collect { name -> '--' + name }.join(', ')} must be specified when --wgs_contam_filter is on; --plasmodium_resource_dir gives them, or pass --wgs_contam_filter false"
        }
        contam_fasta = file(ref_files.wgs_contam_filter_genome_fasta_fnp, checkIfExists: true)
        contam_contigs = file(ref_files.wgs_contam_filter_contigs_fnp, checkIfExists: true)
        def contam_mmi = (contam_fasta.toString()).replaceFirst(/\.(fa|fasta|fna)(\.gz)?$/, '.mmi')
        if (!file(contam_mmi).exists()) {
            error "--wgs_contam_filter_genome_fasta_fnp needs its minimap2 index ${contam_mmi}"
        }
        ['amb', 'ann', 'bwt', 'pac', 'sa'].each { ext ->
            if (!file("${contam_fasta}.${ext}").exists()) {
                error "--wgs_contam_filter_genome_fasta_fnp needs its bwa index (${contam_fasta}.${ext})"
            }
        }
    }

    def db_dir = file('NO_SCREEN_DB')
    if (params.species_calls == null) {
        db_dir = file(ref_files.species_screen_db_dir, checkIfExists: true)
        ['uniqueKmers.tsv.gz', 'breadthKmers_core.tsv.gz', 'matrix.tsv', 'genomeSizes.tsv'].each { name ->
            if (!file("${db_dir}/${name}").exists()) {
                error "--species_screen_db_dir ${db_dir} has no ${name}"
            }
        }
    }

    file(params.outdir as String).mkdirs()

    RUN_WGS_PREPROCESS_PLASMODIUM(
        file(params.input_fastq_dir as String),
        params.outdir as String,
        file(ref_files.wgs_host1_filter_genome_fasta_fnp, checkIfExists: true),
        file(ref_files.wgs_host1_filter_contigs_fnp, checkIfExists: true),
        host2_fasta,
        host2_contigs,
        species_refs,
        file(ref_files.species_separation_genome_fasta_fnp, checkIfExists: true),
        file(ref_files.species_separation_contig_labels_fnp, checkIfExists: true),
        db_dir,
        contam_fasta,
        contam_contigs,
        host_residual_fasta,
        host_residual_labels)
}
