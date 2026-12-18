#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
    Species-aware WGS preprocess for Plasmodium, including co-infections.

    fastp → host filter (minimap2 + bwa against two host genomes, normally the combined
    all-species ones) → optional reagent-contaminant/mycoplasma filter (minimap2 against
    parasites + contaminants, then bwa on what it left unmapped) → species screen of the cleaned reads (or --species_calls) →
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
        'wgs_host2_filter_genome_fasta_fnp', 'wgs_host2_filter_contigs_fnp',
        'plasmodium_species_table', 'species_separation_genome_fasta_fnp', 'species_separation_contig_labels_fnp']
        .findAll { name -> ref_files[name] == null }
    if (params.species_calls == null && ref_files.species_screen_db_dir == null) {
        missing << 'species_screen_db_dir (or species_calls)'
    }
    if (missing) {
        error "flags ${missing.collect { name -> '--' + name }.join(', ')} must be specified! --plasmodium_resource_dir gives all the reference files"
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

    // both or neither: the contaminant filter genome (its .mmi and bwa index beside it) and its contaminant contig list
    def contam_fasta = file('NO_CONTAM_FILTER')
    def contam_contigs = file('NO_CONTAM_FILTER_CONTIGS')
    if ((ref_files.wgs_contam_filter_genome_fasta_fnp == null) != (ref_files.wgs_contam_filter_contigs_fnp == null)) {
        error "--wgs_contam_filter_genome_fasta_fnp and --wgs_contam_filter_contigs_fnp go together"
    }
    if (ref_files.wgs_contam_filter_genome_fasta_fnp != null) {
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
        file(ref_files.wgs_host2_filter_genome_fasta_fnp, checkIfExists: true),
        file(ref_files.wgs_host2_filter_contigs_fnp, checkIfExists: true),
        species_refs,
        file(ref_files.species_separation_genome_fasta_fnp, checkIfExists: true),
        file(ref_files.species_separation_contig_labels_fnp, checkIfExists: true),
        db_dir,
        contam_fasta,
        contam_contigs)
}
