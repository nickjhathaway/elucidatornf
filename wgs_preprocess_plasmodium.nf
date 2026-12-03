#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
    Species-aware WGS preprocess for Plasmodium, including co-infections.

    fastp → host filter (minimap2 + bwa against two host genomes, normally the combined
    all-species ones) → species screen of the host-depleted reads (or --species_calls) →
    co-infected samples' pairs assigned to species by species-level alignment score
    (elucidator BamAssignPairsBySpecies, no MAPQ) → each called species' pairs mapped to its
    reference with markdup, published under <outdir>/<species>/.
    See docs/design/plasmodium_species_screen.md (Stages B and C).
*/

include { RUN_WGS_PREPROCESS_PLASMODIUM } from './subworkflows/local/WGS/run_wgs_preprocess_plasmodium.nf'


workflow {

main:
    def required = [
        'input_fastq_dir', 'outdir',
        'wgs_host1_filter_genome_fasta_fnp', 'wgs_host1_filter_contigs_fnp',
        'wgs_host2_filter_genome_fasta_fnp', 'wgs_host2_filter_contigs_fnp',
        'plasmodium_species_table', 'species_separation_genome_fasta_fnp', 'species_separation_contig_labels_fnp']
    def missing = required.findAll { name -> params[name] == null }
    if (params.species_calls == null && params.species_screen_db_dir == null) {
        missing << 'species_screen_db_dir (or species_calls)'
    }
    if (missing) {
        error "flags ${missing.collect { name -> '--' + name }.join(', ')} must be specified!"
    }
    if (!((params.wgs_separate_species as String) in ['auto', 'always', 'never'])) {
        error "--wgs_separate_species must be auto, always or never, not ${params.wgs_separate_species}"
    }
    if (!((params.species_ambiguous_to as String) in ['most_abundant', 'primary', 'none'])) {
        error "--species_ambiguous_to must be most_abundant, primary or none, not ${params.species_ambiguous_to}"
    }

    // species -> final reference
    def species_refs = [:]
    file(params.plasmodium_species_table as String, checkIfExists: true)
        .splitCsv(header: true, sep: '\t')
        .each { row ->
            if (row.species == null || row.final_genome_fasta == null) {
                error "--plasmodium_species_table needs the columns species and final_genome_fasta"
            }
            species_refs[row.species as String] = file(row.final_genome_fasta as String, checkIfExists: true)
        }

    def db_dir = file('NO_SCREEN_DB')
    if (params.species_calls == null) {
        db_dir = file(params.species_screen_db_dir as String, checkIfExists: true)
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
        file(params.wgs_host1_filter_genome_fasta_fnp as String, checkIfExists: true),
        file(params.wgs_host1_filter_contigs_fnp as String, checkIfExists: true),
        file(params.wgs_host2_filter_genome_fasta_fnp as String, checkIfExists: true),
        file(params.wgs_host2_filter_contigs_fnp as String, checkIfExists: true),
        species_refs,
        file(params.species_separation_genome_fasta_fnp as String, checkIfExists: true),
        file(params.species_separation_contig_labels_fnp as String, checkIfExists: true),
        db_dir)
}
