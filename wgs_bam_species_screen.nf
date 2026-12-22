#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
    Plasmodium species screen of BAMs from the single-species WGS pipelines
    (wgs_preprocess_one_species.nf, wgs_host_depletion.nf), to find samples that need
    wgs_preprocess_plasmodium.nf.

    Per BAM: pairs with both mates aligned to Pf3D7 within --bam_screen_max_divergence are
    counted as Pf, and pairs on an organelle contig are only counted. Every other pair
    (unmapped, one mate unmapped, or divergent) is screened against the species k-mer
    database. Both steps are elucidator: bamSpeciesScreenExtract splits the pairs, and
    speciesScreenCall --bamScreenStats adds the Pf-like pairs back to the counts as Pf pairs,
    so shares are of the whole sample, and writes the reprocess row.
    See docs/design/plasmodium_species_screen.md (Stage D).
*/

include { SPECIES_SCREEN_COUNT } from './modules/local/species_screen'
include { BAM_SCREEN_EXTRACT; BAM_SCREEN_CALL } from './modules/local/bam_species_screen'


workflow {

main:
    // the k-mer database from its own flag, else from --plasmodium_resource_dir
    def resources = PlasmodiumResources.resolve(params, { path -> file(path) })
    if (resources.errors) {
        error "--plasmodium_resource_dir is not usable:\n  ${resources.errors.join('\n  ')}"
    }
    def db_dir_name = resources.files.species_screen_db_dir
    if (params.bam_screen_input == null || params.outdir == null || db_dir_name == null) {
        error "flags '--bam_screen_input', '--outdir' and '--species_screen_db_dir' (or '--plasmodium_resource_dir') must be specified!"
    }
    def db_dir = file(db_dir_name, checkIfExists: true)
    ['uniqueKmers.tsv.gz', 'breadthKmers_core.tsv.gz', 'matrix.tsv', 'genomeSizes.tsv'].each { name ->
        if (!file("${db_dir}/${name}").exists()) {
            error "--species_screen_db_dir ${db_dir} has no ${name}"
        }
    }

    // publish dirs are strings: a Path held in a val is hashed by mtime, which publishing changes, so -resume would rerun
    def outdir = params.outdir as String
    def counts_dir = "${outdir}/counts"
    def samples_dir = "${outdir}/samples"
    file(counts_dir).mkdirs()
    file(samples_dir).mkdirs()
    // written only when a sample fails, so drop one left by an earlier run
    file("${outdir}/bam_species_screen_failed.txt").delete()

    def rename_map = SampleRename.loadRenameKey(params.wgs_rename_tsv)
    def keep_set = null
    if (params.wgs_samples_keep_file) {
        keep_set = new HashSet<String>()
        new File(params.wgs_samples_keep_file as String).eachLine { line ->
            def s = line.trim()
            if (s && !s.startsWith('#')) {
                keep_set.add(s)
            }
        }
    }

    // a directory of BAMs, or a glob
    def input = params.bam_screen_input as String
    def bam_glob = (input.contains('*') || input.endsWith('.bam')) ? input : "${input}/*.bam"
    bams_ch = channel
        .fromPath(bam_glob, checkIfExists: true)
        .map { bam ->
            def sid = bam.name.replaceFirst(/(\.sorted)?\.bam$/, '')
            def bai = file("${bam}.bai")
            if (!bai.exists()) {
                bai = file(bam.toString().replaceFirst(/\.bam$/, '.bai'))
            }
            if (!bai.exists()) {
                error "no index for ${bam} (expected ${bam}.bai)"
            }
            tuple(sid, bam, bai)
        }
        .filter { sid, _bam, _bai -> keep_set == null || keep_set.contains(sid) }
        .map { sid, bam, bai -> tuple(rename_map.get(sid, sid), bam, bai) }

    extracted = BAM_SCREEN_EXTRACT(
        bams_ch,
        params.bam_screen_max_divergence,
        params.bam_screen_max_pairs,
        params.species_screen_seed,
        params.bam_screen_organelle_contigs)

    counts = SPECIES_SCREEN_COUNT(extracted.reads, db_dir, counts_dir)

    called = BAM_SCREEN_CALL(
        counts.tab.join(extracted.stats),
        db_dir,
        samples_dir)

    // samples whose extraction failed (BAM_SCREEN_EXTRACT ignores a second failure)
    failed = bams_ch
        .map { sid, _bam, _bai -> tuple(sid, sid) }
        .join(extracted.stats.map { sid, _stats -> tuple(sid, true) }, remainder: true)
        .filter { _sid, _name, ok -> ok == null }
        .map { sid, _name, _ok -> sid }
    failed.subscribe { sid -> log.warn "${sid}: BAM could not be read, not screened (listed in bam_species_screen_failed.txt)" }
    failed.collectFile(name: 'bam_species_screen_failed.txt', newLine: true, sort: true, storeDir: outdir)

    // one table each for all samples
    called.summary
        .map { _sid, row -> row }
        .collectFile(name: 'bam_species_screen.tsv', keepHeader: true, skip: 1, sort: { f -> f.name }, storeDir: outdir)
    called.species
        .map { _sid, tab -> tab }
        .collectFile(name: 'bam_species_screen_species.tsv', keepHeader: true, skip: 1, sort: { f -> f.name }, storeDir: outdir)
    called.calls
        .map { _sid, tab -> tab }
        .collectFile(name: 'bam_species_screen_calls.tsv', keepHeader: true, skip: 1, sort: { f -> f.name }, storeDir: outdir)
    extracted.stats
        .map { _sid, stats -> stats }
        .collectFile(name: 'bam_species_screen_pairs.tsv', keepHeader: true, skip: 1, sort: { f -> f.name }, storeDir: outdir)
}
