#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
    Plasmodium species screen.

    Per sample: a random subsample of read pairs, trimmed with the WGS preprocess fastp
    settings, screened against the species k-mer database (elucidator
    countingUniqKmersFromSetsBestSet with core-k-mer breadth). One elucidator
    speciesScreenCall over all samples then corrects the counts for each species'
    assignment rate and calls minor species (present / localized / trace).
*/

include { FASTP_TRIM } from './modules/local/run_fastp_pf_wgs'
include { SPECIES_SCREEN_SUBSAMPLE; SPECIES_SCREEN_COUNT; SPECIES_SCREEN_CALL } from './modules/local/species_screen'
include { CHECK_FASTP_FAILURES } from './subworkflows/local/WGS/check_fastp_failures'


workflow {

main:
    def missing = ['input_fastq_dir', 'outdir'].findAll { name -> params[name] == null }
    if (missing) {
        error "flags ${missing.collect { name -> '--' + name }.join(', ')} must be specified!"
    }

    // the k-mer database from its own flag, else from --plasmodium_resource_dir
    def resources = PlasmodiumResources.resolve(params, ['species_screen_db_dir'], { path -> file(path) })
    def ref_errors = FastqPairInput.errors(params.input_fastq_dir, { path -> file(path) }) + resources.errors
    if (ref_errors) {
        error "Problems with the input files:\n  - ${ref_errors.join('\n  - ')}"
    }
    def db_dir = file(resources.files.species_screen_db_dir)

    // publish dirs are strings: a Path held in a val is hashed by mtime, which publishing changes, so -resume would rerun
    def outdir = params.outdir as String
    def fastp_dir = "${outdir}/fastp_info"
    def counts_dir = "${outdir}/counts"
    file(fastp_dir).mkdirs()
    file(counts_dir).mkdirs()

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

    reads_ch = channel
        .fromFilePairs("${params.input_fastq_dir}/*_{R,}{1,2}*.{fq,fastq}.gz", flat: true)
        .filter { sid, _r1, _r2 -> keep_set == null || keep_set.contains(sid) }
        .map { sid, r1, r2 -> tuple(rename_map.get(sid, sid), [r1, r2]) }

    def n_pairs = params.species_screen_read_pairs as long
    screen_reads_ch = n_pairs > 0
        ? SPECIES_SCREEN_SUBSAMPLE(reads_ch, n_pairs, params.species_screen_seed)
        : reads_ch

    fastp_ch = FASTP_TRIM(screen_reads_ch.map { sid, reads -> tuple(sid, reads, fastp_dir) })
    CHECK_FASTP_FAILURES(screen_reads_ch.map { r -> r[0] }, fastp_ch.trimmed.map { r -> r[0] }, fastp_dir)

    counts = SPECIES_SCREEN_COUNT(
        fastp_ch.trimmed.map { sid, r1, r2, _json -> tuple(sid, r1, r2) },
        db_dir,
        counts_dir)

    // one table each for all samples, so the call step stages two files however many samples there are
    counts_table = counts.tab
        .map { _sid, tab -> tab }
        .collectFile(name: 'species_screen_counts.tsv', keepHeader: true, skip: 1, sort: { f -> f.name }, storeDir: outdir)
    read_lengths = counts.read_length
        .map { _sid, len -> len }
        .collectFile(name: 'species_screen_read_lengths.tsv', seed: "sample\treadLength\n", sort: { f -> f.name }, storeDir: outdir)

    SPECIES_SCREEN_CALL(counts_table, read_lengths, db_dir, outdir)
}
