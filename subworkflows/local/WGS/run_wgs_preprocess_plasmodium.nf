#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

/*
    Species-aware WGS preprocess: fastp, the reagent contaminant/mycoplasma filter, the host filter chain of
    wgs_preprocess_one_species.nf (normally against the combined all-species host genomes), residual-host removal, the
    species screen on the cleaned reads, species separation of co-infected samples, then each called species' pairs
    mapped to its own reference.
    See docs/design/plasmodium_species_screen.md (Stages B and C).
*/

include { FASTP_TRIM } from '../../../modules/local/run_fastp_pf_wgs'
include { MAP_BWA as HOST1_FILT_MAP_BWA } from '../../../modules/local/map_bwa'
include { MAP_BWA as HOST2_FILT_MAP_BWA } from '../../../modules/local/map_bwa'
include { MAP_MINIMAP2 as HOST1_FILT_MAP_MINIMAP2 } from '../../../modules/local/map_minimap2'
include { MAP_MINIMAP2 as HOST2_FILT_MAP_MINIMAP2 } from '../../../modules/local/map_minimap2'

include { BAM_FILTER_BY_CHROMS as HOST1_MINIMAP2_BAM_FILTER_BY_CHROMS } from '../../../modules/local/bam_filter_by_chroms'
include { BAM_FILTER_BY_CHROMS as HOST1_BWA_BAM_FILTER_BY_CHROMS } from '../../../modules/local/bam_filter_by_chroms'
include { BAM_FILTER_BY_CHROMS as HOST2_MINIMAP2_BAM_FILTER_BY_CHROMS } from '../../../modules/local/bam_filter_by_chroms'
include { BAM_FILTER_BY_CHROMS as HOST2_BWA_BAM_FILTER_BY_CHROMS } from '../../../modules/local/bam_filter_by_chroms'
include { MAP_MINIMAP2 as CONTAM_FILT_MAP_MINIMAP2 } from '../../../modules/local/map_minimap2'
include { BAM_FILTER_BY_CHROMS as CONTAM_MINIMAP2_BAM_FILTER_BY_CHROMS } from '../../../modules/local/bam_filter_by_chroms'
include { MAP_BWA as CONTAM_FILT_MAP_BWA } from '../../../modules/local/map_bwa'
include { BAM_FILTER_BY_CHROMS as CONTAM_BWA_BAM_FILTER_BY_CHROMS } from '../../../modules/local/bam_filter_by_chroms'

include { COMBINE_KEPT_FASTQ_PAIRS as COMBINE_KEPT_FASTQS } from '../../../modules/local/combine_kept_filtered_fastqs'
include { COMBINE_KEPT_FASTQ_PAIRS as MERGE_SAMPLE_INPUT_PAIRS } from '../../../modules/local/combine_kept_filtered_fastqs'
include { COMBINE_FILTER_COUNT_TABLES } from '../../../modules/local/combine_kept_filtered_fastqs'

include { SPECIES_SCREEN_SUBSAMPLE; SPECIES_SCREEN_COUNT; SPECIES_SCREEN_CALL_SAMPLE } from '../../../modules/local/species_screen'
include { HOST_RESIDUAL_FILTER } from '../../../modules/local/host_residual_filter'
include { SPECIES_SEPARATE } from '../../../modules/local/species_separation'
include { SPECIES_MAP_BWA_MARKDUP as FINAL_MAP_BWA } from '../../../modules/local/species_separation'

include { WGS_BUILD_FINAL_SAMPLE_SUMMARY } from '../../../modules/local/wgs_build_final_sample_summary'


workflow RUN_WGS_PREPROCESS_PLASMODIUM {
    take:
    input_fastq_dir // a directory with all fastqs to be analyzed
    output_dir      // the output directory, a string
    wgs_host1_filter_genome_fasta_fnp
    wgs_host1_filter_contigs_fnp
    wgs_host2_filter_genome_fasta_fnp
    wgs_host2_filter_contigs_fnp
    species_refs    // species -> final reference fasta
    separation_genome_fasta_fnp
    separation_contig_labels_fnp
    species_screen_db_dir
    contam_filter_genome_fasta_fnp  // parasites + reagent contaminants + mycoplasma, or NO_CONTAM_FILTER to skip
    contam_filter_contigs_fnp       // its contaminant/mycoplasma contigs
    host_residual_genome_fasta_fnp   // parasite + the unmasked host, or NO_HOST_RESIDUAL_FILTER to skip
    host_residual_contig_labels_fnp  // its contig<TAB>label table, labelled parasite/host

    main:

    def separate_mode = params.wgs_separate_species as String
    def ambiguous_to = params.species_ambiguous_to as String

    // publish dirs are strings: a Path held in a val is hashed by mtime, which publishing changes, so -resume would rerun
    def fastp_trim_info_dir = "${output_dir}/fastp_and_filter_info"
    def screen_dir = "${output_dir}/species_screen"
    def separation_dir = "${output_dir}/species_separation"
    def host_residual_dir = "${output_dir}/host_residual_filter"
    [fastp_trim_info_dir, screen_dir, separation_dir, host_residual_dir].each { d -> file(d).mkdirs() }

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

    // given on the command line this is the string "false", which groovy would take as true
    def merge_same_sample_inputs = params.wgs_merge_same_sample_inputs.toString().toBoolean()
    def sample_name_strip_regex = merge_same_sample_inputs ? params.wgs_sample_name_strip_regex?.toString() : null

    /*
    * fromFilePairs keys a pair on its file name up to the R1/R2 token, which for a library sequenced over several
    * lanes carries the lane and the sample index too, so the lanes of one library get different keys
    * (TC5-1k_S14_L001, TC5-1k_S12_L002). With merging on, wgs_sample_name_strip_regex comes off that key before
    * anything else, so the keep file and the rename key are written in sample names rather than file names.
    *
    * a sample with a final BAM for any species is skipped when wgs_skip_existing is set
    */
    def sample_pairs_ch = channel
        .fromFilePairs("${input_fastq_dir}/*_{R,}{1,2}*.{fq,fastq}.gz", flat: true)
        .map { pair_key, r1, r2 ->
            tuple(sample_name_strip_regex ? pair_key.replaceAll(sample_name_strip_regex, '') : pair_key, r1, r2)
        }
        .filter { sid, _r1, _r2 -> keep_set == null || keep_set.contains(sid) }
        .map { sid, r1, r2 -> tuple(rename_map.get(sid, sid), [r1, r2]) }
        .unique()
        .filter { final_id, _reads ->
            !(params.wgs_skip_existing && !files("${output_dir}/*/${final_id}.sorted.bam").isEmpty())
        }
        .groupTuple()
        // ordered by R1's name so a merge is in a fixed order and -resume holds across runs. With merging off the
        // regex is not applied, each pair keeps its own file-name key and every group here holds one pair
        .map { final_id, pairs -> tuple(final_id, pairs.sort(false) { pair -> pair[0].name }) }
        .branch { _final_id, pairs ->
            single: pairs.size() == 1
            multiple: true
        }

    // merging renames samples, so a keep file or rename key written in file names would quietly match nothing
    if (keep_set != null) {
        sample_pairs_ch.single
            .mix(sample_pairs_ch.multiple)
            .map { final_id, _pairs -> final_id }
            .toList()
            .subscribe { found ->
                if (found.isEmpty()) {
                    log.warn "no sample in ${input_fastq_dir} matches --wgs_samples_keep_file" +
                        (merge_same_sample_inputs
                            ? "; with --wgs_merge_same_sample_inputs the keep file needs sample names, not file names"
                            : "")
                }
            }
    }

    // one library over several lanes: its pairs are concatenated into the one pair fastp then trims. gzip members
    // join as they are, so this is a copy rather than a decompress and recompress
    def merged_pairs_ch = MERGE_SAMPLE_INPUT_PAIRS(
        sample_pairs_ch.multiple
            .map { final_id, pairs ->
                tuple(final_id, pairs.collect { pair -> pair[0] }, pairs.collect { pair -> pair[1] }, 'merged_input')
            }
    )

    reads_ch = sample_pairs_ch.single
        .map { final_id, pairs -> tuple(final_id, pairs[0]) }
        .mix(merged_pairs_ch.map { final_id, r1, r2 -> tuple(final_id, [r1, r2]) })
        .map { final_id, reads -> tuple(final_id, reads, fastp_trim_info_dir) }

    def host1_mmi_path = file(wgs_host1_filter_genome_fasta_fnp.toString().replaceFirst(/\.(fa|fasta|fna)(\.gz)?$/, '.mmi'))

    fastp_ch = FASTP_TRIM(reads_ch)
    trimmed_ch = fastp_ch.trimmed
    fastp_ch.status
        .filter { _sid, status -> status.text.trim().startsWith('FAIL') }
        .subscribe { sid, _status -> log.warn "fastp failed for ${sid}, it is not processed further" }

    /********************************
    * reagent contaminants and mycoplasma: pairs on the contaminant contigs of a parasites + contaminants genome are
    * removed, unmapped pairs stay (a genome apart from the host's, whose minimap2 index the bacteria would push over a
    * hash-table doubling). minimap2 runs before the host passes, which would otherwise count bacteria they align weakly
    * as host. bwa, which catches the divergent strains minimap2's seeds miss, runs after them (below), so it doesn't
    * have to align every host read.
    ********************************/
    def run_contam_filter = contam_filter_genome_fasta_fnp.name != 'NO_CONTAM_FILTER'
    if (run_contam_filter) {
        def contam_mmi_path = file(contam_filter_genome_fasta_fnp.toString().replaceFirst(/\.(fa|fasta|fna)(\.gz)?$/, '.mmi'))
        contam_minimap2_out = CONTAM_FILT_MAP_MINIMAP2(trimmed_ch.map { sid, r1_trim, r2_trim, _json ->
            tuple(sid, contam_mmi_path, r1_trim, r2_trim)
        })
        contam_minimap2_filter_out = CONTAM_MINIMAP2_BAM_FILTER_BY_CHROMS(contam_minimap2_out.map { sid, bam_fnp ->
            tuple(sid, "contam_minimap2_filt", bam_fnp, contam_filter_contigs_fnp, false)
        })
        host_filter_in = contam_minimap2_filter_out.map { r -> tuple(r[0], r[1], r[2]) }
    } else {
        host_filter_in = trimmed_ch.map { sid, r1_trim, r2_trim, _json -> tuple(sid, r1_trim, r2_trim) }
    }

    /********************************
    * the host filter chain (as wgs_preprocess_one_species.nf). Each pass hands its unmapped pairs to the next; the
    * last one keeps them, since nothing after it would pick them up.
    ********************************/
    def run_host2_filter = wgs_host2_filter_genome_fasta_fnp.name != 'NO_HOST2_FILTER'

    host1_minimap2_out = HOST1_FILT_MAP_MINIMAP2(host_filter_in.map { sid, r1, r2 -> tuple(sid, host1_mmi_path, r1, r2) })
    host1_minimap2_filter_out = HOST1_MINIMAP2_BAM_FILTER_BY_CHROMS(host1_minimap2_out.map { sid, bam_fnp ->
        tuple(sid, "host1_minimap2_filt", bam_fnp, wgs_host1_filter_contigs_fnp, true)
    })

    host1_bwa_out = HOST1_FILT_MAP_BWA(host1_minimap2_filter_out.map { sid, _kept_r1, _kept_r2, unmapped_r1, unmapped_r2, _chrom_tab, _total_tab ->
        tuple(sid, wgs_host1_filter_genome_fasta_fnp, files("${wgs_host1_filter_genome_fasta_fnp}.*"), unmapped_r1, unmapped_r2)
    })
    host1_bwa_filter_out = HOST1_BWA_BAM_FILTER_BY_CHROMS(host1_bwa_out.map { sid, bam_fnp, _flagstat ->
        tuple(sid, "host1_bwa_filt", bam_fnp, wgs_host1_filter_contigs_fnp, run_host2_filter)
    })

    /********************************
    * The second host genome, optional. Skipped when NO_HOST2_FILTER is passed in, which leaves host1's two
    * passes as the whole absolute filter; see the note on --wgs_host2_filter in conf/params/wgs.config.
    ********************************/
    def host_pass_order = ['h1_mm', 'h1_bwa']
    host_passes = host1_minimap2_filter_out.map { r -> tuple(r[0], 'h1_mm', r) }
        .mix(host1_bwa_filter_out.map { r -> tuple(r[0], 'h1_bwa', r) })

    if (run_host2_filter) {
        def host2_mmi_path = file(wgs_host2_filter_genome_fasta_fnp.toString().replaceFirst(/\.(fa|fasta|fna)(\.gz)?$/, '.mmi'))
        host2_minimap2_out = HOST2_FILT_MAP_MINIMAP2(host1_bwa_filter_out.map { sid, _kept_r1, _kept_r2, unmapped_r1, unmapped_r2, _chrom_tab, _total_tab ->
            tuple(sid, host2_mmi_path, unmapped_r1, unmapped_r2)
        })
        host2_minimap2_filter_out = HOST2_MINIMAP2_BAM_FILTER_BY_CHROMS(host2_minimap2_out.map { sid, bam_fnp ->
            tuple(sid, "host2_minimap2_filt", bam_fnp, wgs_host2_filter_contigs_fnp, true)
        })

        host2_bwa_out = HOST2_FILT_MAP_BWA(host2_minimap2_filter_out.map { sid, _kept_r1, _kept_r2, unmapped_r1, unmapped_r2, _chrom_tab, _total_tab ->
            tuple(sid, wgs_host2_filter_genome_fasta_fnp, files("${wgs_host2_filter_genome_fasta_fnp}.*"), unmapped_r1, unmapped_r2)
        })
        host2_bwa_filter_out = HOST2_BWA_BAM_FILTER_BY_CHROMS(host2_bwa_out.map { sid, bam_fnp, _flagstat ->
            tuple(sid, "host2_bwa_filt", bam_fnp, wgs_host2_filter_contigs_fnp, false)
        })

        host_pass_order = ['h1_mm', 'h1_bwa', 'h2_mm', 'h2_bwa']
        host_passes = host_passes
            .mix(host2_minimap2_filter_out.map { r -> tuple(r[0], 'h2_mm', r) })
            .mix(host2_bwa_filter_out.map { r -> tuple(r[0], 'h2_bwa', r) })
    }

    // each pass's kept reads and counts, grouped per sample, in the order the passes ran
    all_filter_out = host_passes
        .map { sid, tag, r -> tuple(sid, [tag, r]) }
        .groupTuple(size: host_pass_order.size())
        .map { sid, recs -> tuple(sid, recs.collectEntries { rec -> [(rec[0]): rec[1]] }) }

    // BAM_FILTER_BY_CHROMS emits: sid, kept_r1, kept_r2, unmapped_r1, unmapped_r2, chrom_tab, total_tab
    // the last bwa pass keeps what no aligner placed so far, contaminants minimap2 missed among it, so its kept reads
    // go through bwa against the contaminants; every other pass's kept reads aligned to a parasite
    if (run_contam_filter) {
        contam_bwa_out = CONTAM_FILT_MAP_BWA(all_filter_out.map { sid, byTag ->
            def last = byTag[host_pass_order.last()]
            tuple(sid, contam_filter_genome_fasta_fnp, files("${contam_filter_genome_fasta_fnp}.*"), last[1], last[2])
        })
        contam_bwa_filter_out = CONTAM_BWA_BAM_FILTER_BY_CHROMS(contam_bwa_out.map { sid, bam_fnp, _flagstat ->
            tuple(sid, "contam_bwa_filt", bam_fnp, contam_filter_contigs_fnp, false)
        })
        kept_by_pass = all_filter_out
            .join(contam_bwa_filter_out.map { r -> tuple(r[0], r) })
            .map { sid, byTag, contam_bwa -> tuple(sid, host_pass_order.init().collect { t -> byTag[t] } + [contam_bwa]) }
        contam_count_tabs = contam_minimap2_filter_out
            .map { r -> tuple(r[0], [r[5], r[6]]) }
            .join(contam_bwa_filter_out.map { r -> tuple(r[0], [r[5], r[6]]) })
            .map { sid, mm_tabs, bwa_tabs -> tuple(sid, mm_tabs + bwa_tabs) }
    } else {
        kept_by_pass = all_filter_out.map { sid, byTag -> tuple(sid, host_pass_order.collect { t -> byTag[t] }) }
        contam_count_tabs = all_filter_out.map { sid, _byTag -> tuple(sid, []) }
    }
    clean_kept = COMBINE_KEPT_FASTQS(kept_by_pass.map { sid, passes ->
        tuple(sid, passes.collect { r -> r[1] }, passes.collect { r -> r[2] }, 'kept')
    })
    // row-bound with the contaminant and residual-host tables, below
    host_count_tabs = all_filter_out.map { sid, byTag ->
        tuple(sid, host_pass_order.collectMany { t -> [byTag[t][5], byTag[t][6]] })
    }

    /********************************
    * residual host. The host passes are absolute -- a pair goes if it maps to a cross-masked host genome -- so
    * host reads from the regions that cross-map to Plasmodium cannot be removed there (that sequence is N), and
    * they end up on the final reference's AT-repeat tracts. This pass scores parasite against the unmasked host
    * in one alignment and drops only the pairs that score better as host.
    ********************************/
    if (host_residual_genome_fasta_fnp.name != 'NO_HOST_RESIDUAL_FILTER') {
        host_residual_filtered = HOST_RESIDUAL_FILTER(
            clean_kept,
            host_residual_genome_fasta_fnp,
            files("${host_residual_genome_fasta_fnp}.*"),
            host_residual_contig_labels_fnp,
            host_residual_dir)
        filtered_kept = host_residual_filtered.reads
        host_residual_count_tabs = host_residual_filtered.count_tab.map { sid, tab -> tuple(sid, [tab]) }
    } else {
        filtered_kept = clean_kept
        host_residual_count_tabs = clean_kept.map { sid, _r1, _r2 -> tuple(sid, []) }
    }

    // one pair of tables per sample covering every filter pass -- host, contaminant and residual host;
    // rows stay distinguishable by their `filter` column
    combined_counts = COMBINE_FILTER_COUNT_TABLES(
        host_count_tabs.join(contam_count_tabs).join(host_residual_count_tabs).map { sid, host_tabs, contam_tabs, residual_tabs ->
            tuple(sid, fastp_trim_info_dir, host_tabs + contam_tabs + residual_tabs)
        })

    /********************************
    * species calls: from --species_calls, or the screen on the cleaned reads
    ********************************/
    if (params.species_calls) {
        calls_files = channel.fromPath(params.species_calls as String, checkIfExists: true)
    } else {
        def n_pairs = params.species_screen_read_pairs as long
        screen_in = filtered_kept.map { sid, r1, r2 -> tuple(sid, [r1, r2]) }
        screen_reads = n_pairs > 0
            ? SPECIES_SCREEN_SUBSAMPLE(screen_in, n_pairs, params.species_screen_seed)
            : screen_in
        screen_counts = SPECIES_SCREEN_COUNT(
            screen_reads.map { sid, reads -> tuple(sid, reads[0], reads[1]) },
            species_screen_db_dir,
            "${screen_dir}/counts")
        sample_calls = SPECIES_SCREEN_CALL_SAMPLE(screen_counts.tab.join(screen_counts.read_length), species_screen_db_dir)

        // all samples' tables in one file each
        sample_calls.species
            .map { _sid, f -> f }
            .collectFile(name: 'species_screen_species.tsv', keepHeader: true, skip: 1, sort: { f -> f.name }, storeDir: screen_dir)
        calls_files = sample_calls.calls
            .map { _sid, f -> f }
        calls_files
            .collectFile(name: 'species_screen_calls.tsv', keepHeader: true, skip: 1, sort: { f -> f.name }, storeDir: screen_dir)
    }

    // sample, primary species, species present besides it (present entries are species:share[:flags]), and every
    // species the screen saw at all — present, localized or trace — whose pairs are never rerouted to the primary
    calls_ch = calls_files
        .splitCsv(header: true, sep: '\t')
        .map { row ->
            def present = row.present == null || row.present == '.'
                ? [] : (row.present as String).tokenize(',').collect { p -> p.tokenize(':')[0] }
            def localized = row.localized == null || row.localized == '.'
                ? [] : (row.localized as String).tokenize(',').collect { p -> p.tokenize(':')[0] }
            def trace = row.trace == null || row.trace == '.'
                ? [] : (row.trace as String).tokenize(',').collect { p -> p.tokenize(':')[0] }
            tuple(row.sample as String, row.primary as String, present, (present + localized + trace).unique())
        }

    /********************************
    * species separation
    ********************************/
    kept_calls = filtered_kept
        .join(calls_ch, remainder: true)
        .filter { sid, r1, _r2, primary, _present, _seen ->
            if (r1 == null) {
                return false
            }
            if (primary == null) {
                log.warn "${sid} has no species call, it is not mapped"
                return false
            }
            if (primary == 'none') {
                log.warn "${sid} has no Plasmodium reads in the screen, it is not mapped"
                return false
            }
            return true
        }
        .branch { _sid, _r1, _r2, _primary, present, _seen ->
            separate: separate_mode == 'always' || (separate_mode == 'auto' && !present.isEmpty())
            single: true
        }

    separated = SPECIES_SEPARATE(
        kept_calls.separate.map { sid, r1, r2, primary, _present, _seen -> tuple(sid, r1, r2, ambiguous_to == 'most_abundant' ? 'mostAbundant' : ambiguous_to == 'primary' ? primary : '') },
        separation_genome_fasta_fnp,
        files("${separation_genome_fasta_fnp}.*"),
        separation_contig_labels_fnp,
        separation_dir)

    // the called species' separated pairs; species that are only localized or trace aren't mapped.
    // A species the screen never saw — not present, localized nor trace — cannot be in the sample, so its bin holds
    // pairs mis-assigned away from the primary (telomeric repeat is the known case: the heptamer is conserved across
    // the genus and sits at different densities in each assembly). Those go to the primary instead of being dropped.
    // `ambiguous` and `unmapped` are not species and keep their existing handling.
    separated_species = separated.reads
        .join(kept_calls.separate.map { sid, _r1, _r2, primary, present, seen -> tuple(sid, primary, ([primary] + present).unique(), seen) })
        .flatMap { sid, r1s, r2s, primary, species, seen ->
            def r1_list = r1s instanceof List ? r1s : [r1s]
            def r2_list = r2s instanceof List ? r2s : [r2s]
            def prefix = "${sid}_sep_"
            def bins = r1_list.collect { f -> f.name.substring(prefix.length(), f.name.length() - '_R1.fastq.gz'.length()) }
            def reroute = bins.findAll { b -> !(b in species) && !(b in seen) && !(b in ['ambiguous', 'unmapped']) }
            if (reroute) {
                log.info "${sid}: ${reroute.join(', ')} not seen by the screen, those pairs go to ${primary}"
            }
            species.collect { sp ->
                def wanted = sp == primary ? [sp] + reroute : [sp]
                def r1 = wanted.collect { b -> r1_list.find { f -> f.name == "${prefix}${b}_R1.fastq.gz" } }
                def r2 = wanted.collect { b -> r2_list.find { f -> f.name == "${prefix}${b}_R2.fastq.gz" } }
                if (r1.any { f -> f == null } || r2.any { f -> f == null }) {
                    error "species separation of ${sid} gave no reads file for ${sp}; is it in ${separation_contig_labels_fnp}?"
                }
                tuple(sid, sp, r1, r2)
            }
        }

    single_species = kept_calls.single.map { sid, r1, r2, primary, _present, _seen -> tuple(sid, primary, [r1], [r2]) }

    /********************************
    * each species' pairs to its reference
    ********************************/
    final_out = FINAL_MAP_BWA(separated_species.mix(single_species).map { sid, sp, r1, r2 ->
        def ref = species_refs[sp]
        if (ref == null) {
            error "${sid}: species ${sp} has no row in --plasmodium_species_table"
        }
        tuple(sid, sp, ref, files("${ref}.*"), r1, r2)
    })

    // per sample and species: fastp, every filter pass's counts, that species' flagstat
    summary_in = final_out
        .map { sid, sp, _bam, _bai, flagstat, _dupstats -> tuple(sid, sp, flagstat) }
        .combine(trimmed_ch.map { sid, _r1, _r2, json -> tuple(sid, json) }, by: 0)
        .combine(combined_counts.map { sid, _chrom, total -> tuple(sid, total) }, by: 0)
        .map { sid, sp, flagstat, json, total -> tuple(sid, "${fastp_trim_info_dir}/${sp}", json, total, flagstat) }

    WGS_BUILD_FINAL_SAMPLE_SUMMARY(summary_in)
}
