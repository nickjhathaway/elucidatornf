#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { MIPWRANGLER_SPLIT_CUT_LENGTHS } from '../../../modules/local/mipwrangler_split_cut_lengths/main.nf'
include { MIPWRANGLER_PROCESS_SAMPLE } from '../../../modules/local/mipwrangler_process_sample/main.nf'
include { MIPWRANGLER_POPULATION_CLUSTERING_BATCH } from '../../../modules/local/mipwrangler_population_clustering_batch/main.nf'
include { MIPWRANGLER_MERGE_BATCHES } from '../../../modules/local/mipwrangler_merge_batches/main.nf'

include { completionSummary } from '../../../subworkflows/nf-core/utils_nfcore_pipeline/main.nf'

/**
 * the mip families of one or several arms files (the mip_family column), in sorted order
 */
def mipFamilies(arms_fnps) {
    return arms_fnps.collectMany { arms_fnp ->
        def lines = file(arms_fnp).readLines().findAll { line -> line.trim() }
        def header = lines[0].split(/\t/) as List
        def fam_col = header.indexOf('mip_family')
        if (fam_col < 0) {
            error "--mipwrangler_mip_arms_fnp ${arms_fnp} has no mip_family column, columns are: ${header.join(', ')}"
        }
        lines.drop(1).collect { line -> line.split(/\t/)[fam_col].trim() }.findAll { fam -> fam }
    }.unique().sort()
}

/**
 * the mips of one or several arms files analysed as R1/R2 halves (NoOverlap is their only pairOverlapStatusesAllowed)
 */
def splitMips(arms_fnps) {
    return arms_fnps.collectMany { arms_fnp ->
        def lines = file(arms_fnp).readLines().findAll { line -> line.trim() }
        def header = lines[0].split(/\t/) as List
        def id_col = header.indexOf('mip_id')
        def status_col = header.indexOf('pairOverlapStatusesAllowed')
        if (status_col < 0) {
            return []
        }
        lines.drop(1).collect { line -> line.split(/\t/, -1) as List }
            .findAll { cells -> cells.size() > status_col && cells[status_col].trim().equalsIgnoreCase('nooverlap') }
            .collect { cells -> cells[id_col].trim() }
    }
}

/**
 * The name before a paired fastq's mate designation, as MIPWrangler reads them: a final _R1/_R2 or, failing that,
 * _1/_2 (SRA/ENA), optionally followed by a file number like _001; null when the name has neither
 */
def mipMatePrefix(fastq) {
    def name = fastq.name.toString()
    def m = name =~ /^(.+)_R[12](_[0-9]+)?\.fastq\.gz$/
    if (!m.matches()) {
        m = name =~ /^(.+)_[12](_[0-9]+)?\.fastq\.gz$/
    }
    return m.matches() ? m.group(1) : null
}

/**
 * MIPWrangler sample names, named like the SeekDeep workflows name them (IlluminaInput): the name before the mate
 * designation without the illumina suffix (index barcodes, _S, _L), e.g. 9 for 9_S390_L001_R1_001.fastq.gz and SRR123
 * for SRR123_1.fastq.gz; --illumina_strip_sample_suffix false keeps the suffix
 */
def mipSampleName(fastq, boolean strip) {
    return IlluminaInput.sampleName(mipMatePrefix(fastq), fastq, strip, [] as Set)
}

/**
 * the fastqs grouped by their read length, the longest of their first 1000 reads (as mipSetup measures it)
 */
def fastqsByReadLength(fastqs) {
    return fastqs.groupBy { fq ->
        // withInputStream closes the file, and lines() is lazy so only the first 1000 reads are decompressed
        fq.withInputStream { raw ->
            def lines = new BufferedReader(new InputStreamReader(new java.util.zip.GZIPInputStream(raw))).lines().limit(4000).toList()
            return lines.collate(4).collect { rec -> rec.size() > 1 ? rec[1].trim().length() : 0 }.max() ?: 0
        }
    }
}

workflow MIPWRANGLER {
    take:
    input_fastq_dir_raw // directory with the paired fastqs, <sample>_S1_L001_R1_001.fastq.gz/_R2_ or <sample>_1.fastq.gz/_2 (several lanes of a sample are combined)
    mip_arms_fnp_raw // the mip arms file, or several separated by commas (combined panels)
    meta_fnp_raw // optional sample meta, params.empty_file_fnp when not given
    output_dir_raw

    main:
    def input_fastq_dir = file(input_fastq_dir_raw)
    def mip_arms_fnps = mip_arms_fnp_raw.toString().split(',').collect { fnp -> file(fnp.trim()) }
    def meta_fnp = file(meta_fnp_raw)
    def output_dir = file(output_dir_raw)

    //
    // validate everything first and report all problems at once
    //
    def errors = []
    if (!input_fastq_dir.exists() || !input_fastq_dir.isDirectory()) {
        errors << "--input_fastq_dir should be a directory: '${input_fastq_dir_raw}'"
    }
    mip_arms_fnps.findAll { fnp -> !fnp.exists() || !fnp.isFile() }.each { fnp ->
        errors << "--mipwrangler_mip_arms_fnp should be a file (or comma separated files): '${fnp}'"
    }
    if (!meta_fnp.exists()) {
        errors << "--meta_fnp doesn't exist: '${meta_fnp_raw}'"
    }
    def families = []
    if (mip_arms_fnps.every { fnp -> fnp.isFile() }) {
        families = mipFamilies(mip_arms_fnps)
        if (families.isEmpty()) {
            errors << "--mipwrangler_mip_arms_fnp has no mip families: '${mip_arms_fnp_raw}'"
        }
    }
    if (input_fastq_dir.isDirectory()) {
        def fastqs = files("${input_fastq_dir}/*.fastq.gz")
        if (fastqs.isEmpty()) {
            errors << "no .fastq.gz files in --input_fastq_dir '${input_fastq_dir_raw}'"
        }
        def unpaired = fastqs.findAll { fq -> mipMatePrefix(fq) == null }
        if (unpaired) {
            log.warn "MIPWrangler: skipping ${unpaired.size()} fastq(s) whose names don't end in _R1/_R2 or _1/_2 (optionally then _001) .fastq.gz: ${unpaired.collect { fq -> fq.name }.take(5).join(', ')}${unpaired.size() > 5 ? ' ...' : ''}"
            if (unpaired.size() == fastqs.size()) {
                errors << "no fastqs in --input_fastq_dir '${input_fastq_dir_raw}' are named as read pairs (e.g. <sample>_S1_R1_001.fastq.gz or <sample>_1.fastq.gz)"
            }
        }
    }
    def split_read_length = params.mipwrangler_split_read_length
    if (split_read_length != null && !(split_read_length.toString() ==~ /[1-9][0-9]*/)) {
        errors << "--mipwrangler_split_read_length should be a positive whole number: '${split_read_length}'"
    }
    if (params.mipwrangler_families_per_batch as int < 1) {
        errors << "--mipwrangler_families_per_batch should be at least 1"
    }
    def overlap_error = params.mipwrangler_overlap_error_allowed.toString()
    if (!overlap_error.isDouble() || overlap_error.toDouble() < 0 || overlap_error.toDouble() >= 1) {
        errors << "--mipwrangler_overlap_error_allowed should be a fraction at least 0 and below 1: '${overlap_error}'"
    }
    if (!(params.mipwrangler_min_barcode_cutoff.toString() ==~ /[0-9]+/)) {
        errors << "--mipwrangler_min_barcode_cutoff should be a whole number: '${params.mipwrangler_min_barcode_cutoff}'"
    }
    if (!errors.isEmpty()) {
        error """
Input validation failed in subworkflow MIPWRANGLER:

${errors.collect { e -> "  - ${e}" }.join("\n")}

Please correct the above issues and re-run.
"""
    }

    //
    // the read length decides how the R1/R2 halves of mips that can't be stitched are cut, which has to be the same for
    // every sample so their halves cluster together; a mix of read lengths means sets sequenced differently
    //
    def by_read_length = fastqsByReadLength(files("${input_fastq_dir}/*.fastq.gz").findAll { fq -> !fq.isEmpty() && mipMatePrefix(fq) != null })
    def read_lengths = by_read_length.keySet().findAll { len -> len > 0 }.sort()
    if (read_lengths.size() > 1) {
        def found = read_lengths.collect { len ->
            def names = by_read_length[len].collect { fq -> fq.name }.sort()
            "${len} bp: ${names.size()} fastqs (${names.take(3).join(', ')}${names.size() > 3 ? ', ...' : ''})"
        }
        log.warn """MIPWrangler: the fastqs in --input_fastq_dir have a mix of read lengths:
  ${found.join('\n  ')}
The read length decides which mips can be stitched and how the halves of the ones that can't are cut, so sets sequenced with different read lengths should be analysed separately as different projects. Here the halves are cut for the shortest reads."""
    }
    if (split_read_length == null) {
        if (read_lengths.isEmpty()) {
            error "couldn't measure the read length from the fastqs in --input_fastq_dir '${input_fastq_dir_raw}', set --mipwrangler_split_read_length"
        }
        // less the 1 base mipProcessSample trims off each read end, as mipSetup does
        split_read_length = read_lengths[0] > 1 ? read_lengths[0] - 1 : read_lengths[0]
    }
    def split_mips = splitMips(mip_arms_fnps)
    def auto_split_cuts = params.mipwrangler_auto_split_cuts.toString().toBoolean() && !split_mips.isEmpty()
    if (!split_mips.isEmpty()) {
        log.info "MIPWrangler: ${split_mips.size()} mips can't be stitched and are analysed as R1/R2 halves, " +
            (auto_split_cuts ? "each cut where enough of its reads pass quality (at most ${split_read_length} bases)" : "cut to ${split_read_length} bases")
    }

    OutputDir.clear(output_dir, null, params.trace_timestamp, [workflow.launchDir, workflow.workDir])
    output_dir.mkdirs()
    def final_results_dir = file("${output_dir}/finalResults")
    final_results_dir.mkdirs()

    //
    // 1) one task per sample, all of a sample's fastqs (several lanes are fine) go together
    //
    //    the R1/R2 halves of mips that can't be stitched are first given one cut each from all samples' reads
    def strip_suffix = params.illumina_strip_sample_suffix.toString().toBoolean()
    def fastqs_ch = channel.fromPath("${input_fastq_dir}/*.fastq.gz")
        .filter { fq -> !file(fq).isEmpty() && mipMatePrefix(fq) != null }
    def split_cuts_ch = channel.value(file(params.empty_file_fnp))
    if (auto_split_cuts) {
        MIPWRANGLER_SPLIT_CUT_LENGTHS(fastqs_ch.collect(), fastqs_ch.map { fq -> [fq.name.toString(), mipSampleName(fq, strip_suffix)] }.collect(flat: false), mip_arms_fnps, split_read_length, "${output_dir}/splitCuts")
        split_cuts_ch = MIPWRANGLER_SPLIT_CUT_LENGTHS.out.cuts.first()
    }
    def samples_ch = fastqs_ch
        .map { fq -> tuple(mipSampleName(fq, strip_suffix), fq) }
        .groupTuple(sort: true)
    MIPWRANGLER_PROCESS_SAMPLE(samples_ch, mip_arms_fnps, split_read_length, split_cuts_ch)

    //
    // 2) population clustering in batches of mip families, each batch sees every sample's barcode corrected reads
    //    (or its clusters, when there's no contamination correction)
    //
    def per_sample_reads_ch = MIPWRANGLER_PROCESS_SAMPLE.out.per_sample_reads
        .flatMap { _sample, fastq, idx -> [fastq, idx] }
        .collect()
    def batch_size = params.mipwrangler_families_per_batch as int
    def batches = families.collate(batch_size)
    def batch_digits = Math.max(3, batches.size().toString().size())
    def batches_ch = channel.fromList(batches.withIndex().collect { fams, i -> tuple("batch${String.format("%0${batch_digits}d", i)}", fams) })
    MIPWRANGLER_POPULATION_CLUSTERING_BATCH(batches_ch, per_sample_reads_ch, mip_arms_fnps, meta_fnp)

    //
    // 3) merge into the final tables and the PMO
    //
    def batch_files_ch = MIPWRANGLER_POPULATION_CLUSTERING_BATCH.out.all_info
        .mix(MIPWRANGLER_POPULATION_CLUSTERING_BATCH.out.sample_clusters)
        .mix(MIPWRANGLER_POPULATION_CLUSTERING_BATCH.out.contamination)
        .collect()
    def stats_files_ch = MIPWRANGLER_PROCESS_SAMPLE.out.target_stats
        .mix(MIPWRANGLER_PROCESS_SAMPLE.out.sample_stats)
        .collect()
    MIPWRANGLER_MERGE_BATCHES(batch_files_ch, stats_files_ch, mip_arms_fnps, meta_fnp, final_results_dir.toString())

    //
    // MIPWrangler finishes normally when no reads pass, e.g. with another panel's arms file, so check that some did.
    // After the merge, so the tables that say why are written
    //
    MIPWRANGLER_MERGE_BATCHES.out.sample_stats
        .combine(MIPWRANGLER_MERGE_BATCHES.out.target_stats)
        .subscribe { sample_stats, target_stats ->
            def summary = MipRunCheck.summarize(sample_stats, target_stats)
            def problem = MipRunCheck.problem(summary, final_results_dir.toString())
            if (problem) {
                error problem
            }
            def warning = MipRunCheck.warning(summary)
            if (warning) {
                log.warn warning
            }
        }

    workflow.onComplete = {
        completionSummary(params.monochrome_logs)
    }

    emit:
    pmo = MIPWRANGLER_MERGE_BATCHES.out.pmo
    all_info = MIPWRANGLER_MERGE_BATCHES.out.all_info
}
