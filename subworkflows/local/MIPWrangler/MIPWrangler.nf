#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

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
 * MIPWrangler sample names are the text before the first _ of the fastq name
 */
def mipSampleName(fastq) {
    return fastq.name.toString().split('_')[0]
}

workflow MIPWRANGLER {
    take:
    input_fastq_dir_raw // directory with the <sample>_..._R1_..fastq.gz/_R2_ files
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
        def unpaired = fastqs.findAll { fq -> !(fq.name ==~ /.*_R[12]_.*\.fastq\.gz/) }
        if (unpaired) {
            errors << "fastq names need _R1_ / _R2_ (e.g. <sample>_S1_R1_001.fastq.gz), these don't: ${unpaired.collect { fq -> fq.name }.take(5).join(', ')}${unpaired.size() > 5 ? ' ...' : ''}"
        }
    }
    if (params.mipwrangler_families_per_batch as int < 1) {
        errors << "--mipwrangler_families_per_batch should be at least 1"
    }
    if (!errors.isEmpty()) {
        error """
Input validation failed in subworkflow MIPWRANGLER:

${errors.collect { e -> "  - ${e}" }.join("\n")}

Please correct the above issues and re-run.
"""
    }

    OutputDir.clear(output_dir, null, params.trace_timestamp, [workflow.launchDir, workflow.workDir])
    output_dir.mkdirs()
    def final_results_dir = file("${output_dir}/finalResults")
    final_results_dir.mkdirs()

    //
    // 1) one task per sample, all of a sample's fastqs (several lanes are fine) go together
    //
    def samples_ch = channel.fromPath("${input_fastq_dir}/*.fastq.gz")
        .filter { fq -> !file(fq).isEmpty() }
        .map { fq -> tuple(mipSampleName(fq), fq) }
        .groupTuple(sort: true)
    MIPWRANGLER_PROCESS_SAMPLE(samples_ch, mip_arms_fnps)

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

    workflow.onComplete = {
        completionSummary(params.monochrome_logs)
    }

    emit:
    pmo = MIPWRANGLER_MERGE_BATCHES.out.pmo
    all_info = MIPWRANGLER_MERGE_BATCHES.out.all_info
}
