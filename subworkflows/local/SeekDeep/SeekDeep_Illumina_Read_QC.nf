#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { AMPLICON_READ_QC } from '../../../modules/local/amplicon_read_qc/main.nf'
include { AMPLICON_CLUSTER_AUTO_SEEKDEEP_FLAG_GENERATOR } from "../../../modules/local/amplicon_cluster_auto_SeekDeep_flag_generator/main.nf"
include { GEN_TARGET_INFO_FROM_GENOMES_ILLUMINA } from '../../../modules/local/gen_target_info_from_genomes/main.nf'


workflow ILLUMINA_READ_QC {
    take:
    input_fastq_dir_raw //a directory with all fastqs to be analyzed, searched recursively with params.illumina_input_recursive
    primers_fnp_raw  // a file with primer info, 3 columsn, target,fwd_primer,rev_primer
    genome_refs // the genome and gff directories, which genomes to use and the host genome, from GenomeRefs.resolve(); the gffs are only used when the target info is generated
    target_info_dir_raw // the output directory of an already run genTargetInfoFromGenomes, leave blank to generate it
    primers_errors_allowed // errors to allow in primers when generating the target info
    paired_end_length //the paired end length of the input, only used when the target info is generated
    output_dir_raw // the output directory
    main:

    def input_fastq_dir = file(input_fastq_dir_raw)
    def primers_fnp = file(primers_fnp_raw)
    def genome_dir = file(genome_refs.genome_dir ?: params.empty_file_fnp)
    def output_dir = file(output_dir_raw)
    def errors = [] + genome_refs.errors

    if (params.illumina_single_end.toString().toBoolean()) {
        errors << "illumina_read_qc.nf doesn't handle --illumina_single_end input, the read QC needs fastq pairs"
    }

    if (!input_fastq_dir.isDirectory()) {
        errors << "Directory does not exist for --input_fastq_dir: '${input_fastq_dir_raw}'"
    }
    if (!primers_fnp.isFile()) {
        errors << "File does not exist for --primers_fnp: '${primers_fnp_raw}'"
    }
    if (!genome_dir.isDirectory()) {
        errors << "Directory does not exist for --genome_dir: '${genome_refs.genome_dir}'"
    }

    // either an already run genTargetInfoFromGenomes or what's needed to generate it
    def target_info_dir = target_info_dir_raw ? file(target_info_dir_raw) : null
    if (target_info_dir != null) {
        ["forSeekDeep/overlapStatuses.txt", "forSeekDeep/refSeqs", "locationsByGenome"].each { expected ->
            if (!file("${target_info_dir}/${expected}").exists()) {
                errors << "--illumina_read_qc_target_info_dir should be the output directory of genTargetInfoFromGenomes but it has no ${expected}: '${target_info_dir_raw}'"
            }
        }
    } else {
        if (!genome_refs.gff_dir || !file(genome_refs.gff_dir).isDirectory()) {
            errors << "--gff_dir has to be a directory unless --illumina_read_qc_target_info_dir is given: '${genome_refs.gff_dir}'"
        }
    }

    def custom_ref_seqs_dir = params.illumina_clustering_ref_seqs_dir ? file(params.illumina_clustering_ref_seqs_dir) : null
    if (custom_ref_seqs_dir != null && !custom_ref_seqs_dir.isDirectory()) {
        errors << "Directory does not exist for --illumina_clustering_ref_seqs_dir: '${custom_ref_seqs_dir}'"
    }

    def sample_key = SampleKey.load(SampleKey.keyFnp(params))
    // optional list of the samples to process (--amplicon_samples_keep_file), null processes everything
    def samples_keep = SampleSelection.load(params.amplicon_samples_keep_file)
    def input_recursive = params.illumina_input_recursive.toString().toBoolean()
    def strip_suffix = params.illumina_strip_sample_suffix.toString().toBoolean()
    def keep_input = { name -> SampleSelection.selectsInput(samples_keep, sample_key, name) }
    errors += IlluminaInput.validate(input_fastq_dir, input_recursive, strip_suffix, sample_key.keySet(), keep_input)
    def missing_input = IlluminaInput.missingInputMessage(input_fastq_dir, input_recursive, strip_suffix, sample_key.keySet(), false, keep_input)
    if (missing_input) {
        errors << missing_input
    }
    errors += ReadQc.validate(genome_refs, SampleSelection.filterKey(samples_keep, sample_key))

    // without --illumina_clustering_paired_end_length the target info gets the read length guessed the same way as
    // illumina_clustering.nf, but every sample is still QCed
    def target_info_read_length = paired_end_length
    if (target_info_dir == null && !paired_end_length && input_fastq_dir.isDirectory() && !missing_input) {
        def pairs = IlluminaInput.samplePairs(input_fastq_dir, input_recursive, strip_suffix, sample_key.keySet())
            .findAll { name, _fastqs -> SampleSelection.selectsInput(samples_keep, sample_key, name) }
        def choice = IlluminaReadLength.choose(IlluminaReadLength.measure(pairs),
            params.illumina_read_length_outlier_frac.toString().toDouble(),
            params.illumina_read_length_tolerance.toString().toInteger())
        target_info_read_length = choice.length
        if (choice.error) {
            errors << choice.error
        } else {
            log.info "guessed the paired end read length from the input: 2x${choice.length}"
            choice.warnings.each { warning -> log.warn "${warning} (the read QC still includes every sample)" }
        }
    }

    if (!errors.isEmpty()) {
        def joined = errors.collect { it -> "  - ${it}" }.join("\n")
        error """
Input validation failed in subworkflow ILLUMINA_READ_QC:

${joined}

Please correct the above issues and re-run.
"""
    }

    log.info "References:\n${GenomeRefs.describe(genome_refs, ["genome_dir", "gff_dir", "selected_genomes", "read_qc_primary_genome", "read_qc_host_genome_fnp"])}"

    def read_qc_dir = "${output_dir}/readQC"

    def for_seek_deep_info_ch
    def locations_by_genome_ch
    if (target_info_dir != null) {
        for_seek_deep_info_ch = channel.value(file("${target_info_dir}/forSeekDeep"))
        locations_by_genome_ch = channel.value(file("${target_info_dir}/locationsByGenome"))
    } else {
        // the output directory as a string, as a file its modified time ends up in the hash and publishing changes that
        GEN_TARGET_INFO_FROM_GENOMES_ILLUMINA(primers_fnp, "${output_dir}/primerInfo", genome_dir, file(genome_refs.gff_dir), genome_refs.selected_genomes, target_info_read_length, 0, primers_errors_allowed, params.max_cpus)
        for_seek_deep_info_ch = GEN_TARGET_INFO_FROM_GENOMES_ILLUMINA.out.for_seek_deep_info
        locations_by_genome_ch = GEN_TARGET_INFO_FROM_GENOMES_ILLUMINA.out.locations_by_genome
    }
    def ref_seqs_dir_ch = custom_ref_seqs_dir != null ?
        channel.value(custom_ref_seqs_dir) :
        for_seek_deep_info_ch.map { seek_deep_info_dir -> file("${seek_deep_info_dir}/refSeqs") }

    def fastq_input_ch = channel.fromFilePairs(IlluminaInput.pairGlobs(input_fastq_dir, input_recursive))
        .ifEmpty { error "No paired fastqs found in --input_fastq_dir: '${input_fastq_dir}'" }
        .map { pair_prefix, reads -> tuple(IlluminaInput.sampleName(pair_prefix, reads[0], strip_suffix, sample_key.keySet()), reads) }
        .filter { sample_id, _reads -> SampleSelection.selectsInput(samples_keep, sample_key, sample_id) }
        .ifEmpty { error "None of the samples in --amplicon_samples_keep_file match an input fastq pair in --input_fastq_dir: '${input_fastq_dir}'" }

    // the same flags the extraction would get, so the primers are looked for in the same way
    def flag_generator_inputs_ch = fastq_input_ch
        .flatMap { _sample_id, reads -> reads.collect { fastq -> FlagGeneratorInputs.line(input_fastq_dir, fastq, fastq.name) } }
        .collectFile(name: "flag_generator_inputs.tsv", newLine: true, sort: true)
    AMPLICON_CLUSTER_AUTO_SEEKDEEP_FLAG_GENERATOR(input_fastq_dir, flag_generator_inputs_ch, primers_fnp, "illumina", params.max_cpus, read_qc_dir, "")

    def host_genome = genome_refs.read_qc_host_genome_fnp ? file(genome_refs.read_qc_host_genome_fnp) : null

    AMPLICON_READ_QC(
        fastq_input_ch.toSortedList { a, b -> a[0] <=> b[0] }.map { fastq_pairs -> ReadQc.samplesTuple(fastq_pairs) },
        primers_fnp,
        for_seek_deep_info_ch,
        locations_by_genome_ch,
        ref_seqs_dir_ch,
        genome_dir,
        genome_refs.read_qc_primary_genome,
        genome_refs.selected_genomes,
        host_genome != null ? host_genome.getParent() : file(params.empty_file_fnp),
        host_genome != null ? host_genome.getName() : "",
        AMPLICON_CLUSTER_AUTO_SEEKDEEP_FLAG_GENERATOR.out.out_seekdeep_extractor_flags,
        params.max_cpus,
        read_qc_dir
    )
}
