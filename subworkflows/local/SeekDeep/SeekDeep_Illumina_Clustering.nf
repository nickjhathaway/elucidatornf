#!/usr/bin/env nextflow

nextflow.enable.dsl = 2
// include { paramsSummaryMap       } from 'plugin/nf-schema'


include { ILLUMINA_EXTRACTOR } from '../../../modules/local/illumina_extractor'
include { ILLUMINA_SINGLE_END_EXTRACTOR } from '../../../modules/local/illumina_single_end_extractor/main.nf'
include { COMBINE_VARIANT_CALLS } from '../../../modules/local/combine_variant_calls/main.nf'
include { popClusteringVariantCallArgs; noPopClusteringVariantCalls; pmoPreferredGenomes; variantCallGenomes; readTargetGenomes; variantCallGenomeFor } from '../variant_call_setup.nf'
include { ASSIGN_TARGET_GENOMES } from '../../../modules/local/assign_target_genomes/main.nf'
include { CONCATENATE_ILLUMINA_EXTRACTOR } from '../../../modules/local/concatenate_illumina_extractor/main.nf'
include { AMPLICON_CLUSTER_BY_EXPECTED_ERRORS } from '../../../modules/local/amplicon_cluster_by_expected_errors/main.nf'
include { AMPLICON_POPULATION_CLUSTERING } from '../../../modules/local/amplicon_population_cluster/main.nf'
include { CONCATENATE_AMPLICON_POPULATION_CLUSTERING } from '../../../modules/local/concatenate_amplicon_population_clustering/main.nf'
include { MERGE_AMPLICON_PMOS } from '../../../modules/local/merge_amplicon_pmos/main.nf'
include { GEN_TARGET_INFO_FROM_GENOMES_ILLUMINA } from '../../../modules/local/gen_target_info_from_genomes/main.nf'
include { AMPLICON_CLUSTER_AUTO_SEEKDEEP_FLAG_GENERATOR } from "../../../modules/local/amplicon_cluster_auto_SeekDeep_flag_generator/main.nf"
include { AMPLICON_CREATE_DASHBOARDS } from "../../../modules/local/amplicon_create_dashboards/main.nf"
include { WRITE_AMPLICON_SAMPLE_KEY } from "../../../modules/local/write_amplicon_sample_key/main.nf"
include { AMPLICON_READ_QC } from "../../../modules/local/amplicon_read_qc/main.nf"

include { completionSummary } from '../../../subworkflows/nf-core/utils_nfcore_pipeline/main.nf'


workflow ILLUMINA_AMPLICON_CLUSTERING {
    take:
    input_fastq_dir_raw //a directory with all fastqs to be analyzed, searched recursively with params.illumina_input_recursive
    primers_fnp_raw  // a file with primer info, 3 columsn, target,fwd_primer,rev_primer
    genome_dir_raw  // a directory with genomes
    gff_dir_raw // a directory with annotation gff files
    genomes_ready // value channel, the genome reading waits on it (for --download_plasmodium_genomes indexing)
    primers_errors_allowed // errors to allow in primers
    paired_end_length //the paired end length of the input
    meta_fnp_raw //a sample meta file
    output_dir_raw // the output directory
    main:

    // convert into file type objects
    genome_dir = file(genome_dir_raw)
    primers_fnp = file(primers_fnp_raw)
    input_fastq_dir = file(input_fastq_dir_raw)
    gff_dir = file(gff_dir_raw)
    meta_fnp = file(meta_fnp_raw)
    output_dir = file(output_dir_raw)
    //
    // Set up for validation
    //
    errors = []


    // Map from internal var -> CLI-style name (for messages)
    required_params = [
        input_fastq_dir : '--input_fastq_dir',
        primers_fnp     : '--primers_fnp',
        genome_dir      : '--genome_dir',
        gff_dir         : '--gff_dir',
        output_dir      : '--outdir',
    ]

    // Map from internal var -> actual value passed to subworkflow
    inputs = [
        input_fastq_dir : input_fastq_dir,
        primers_fnp     : primers_fnp,
        genome_dir      : genome_dir_raw,
        gff_dir         : gff_dir,
        output_dir      : output_dir
    ]
    //
    // 2) Existence checks for paths (only if non-blank)
    //
    path_checks = [
        input_fastq_dir : "directory",
        primers_fnp     : "file",
        genome_dir      : "directory",
        gff_dir         : "directory"
    ]

    path_checks.each { key, type ->
        def raw = inputs[key]
        def obj = file(raw)
        if (!obj.exists()) {
            errors << "Path does not exist for ${required_params[key]}: '${raw}'"
        } else if (type == "directory" && !obj.isDirectory()) {
            errors << "Expected a directory for ${required_params[key]} but found a file: '${raw}'"
        } else if (type == "file" && !obj.isFile()) {
            errors << "Expected a file for ${required_params[key]} but found a directory: '${raw}'"
        }
    }

    //
    // 2a) A custom reference directory replaces the generated refSeqs for both filtering
    // the extracted reads and renaming the population haplotypes. A target missing from it
    // is neither filtered nor renamed so warn about that rather than leaving it to be noticed
    //
    def custom_ref_seqs_dir = params.illumina_clustering_ref_seqs_dir ? file(params.illumina_clustering_ref_seqs_dir) : null
    if (custom_ref_seqs_dir != null) {
        if (!custom_ref_seqs_dir.exists()) {
            errors << "Path does not exist for --illumina_clustering_ref_seqs_dir: '${custom_ref_seqs_dir}'"
        } else if (!custom_ref_seqs_dir.isDirectory()) {
            errors << "Expected a directory for --illumina_clustering_ref_seqs_dir but found a file: '${custom_ref_seqs_dir}'"
        } else if (primers_fnp.isFile()) {
            def primer_targets = primers_fnp.readLines().drop(1).findAll { line -> line.trim() }.collect { line -> line.trim().split(/\s+/)[0] }
            def missing_ref_seqs = primer_targets.findAll { tar -> !file("${custom_ref_seqs_dir}/${tar}.fasta").exists() }
            if (missing_ref_seqs) {
                log.warn "--illumina_clustering_ref_seqs_dir has no <target>.fasta for these targets so they won't be filtered or renamed: ${missing_ref_seqs.join(", ")}"
            }
        }
    }

    //
    // 2b) Variant calling requires a primary genome. If it is left unset the
    // default value (false) is interpolated into the file names, so the
    // workflow tries to load "false.gff" / "false_inner.bed" and fails with a
    // confusing missing-file error far downstream.
    //
    if (params.do_variant_calling) {
        def vc_genome = (params.vc_primary_genome == null) ? "" : params.vc_primary_genome.toString().trim()
        if (vc_genome == "" || vc_genome.toLowerCase() == "false") {
            errors << "--vc_primary_genome must be supplied when --do_variant_calling is set"
        } else {
            def gff_obj = file("${gff_dir}/${vc_genome}.gff")
            if (!gff_obj.exists()) {
                errors << "Variant calling GFF not found for --vc_primary_genome '${vc_genome}': '${gff_obj}' (expected in --gff_dir)"
            }
        }
        variantCallGenomes().each { genome ->
            ["${genome_dir_raw}/${genome}.fasta", "${gff_dir}/${genome}.gff"].each { fnp ->
                if (!file(fnp).exists()) {
                    errors << "Variant calling genome file not found for '${genome}': '${fnp}' (--vc_primary_genome and --vc_other_genomes need a fasta in --genome_dir and a gff in --gff_dir)"
                }
            }
        }
    }

    def input_recursive = params.illumina_input_recursive.toString().toBoolean()
    def strip_suffix = params.illumina_strip_sample_suffix.toString().toBoolean()
    // one fastq per sample rather than pairs, e.g. pairs merged before they were uploaded to the SRA
    def single_end = params.illumina_single_end.toString().toBoolean()
    // optional list of the samples to process (--amplicon_samples_keep_file), null processes everything
    def full_sample_key = SampleKey.load(SampleKey.keyFnp(params))
    def samples_keep = SampleSelection.load(params.amplicon_samples_keep_file)
    def keep_input = { name -> SampleSelection.selectsInput(samples_keep, full_sample_key, name) }
    errors += single_end ?
        IlluminaInput.validateSingleEnd(input_fastq_dir, input_recursive, strip_suffix, full_sample_key.keySet(), keep_input) :
        IlluminaInput.validate(input_fastq_dir, input_recursive, strip_suffix, full_sample_key.keySet(), keep_input)
    def missing_input = IlluminaInput.missingInputMessage(input_fastq_dir, input_recursive, strip_suffix, full_sample_key.keySet(), single_end, keep_input)
    if (missing_input) {
        errors << missing_input
    }

    // population clustering fails on samples that aren't in the meta, so check before any work is done
    def meta_problems = SampleMeta.validate(meta_fnp)
    if (meta_problems.isEmpty()) {
        def selected_key = SampleSelection.filterKey(samples_keep, full_sample_key)
        def input_names = single_end ?
            IlluminaInput.singleEndSampleNames(input_fastq_dir, input_recursive, strip_suffix, full_sample_key.keySet()) :
            IlluminaInput.sampleNames(input_fastq_dir, input_recursive, strip_suffix, full_sample_key.keySet())
        def sample_names = input_names
            .findAll { input -> SampleSelection.selectsInput(samples_keep, full_sample_key, input) }
            .collectMany { input -> SampleKey.rowsForInput(selected_key, input).collect { row -> row.sample } }
        def missing_meta = SampleMeta.missingMessage(SampleMeta.load(meta_fnp), sample_names)
        if (missing_meta) {
            meta_problems << missing_meta
        }
    }
    errors += meta_problems

    // without --illumina_clustering_paired_end_length the read length is guessed from the fastqs, outlier samples are
    // excluded and a mix of read lengths stops the run (see lib/IlluminaReadLength.groovy)
    def read_lengths = [:]
    def read_length_choice = null
    if (!single_end && !paired_end_length && input_fastq_dir.isDirectory() && !missing_input) {
        def pairs = IlluminaInput.samplePairs(input_fastq_dir, input_recursive, strip_suffix, full_sample_key.keySet())
            .findAll { name, _fastqs -> SampleSelection.selectsInput(samples_keep, full_sample_key, name) }
        read_lengths = IlluminaReadLength.measure(pairs)
        read_length_choice = IlluminaReadLength.choose(read_lengths,
            params.illumina_read_length_outlier_frac.toString().toDouble(),
            params.illumina_read_length_tolerance.toString().toInteger())
        if (read_length_choice.error) {
            // the output isn't reset yet, the per length sample lists are written so the run can be split up
            def hint = ""
            if (read_length_choice.groups.size() > 1) {
                IlluminaReadLength.write(read_lengths, read_length_choice, output_dir)
                hint = ", e.g. with --amplicon_samples_keep_file set to each of the readLengthSamples_*.txt files in ${output_dir}/meta (sample lengths in readLengths.tsv)"
            }
            errors << "${read_length_choice.error}${hint}"
        }
    }
    def excluded_samples = read_length_choice != null ? (read_length_choice.excluded as Set) : ([] as Set)

    if (params.illumina_clustering_read_qc) {
        if (single_end) {
            errors << "--illumina_clustering_read_qc doesn't handle --illumina_single_end input, the read QC needs fastq pairs"
        } else {
            errors += ReadQc.validate(params, genome_dir_raw, SampleSelection.filterKey(samples_keep, full_sample_key))
        }
    }

    //
    // 3) Fail fast if validation failed
    //
    if (!errors.isEmpty()) {
        def joined = errors.collect {it -> "  - ${it}" }.join("\n")
        error """
Input validation failed in subworkflow ILLUMINA_AMPLICON_CLUSTERING:

${joined}

Please correct the above issues and re-run.
"""
    }

    def outdir = output_dir.toString().trim()

    //check if inputs exists


    //
    // Create output directory (overwrite if exists), keeping genomes downloaded into it
    //
    def results_dir_obj = file(outdir)
    OutputDir.clear(results_dir_obj, PlasmodiumGenomes.enabled(params) ? PlasmodiumGenomes.rootDir(params) : null, params.trace_timestamp, [workflow.launchDir, workflow.workDir])
    results_dir_obj.mkdirs()

    if (read_length_choice != null) {
        IlluminaReadLength.write(read_lengths, read_length_choice, results_dir_obj)
        log.info "guessed the paired end read length from the input: 2x${read_length_choice.length}, per sample lengths in ${output_dir}/meta/readLengths.tsv"
        read_length_choice.warnings.each { warning -> log.warn warning }
    }
    def analysis_read_length = read_length_choice != null ? read_length_choice.length : paired_end_length


    def primer_info_dir = file("${output_dir}/primerInfo")
    primer_info_dir.mkdirs()

    def meta_info_dir = file("${output_dir}/meta")
    meta_info_dir.mkdirs()

    def extraction_reports_dir = file("${output_dir}/extractionReports")
    extraction_reports_dir.mkdirs()
    def final_results_dir = file("${output_dir}/finalResults")
    final_results_dir.mkdirs()

    // optional sample key, input name -> rows of sample, replicate and barcodes (see lib/SampleKey.groovy),
    // narrowed to the selected samples when there's a samples keep file
    def sample_key = SampleSelection.filterKey(samples_keep, full_sample_key)
    def keyed_names = SampleKey.keyedNames(full_sample_key)
    // barcoded inputs get their own id file with only their MIDs, named by replicate so the extractor
    // writes <target><replicate>.fastq.gz for them
    def mid_id_dir = file("${meta_info_dir}/midIdFiles")
    def barcoded_inputs = sample_key.findAll { _input, rows -> rows[0].fbarcode }
    barcoded_inputs.each { input, rows ->
        SampleKey.writeIdFile(primers_fnp, rows, "${mid_id_dir}/${input}_ids.tsv")
    }
    def all_mids_id_fnp = SampleKey.writeCombinedIdFile(primers_fnp, sample_key, "${mid_id_dir}/allMids_ids.tsv")
    // MIDs take up part of the reads, so the overlap statuses take the longest barcodes into account, otherwise
    // targets that no longer overlap enough to stitch are lost instead of being clustered as <target>-R1 and <target>-R2
    def barcode_size = sample_key.values().flatten().collect { row -> row.fbarcode.size() + row.rbarcode.size() }.max() ?: 0

    primers_fnp_ch = genomes_ready.map { _ready -> primers_fnp }


    // single end reads cover the whole amplicon, so the read length is set long enough that every target is
    // treated as overlapping, which keeps whole target refSeqs rather than the <target>-R1/-R2 ones of NoOverLap targets
    def target_info_read_length = single_end ? IlluminaInput.singleEndReadLength : analysis_read_length
    GEN_TARGET_INFO_FROM_GENOMES_ILLUMINA(primers_fnp_ch, primer_info_dir.toString(), genome_dir, gff_dir, target_info_read_length, barcode_size, primers_errors_allowed, params.max_cpus)

    //@todo, concatenate lanes if multiple present
    // sample name, its fastqs (a pair, or one with --illumina_single_end), and the name before the suffix is stripped
    def named_fastqs_ch = single_end ?
        channel.fromPath(IlluminaInput.singleEndGlob(input_fastq_dir, input_recursive))
            .map { fastq -> tuple(IlluminaInput.singleEndSampleName(fastq, strip_suffix, full_sample_key.keySet()), [fastq], IlluminaInput.singleEndSampleName(fastq, false, [] as Set)) } :
        channel.fromFilePairs(IlluminaInput.pairGlobs(input_fastq_dir, input_recursive))
            .map { pair_prefix, reads -> tuple(IlluminaInput.sampleName(pair_prefix, reads[0], strip_suffix, full_sample_key.keySet()), reads, pair_prefix) }
    fastq_input_ch = named_fastqs_ch
        .filter { sample_id, _reads, _pair_prefix -> SampleSelection.selectsInput(samples_keep, full_sample_key, sample_id) && !excluded_samples.contains(sample_id) }
        .map { sample_id, reads, _pair_prefix -> tuple(sample_id, reads) }
    if (samples_keep != null) {
        named_fastqs_ch.toList().subscribe { pairs ->
            def unmatched = SampleSelection.unmatched(samples_keep, full_sample_key, pairs.collect { pair -> pair[0] })
            if (unmatched) {
                def prefix_hits = unmatched.findAll { name -> pairs.any { pair -> pair[2] == name } }
                def hint = prefix_hits.isEmpty() ? "" :
                    ". ${prefix_hits.join(", ")} match fastq prefixes that keep the illumina suffix, list the sample names instead (see --illumina_strip_sample_suffix)"
                log.warn "--amplicon_samples_keep_file names that don't match any input sample and won't be processed: ${unmatched.join(", ")}${hint}"
            }
        }
        fastq_input_ch = fastq_input_ch.ifEmpty { error "None of the samples in --amplicon_samples_keep_file match an input fastq in --input_fastq_dir: '${input_fastq_dir}'" }
    }
    // with MIDs the flags are guessed with every barcode in the key so the MIDs are taken into account;
    // only the fastq pairs being processed are looked at, other files in the input directory can trip up SeekDeep
    def flag_generator_inputs_ch = fastq_input_ch
        .flatMap { _sample_id, reads -> reads.collect { fastq -> FlagGeneratorInputs.line(input_fastq_dir, fastq, fastq.name) } }
        .collectFile(name: "flag_generator_inputs.tsv", newLine: true, sort: true)
    AMPLICON_CLUSTER_AUTO_SEEKDEEP_FLAG_GENERATOR(input_fastq_dir, flag_generator_inputs_ch, all_mids_id_fnp ? file(all_mids_id_fnp) : primers_fnp_ch, single_end ? "illumina-singleend" : "illumina", params.max_cpus, extraction_reports_dir.toString(), "")
    if (!sample_key.isEmpty()) {
        fastq_input_ch.map { sample_id, _reads -> sample_id }.collect().subscribe { names ->
            def unmatched = sample_key.keySet().findAll { input -> !names.contains(input) && !excluded_samples.contains(input) }.sort()
            if (unmatched) {
                log.warn "sample key inputs that don't match any input fastq and won't be used: ${unmatched.join(", ")}"
            }
        }
    }
    // the reference sequences for filtering the extracted reads and renaming the population haplotypes
    def ref_seqs_dir_ch = custom_ref_seqs_dir != null ?
        channel.value(custom_ref_seqs_dir) :
        GEN_TARGET_INFO_FROM_GENOMES_ILLUMINA.out.for_seek_deep_info.map{ seek_deep_info_dir ->
            file("${seek_deep_info_dir}/refSeqs")}

    input_to_extractor = fastq_input_ch.combine(GEN_TARGET_INFO_FROM_GENOMES_ILLUMINA.out.for_seek_deep_info)
            .combine(AMPLICON_CLUSTER_AUTO_SEEKDEEP_FLAG_GENERATOR.out.out_seekdeep_extractor_flags)
            .combine(ref_seqs_dir_ch)
            .map{sample_id, reads, info_dir, auto_flags_fnp, ref_seqs_dir ->
                // an input left out of the key is a sample named after itself, which can't also be a keyed name
                if (!sample_key.containsKey(sample_id) && keyed_names.contains(sample_id)) {
                    error "input ${sample_id} isn't in the sample key but is the name of a sample or replicate in it, add it to the key"
                }
                def id_fnp = barcoded_inputs.containsKey(sample_id) ? file("${mid_id_dir}/${sample_id}_ids.tsv") : primers_fnp
                // the single end extractor doesn't stitch pairs so it has no use for the overlap statuses
                single_end ?
                    tuple(
                        reads[0],
                        sample_id,
                        id_fnp,
                        file("${info_dir}/lenCutOffs.txt"),
                        auto_flags_fnp,
                        ref_seqs_dir,
                        params.illumina_clustering_filter_extracted_reads,
                    ) :
                    tuple(
                        reads[0],
                        reads[1],
                        sample_id,
                        id_fnp,
                        file("${info_dir}/overlapStatuses.txt"),
                        file("${info_dir}/lenCutOffs.txt"),
                        auto_flags_fnp,
                        ref_seqs_dir,
                        params.illumina_clustering_filter_extracted_reads,
                    )
            }

    //illumina extractor, the single end one writes the same reports minus the pair processing ones
    def extractor_sample_dir_ch
    def extraction_profile_ch
    def extraction_stats_ch
    def failed_primer_counts_ch
    def process_pair_counts_ch
    def primer_dimer_counts_ch
    if (single_end) {
        ILLUMINA_SINGLE_END_EXTRACTOR(input_to_extractor)
        extractor_sample_dir_ch = ILLUMINA_SINGLE_END_EXTRACTOR.out.sample_dir
        extraction_profile_ch = ILLUMINA_SINGLE_END_EXTRACTOR.out.extraction_profile_per_target | collect
        extraction_stats_ch = ILLUMINA_SINGLE_END_EXTRACTOR.out.extraction_stats | collect
        failed_primer_counts_ch = ILLUMINA_SINGLE_END_EXTRACTOR.out.failed_primer_counts | collect
        process_pair_counts_ch = channel.value([])
        primer_dimer_counts_ch = channel.value([])
    } else {
        ILLUMINA_EXTRACTOR(input_to_extractor)
        extractor_sample_dir_ch = ILLUMINA_EXTRACTOR.out.sample_dir
        extraction_profile_ch = ILLUMINA_EXTRACTOR.out.extraction_profile_per_target | collect
        extraction_stats_ch = ILLUMINA_EXTRACTOR.out.extraction_stats | collect
        failed_primer_counts_ch = ILLUMINA_EXTRACTOR.out.failed_primer_counts | collect
        process_pair_counts_ch = ILLUMINA_EXTRACTOR.out.process_pair_counts | collect
        primer_dimer_counts_ch = ILLUMINA_EXTRACTOR.out.primer_dimer_counts | collect
    }

    //concatenate extraction files
    CONCATENATE_ILLUMINA_EXTRACTOR(
        extraction_profile_ch,
        extraction_stats_ch,
        failed_primer_counts_ch,
        process_pair_counts_ch,
        primer_dimer_counts_ch,
        extraction_reports_dir.toString()
    )

    if (params.illumina_clustering_read_qc) {
        def host_genome = params.illumina_read_qc_host_genome_fnp ? file(params.illumina_read_qc_host_genome_fnp) : null
        AMPLICON_READ_QC(
            fastq_input_ch.toSortedList { a, b -> a[0] <=> b[0] }.map { fastq_pairs -> ReadQc.samplesTuple(fastq_pairs) },
            primers_fnp_ch,
            GEN_TARGET_INFO_FROM_GENOMES_ILLUMINA.out.for_seek_deep_info,
            GEN_TARGET_INFO_FROM_GENOMES_ILLUMINA.out.locations_by_genome,
            ref_seqs_dir_ch,
            genome_dir,
            params.illumina_read_qc_primary_genome,
            host_genome != null ? host_genome.getParent() : file(params.empty_file_fnp),
            host_genome != null ? host_genome.getName() : "",
            AMPLICON_CLUSTER_AUTO_SEEKDEEP_FLAG_GENERATOR.out.out_seekdeep_extractor_flags,
            params.max_cpus,
            "${output_dir}/readQC"
        )
    }

    //get the targets that have coverage
    def targets = GEN_TARGET_INFO_FROM_GENOMES_ILLUMINA.out.targets_with_extractions
        .splitText()
        .map{samp ->
            samp.trim() // Remove any whitespace
            }


    // create a list of input to cluster for the input that actually exists
    // Targets with no read overlap (NoOverLap status) are extracted as unstitched pairs
    // (<target><sample>_R1.fastq.gz and <target><sample>_R2.fastq.gz) and, as in setUpTarAmpAnalysis,
    // are clustered as two separate targets named <target>-R1 and <target>-R2
    // An input holds a single sample, or several MID tagged ones when it has barcodes in the sample key.
    // Each sample/replicate is clustered on its own and population clustering combines the replicates of a sample
    def clustered_inputs_with_key = targets.combine(extractor_sample_dir_ch)
        .flatMap { tar, input, sampdir ->
            SampleKey.rowsForInput(sample_key, input).collectMany { row ->
                def found_inputs = []
                def extracted_tar_sample_fnp = file("${sampdir}/${tar}${row.extraction_name}.fastq.gz")
                if( extracted_tar_sample_fnp.exists() ){
                    found_inputs << [extracted_tar_sample_fnp, tar]
                } else {
                    ["R1", "R2"].each { mate ->
                        def mate_fnp = file("${sampdir}/${tar}${row.extraction_name}_${mate}.fastq.gz")
                        if( mate_fnp.exists() ){
                            found_inputs << [mate_fnp, "${tar}-${mate}".toString()]
                        }
                    }
                }

                // emit BOTH: the clustering tuple + the sample key line
                found_inputs.collect { fnp, clus_tar ->
                    tuple(
                        tuple(fnp, row.sample, row.replicate, clus_tar, params.illumina_clustering_error_profile),
                        SampleKey.keyLine(row)
                    )
                }
            }
        }

    // split into the two channels we want
    def input_to_clustering = clustered_inputs_with_key.map { entry -> entry[0] }

    // write the sample key for the samples that had extracted reads
    def sample_key_lines_ch = clustered_inputs_with_key.map { entry -> entry[1] }
        .unique()
        .collect()

    WRITE_AMPLICON_SAMPLE_KEY(sample_key_lines_ch, meta_info_dir.toString())
    //cluster per target per sample
    AMPLICON_CLUSTER_BY_EXPECTED_ERRORS(input_to_clustering)


    // // Use Groovy to count the files in the directory matching the glob pattern
    // // def fastq_count = file("${input_fastq_dir}/*.fastq.gz").size()
    // // log.info "fastq_count is ${fastq_count}"
    // // Get the count of fastq files
    // // def fastq_count = fastq_files.size()
    def input_to_population_clustering = AMPLICON_CLUSTER_BY_EXPECTED_ERRORS.out.output_results
        //.groupTuple(by : 1, size: fastq_input_ch.count())
        // .groupTuple(by : 1, size: fastq_count)
        .groupTuple(by : 1)
        .combine(ref_seqs_dir_ch)
        .map { _samples, target, target_fastqs, ref_seqs_dir ->
                tuple(
                    target_fastqs, // List of fastq files for this target
                    target,
                    params.illumina_clustering_population_ncpus,
                    meta_fnp,
                    // GEN_TARGET_INFO_FROM_GENOMES_ILLUMINA.out.for_seek_deep_info,
                    ref_seqs_dir,
                    params.illumina_clustering_min_sample_read_count,
                    primers_fnp,
                    params.pmo_panel_name
                )
        }
    // the genome each target is variant called against, the first of vc_primary_genome and vc_other_genomes it's in
    def target_genomes_ch = channel.value([:])
    def assigned_genomes_ch = channel.value(file(params.empty_file_fnp))
    if (params.do_variant_calling) {
        ASSIGN_TARGET_GENOMES(GEN_TARGET_INFO_FROM_GENOMES_ILLUMINA.out.locations_by_genome, variantCallGenomes().join(","), primer_info_dir.toString())
        assigned_genomes_ch = ASSIGN_TARGET_GENOMES.out.assigned
        target_genomes_ch = assigned_genomes_ch.map { assigned_dir -> readTargetGenomes(assigned_dir) }
    }
    def input_to_population_clustering_with_genome = input_to_population_clustering
        .combine(target_genomes_ch)
        .map { entry ->
            def target_genomes = entry[-1]
            def pop_input = entry[0..-2]
            pop_input + [variantCallGenomeFor(target_genomes, pop_input[1])]
        }
    // population clustering
    // population clustering calls variants on the final haplotypes when variant calling is on
    def vc_known_amino_acid_changes_fnp = params.empty_file_fnp
    if(file("${genome_dir.getParent()}/info/drug_resistant_aaPositions.tsv").exists()){
        vc_known_amino_acid_changes_fnp = file("${genome_dir.getParent()}/info/drug_resistant_aaPositions.tsv")
    }
    def vc_setup_ch = noPopClusteringVariantCalls()
    if (params.do_variant_calling) {
        def vc_args = popClusteringVariantCallArgs(!params.vc_no_pairwise_comps)
        vc_setup_ch = assigned_genomes_ch.map{ assigned_dir ->
            tuple(genome_dir, params.vc_primary_genome, gff_dir, file(vc_known_amino_acid_changes_fnp), assigned_dir, vc_args)}
    }
    AMPLICON_POPULATION_CLUSTERING(input_to_population_clustering_with_genome, vc_setup_ch)

    //gather all clustered results
    CONCATENATE_AMPLICON_POPULATION_CLUSTERING(
        AMPLICON_POPULATION_CLUSTERING.out.clustering_results | collect,
        AMPLICON_POPULATION_CLUSTERING.out.sample_clusters_info | collect,
        final_results_dir.toString())

    //one PMO for all the targets with each target's genome location and genes, and the sample meta
    MERGE_AMPLICON_PMOS(
        AMPLICON_POPULATION_CLUSTERING.out.pmo | collect,
        meta_fnp,
        GEN_TARGET_INFO_FROM_GENOMES_ILLUMINA.out.locations_by_genome,
        genome_dir,
        gff_dir,
        pmoPreferredGenomes(),
        final_results_dir.toString())

    if (params.do_variant_calling){

        def variant_call_dir = file("${final_results_dir}/variantCalls")

        //the reports across targets from the calls population clustering made, one set per genome, the primary genome's in variantCalls
        def combine_input = AMPLICON_POPULATION_CLUSTERING.out.variant_calls
            .groupTuple()
            .combine(assigned_genomes_ch)
            .multiMap { genome, target_calls, assigned_dir ->
                bed: file("${assigned_dir}/${genome}_variantCall.bed")
                genome: genome
                gff: file("${gff_dir}/${genome}.gff")
                known: genome == params.vc_primary_genome ? file(vc_known_amino_acid_changes_fnp) : file(params.empty_file_fnp)
                calls: target_calls
                pub_dir: genome == params.vc_primary_genome ? variant_call_dir.toString() : "${variant_call_dir}/otherGenomes/${genome}".toString()
            }
        COMBINE_VARIANT_CALLS (
            combine_input.bed,
            CONCATENATE_AMPLICON_POPULATION_CLUSTERING.out.all_selected_clusters_info,
            genome_dir,
            combine_input.genome,
            combine_input.gff,
            combine_input.known,
            params.vc_variant_frequency_cut_off,
            params.vc_variant_occurrence_cut_off,
            meta_fnp,
            combine_input.calls,
            "",
            "",
            combine_input.pub_dir,
            params.vc_extra_args
        )
        AMPLICON_CREATE_DASHBOARDS(file("${output_dir}").toString(),
            file("${projectDir}/etc/illumina_clustering_report.qmd"),
            params.nanopore_render_clustering_report,
            COMBINE_VARIANT_CALLS.out.reports.collect().map { reports -> reports[0] },
            CONCATENATE_ILLUMINA_EXTRACTOR.out.all_extraction_stats
        )
    } else {
        AMPLICON_CREATE_DASHBOARDS(file("${output_dir}").toString(),
            file("${projectDir}/etc/illumina_clustering_report.qmd"),
            params.nanopore_render_clustering_report,
            CONCATENATE_AMPLICON_POPULATION_CLUSTERING.out.all_selected_clusters_info,
            CONCATENATE_ILLUMINA_EXTRACTOR.out.all_extraction_stats
        )
    }



    workflow.onComplete {
        def outputDir = file("${output_dir}/run")
        if (!outputDir.exists()) {
            outputDir.mkdirs()
        }
        record_ILLUMINA_AMPLICON_CLUSTERING_params()
        record_ILLUMINA_AMPLICON_CLUSTERING_runtime()
        completionSummary(false)
    }
}  //ILLUMINA_AMPLICON_CLUSTERING



def record_ILLUMINA_AMPLICON_CLUSTERING_params() {
    def output = file("${params.outdir}/run/parameters.tsv")
    output.withWriter { writer ->
        params.each { k, v ->
            writer.println("${k}\t${v}")}
    }
}


/* Record runtime information
 *
 * Records runtime and environment information and writes summary to a tabulated (tsv) file
 *
 */
def record_ILLUMINA_AMPLICON_CLUSTERING_runtime() {

    def output = file("${params.outdir}/run/runtime.tsv")
    output.withWriter { writer ->
        writer.println("PipelineVersion\t${workflow.manifest.version}")
        writer.println("ContainerEngine\t${workflow.containerEngine}")
        writer.println("Duration\t${workflow.duration}")
        writer.println("CommandLine\t${workflow.commandLine}")
        writer.println("CommitId\t${workflow.commitId}")
        writer.println("Complete\t${workflow.complete}")
        writer.println("ConfigFiles\t${workflow.configFiles.join(', ')}")
        writer.println("Container\t${workflow.container}")
        writer.println("ErrorMessage\t${workflow.errorMessage}")
        writer.println("ErrorReport\t${workflow.errorReport}")
        writer.println("ExitStatus\t${workflow.exitStatus}")
        writer.println("HomeDir\t${workflow.homeDir}")
        writer.println("LaunchDir\t${workflow.launchDir}")
        writer.println("Manifest\t${workflow.manifest}")
        writer.println("Profile\t${workflow.profile}")
        writer.println("ProjectDir\t${workflow.projectDir}")
        writer.println("Repository\t${workflow.repository}")
        writer.println("Resume\t${workflow.resume}")
        writer.println("Revision\t${workflow.revision}")
        writer.println("RunName\t${workflow.runName}")
        writer.println("ScriptFile\t${workflow.scriptFile}")
        writer.println("ScriptId\t${workflow.scriptId}")
        writer.println("ScriptName\t${workflow.scriptName}")
        writer.println("SessionId\t${workflow.sessionId}")
        writer.println("Start\t${workflow.start}")
        writer.println("StubRun\t${workflow.stubRun}")
        writer.println("Success\t${workflow.success}")
        writer.println("UserName\t${workflow.userName}")
        writer.println("WorkDir\t${workflow.workDir}")
        writer.println("NextflowBuild\t${nextflow.build}")
        writer.println("NextflowTimestamp\t${nextflow.timestamp}")
        writer.println("NextflowVersion\t${nextflow.version}")
    }
}
