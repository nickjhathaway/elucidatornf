process MIPWRANGLER_PROCESS_SAMPLE {
    tag "${sample_name}"
    label 'process_single'

    input:
    tuple val(sample_name), path(fastqs, stageAs: "fastqs/*")
    path mip_arms_fnps, stageAs: "mipArms/*"
    val split_read_length // the length the R1/R2 halves of mips that can't be stitched are cut to, the same for every sample
    path split_cut_lengths // the cut of each half from MIPWRANGLER_SPLIT_CUT_LENGTHS, or params.empty_file_fnp to cut all to split_read_length

    output:
    // the barcode corrected reads, or with no contamination correction the sample's clusters (--clusterSamples)
    tuple val(sample_name), path("perSample/${sample_name}.{barcodeCorrected,sampleClusters}.fastq.gz"), path("perSample/${sample_name}.{barcodeCorrected,sampleClusters}.fastq.gz.idx"), emit: per_sample_reads
    path "perSample/${sample_name}.targetStats.tsv", emit: target_stats
    path "perSample/${sample_name}.sampleStats.tsv", emit: sample_stats
    path "perSample/${sample_name}.log.json", emit: log

    script:
    // one or several (combined panels) arms tables
    def mip_arms_arg = (mip_arms_fnps instanceof List ? mip_arms_fnps : [mip_arms_fnps]).collect { fnp -> fnp.toString() }.join(',')
    // extraction, stitching, quality filtering and barcode correction of one sample in memory
    def extra_args = task.ext.args ?: ''
    def fastq_list = fastqs.collect { fq -> fq.toString() }.join(',')
    def split_cuts_arg = "EMPTY_FILE.txt" == "${split_cut_lengths}" ? '' : "--splitCutLengths ${split_cut_lengths}"
    // contamination correction is the only step that needs every sample, without it each sample is clustered here
    // keep the reads held within the memory this task was given, unless the arguments set it
    def held_arg = ''
    def all_args = "${params.mipwrangler_process_sample_args} ${extra_args}"
    def held_fraction = params.mipwrangler_held_memory_fraction as double
    if (task.memory && held_fraction > 0 && !all_args.contains('--maxHeldMemoryGb')) {
        held_arg = "--maxHeldMemoryGb ${String.format('%.3f', Math.max(0.001d, task.memory.toMega() / 1024.0d * held_fraction))}"
    }
    // --mipwrangler_overlap_error_allowed unless the arguments already set it
    def overlap_arg = all_args.contains('--overLapErrorAllowed') ? '' : "--overLapErrorAllowed ${params.mipwrangler_overlap_error_allowed}"
    def cluster_arg = ''
    if (params.mipwrangler_no_contam_correction.toString().toBoolean()) {
        cluster_arg = '--clusterSamples'
        if (params.mipwrangler_clustering_args) {
            cluster_arg += " --clusteringArgs='${params.mipwrangler_clustering_args}'"
        }
    }
    """
    ${params.mipwrangler_exe} mipProcessSample \\
        --sample ${sample_name} \\
        --fastqs ${fastq_list} \\
        --mipArmsFilename ${mip_arms_arg} \\
        --outDir perSample \\
        --allowableErrors ${params.mipwrangler_allowable_errors} \\
        --wiggleRoom ${params.mipwrangler_wiggle_room} \\
        --minCaptureLength ${params.mipwrangler_min_capture_length} \\
        --splitReadLength ${split_read_length} ${split_cuts_arg} \\
        ${overlap_arg} ${held_arg} ${cluster_arg} ${params.mipwrangler_process_sample_args} ${extra_args}
    """
}
