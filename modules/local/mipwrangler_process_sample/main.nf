process MIPWRANGLER_PROCESS_SAMPLE {
    tag "${sample_name}"
    label 'process_single'

    input:
    tuple val(sample_name), path(fastqs, stageAs: "fastqs/*")
    path mip_arms_fnp

    output:
    tuple val(sample_name), path("perSample/${sample_name}.barcodeCorrected.fastq.gz"), path("perSample/${sample_name}.barcodeCorrected.fastq.gz.idx"), emit: barcode_corrected
    path "perSample/${sample_name}.targetStats.tsv", emit: target_stats
    path "perSample/${sample_name}.sampleStats.tsv", emit: sample_stats
    path "perSample/${sample_name}.log.json", emit: log

    script:
    // extraction, stitching, quality filtering and barcode correction of one sample in memory
    def extra_args = task.ext.args ?: ''
    def fastq_list = fastqs.collect { fq -> fq.toString() }.join(',')
    """
    ${params.mipwrangler_exe} mipProcessSample \\
        --sample ${sample_name} \\
        --fastqs ${fastq_list} \\
        --mipArmsFilename ${mip_arms_fnp} \\
        --outDir perSample \\
        --allowableErrors ${params.mipwrangler_allowable_errors} \\
        --wiggleRoom ${params.mipwrangler_wiggle_room} \\
        --minCaptureLength ${params.mipwrangler_min_capture_length} \\
        ${params.mipwrangler_process_sample_args} ${extra_args}
    """
}
