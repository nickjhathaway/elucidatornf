process MIPWRANGLER_SPLIT_CUT_LENGTHS {
    label 'process_medium'

    publishDir { "${pub_dir}" }, mode: params.publish_dir_mode, overwrite: true, saveAs: { fnp -> file(fnp).name }

    input:
    path fastqs, stageAs: "fastqs/*"
    path mip_arms_fnps, stageAs: "mipArms/*"
    val split_read_length // the longest cut, the read length mipProcessSample is given
    val pub_dir

    output:
    path "splitCuts/splitCutLengths.tsv", emit: cuts
    path "splitCuts/halfCutCurves.tsv", emit: curves
    path "splitCuts/splitCutLengths.log.json", emit: log

    script:
    // one or several (combined panels) arms tables
    def mip_arms_arg = (mip_arms_fnps instanceof List ? mip_arms_fnps : [mip_arms_fnps]).collect { fnp -> fnp.toString() }.join(',')
    // one cut for each R1/R2 half of the mips that aren't stitched, from every sample's reads, so all samples cut the same bases
    def extra_args = task.ext.args ?: ''
    """
    # the samples' fastqs, a sample is the text before the first _ of the name
    printf 'sample\\tfiles\\n' > sampleInputFiles.tsv
    for fq in fastqs/*.fastq.gz; do
        name=\$(basename "\$fq")
        printf '%s\\t%s\\n' "\${name%%_*}" "\$PWD/\$fq"
    done | sort -k1,1 | awk -F'\\t' '\$1 != prev { if (NR > 1) print line; line = \$1 "\\t" \$2; prev = \$1; next } { line = line "," \$2 } END { if (NR > 0) print line }' >> sampleInputFiles.tsv

    ${params.mipwrangler_exe} mipSplitCutLengths \\
        --mipArmsFilename ${mip_arms_arg} \\
        --sampleInputFiles sampleInputFiles.tsv \\
        --outDir splitCuts \\
        --allowableErrors ${params.mipwrangler_allowable_errors} \\
        --wiggleRoom ${params.mipwrangler_wiggle_room} \\
        --minCaptureLength ${params.mipwrangler_min_capture_length} \\
        --splitReadLength ${split_read_length} \\
        --numThreads ${task.cpus} \\
        ${params.mipwrangler_split_cut_args} ${extra_args}
    """
}
