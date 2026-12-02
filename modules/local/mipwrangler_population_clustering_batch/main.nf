process MIPWRANGLER_POPULATION_CLUSTERING_BATCH {
    tag "${batch_name}"
    label 'process_medium'

    input:
    tuple val(batch_name), val(families)
    path per_sample_files, stageAs: "perSample/*"
    path mip_arms_fnps, stageAs: "mipArms/*"
    path(meta_fnp, name: 'meta.tsv')

    output:
    path "batches/${batch_name}.allInfo.tab.txt.gz", emit: all_info
    path "batches/${batch_name}.sampleClusters.tab.txt.gz", emit: sample_clusters
    path "batches/${batch_name}.contamination.tsv.gz", emit: contamination, optional: true
    path "batches/${batch_name}.log.json", emit: log

    script:
    // one or several (combined panels) arms tables
    def mip_arms_arg = (mip_arms_fnps instanceof List ? mip_arms_fnps : [mip_arms_fnps]).collect { fnp -> fnp.toString() }.join(',')
    // contamination correction, per sample clustering (unless mipProcessSample did it) and population clustering for a batch of mip families
    def extra_args = task.ext.args ?: ''
    def contam_arg = params.mipwrangler_no_contam_correction.toString().toBoolean() ? '--noContamCorrection' : ''
    def clustering_arg = params.mipwrangler_clustering_args ? "--clusteringArgs='${params.mipwrangler_clustering_args}'" : ''
    def pop_clustering_arg = params.mipwrangler_pop_clustering_args ? "--popClusteringArgs='${params.mipwrangler_pop_clustering_args}'" : ''
    // start only as many families as fit in the memory this task was given, unless the arguments set it
    def open_arg = ''
    def open_fraction = params.mipwrangler_open_memory_fraction as double
    if (task.memory && open_fraction > 0 && !extra_args.contains('--maxOpenMemoryGb')) {
        open_arg = "--maxOpenMemoryGb ${String.format('%.3f', Math.max(0.001d, task.memory.toMega() / 1024.0d * open_fraction))}"
    }
    """
    printf '%s\\n' ${families.join(' ')} > ${batch_name}_families.txt
    meta_arg=""
    if [ -s "\$(readlink -f ${meta_fnp})" ]; then
        meta_arg="--samplesMeta ${meta_fnp}"
    fi
    ${params.mipwrangler_exe} mipPopulationClusteringBatch \\
        --batchName ${batch_name} \\
        --families ${batch_name}_families.txt \\
        --perSampleDir perSample \\
        --mipArmsFilename ${mip_arms_arg} \\
        --outDir batches \\
        --workDir ${batch_name}_work \\
        --numThreads ${task.cpus} \\
        ${open_arg} \${meta_arg} ${contam_arg} ${clustering_arg} ${pop_clustering_arg} ${extra_args}
    """
}
