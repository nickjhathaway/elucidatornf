process MIPWRANGLER_MERGE_BATCHES {
    label 'process_single'

    publishDir { "${pub_dir}" }, mode: params.publish_dir_mode, overwrite: true, saveAs: { fnp -> file(fnp).name }

    input:
    path batch_files, stageAs: "batches/*"
    path stats_files, stageAs: "perSample/*"
    path mip_arms_fnp
    path(meta_fnp, name: 'meta.tsv')
    val pub_dir

    output:
    path "finalResults/PMO.json.gz", emit: pmo
    path "finalResults/allInfo.tab.txt.gz", emit: all_info
    path "finalResults/sampleClusters.tab.txt.gz", emit: sample_clusters
    path "finalResults/targetStats.tsv.gz", emit: target_stats
    path "finalResults/sampleStats.tsv.gz", emit: sample_stats
    path "finalResults/mergeLog.json", emit: log

    script:
    // final tables and the PMO (reads and UMIs per haplotype, read counts by stage per sample and mip family)
    def extra_args = task.ext.args ?: ''
    def panel_arg = params.mipwrangler_pmo_panel_name ? "--pmoPanelName ${params.mipwrangler_pmo_panel_name}" : ''
    """
    meta_arg=""
    if [ -s "\$(readlink -f ${meta_fnp})" ]; then
        meta_arg="--samplesMeta ${meta_fnp} --samplesMetaSampleCol ${params.mipwrangler_meta_sample_col}"
    fi
    ${params.mipwrangler_exe} mipMergeBatches \\
        --batchDir batches \\
        --perSampleDir perSample \\
        --mipArmsFilename ${mip_arms_fnp} \\
        --outDir finalResults \\
        \${meta_arg} ${panel_arg} ${extra_args}
    """
}
