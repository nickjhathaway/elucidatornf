process AMPLICON_CREATE_DASHBOARDS{
    label 'process_single'

    // the report template is copied into the work dir and published from there: a container only has the work dir
    // and the inputs mounted, so writing straight to outdir fails with -profile docker/apptainer
    publishDir { "${outdir}" }, mode: 'copy', overwrite: true, pattern: "*.qmd"

    input:
    val outdir // the output directory as a string, as a path its modified time ends up in the hash and publishing changes that
    path basic_reports_qmd, stageAs: "template/*"
    val render_report
    path pop_clustering_res_targets_with_results
    path extraction_results

    output:
    path "*.qmd"
    path "*.html", optional: true

    script:

    if (render_report){
        // rendering reads the published results, so it runs in outdir and needs outdir reachable from the task
        // (no container, or outdir bound into it)
        """
        report_name=\$(basename ${basic_reports_qmd})
        cp ${basic_reports_qmd} "\$report_name"
        cp "\$report_name" "${outdir}/"
        cd "${outdir}"
        quarto render "\$report_name" --no-cache
        """
    } else {
        """
        report_name=\$(basename ${basic_reports_qmd})
        cp ${basic_reports_qmd} "\$report_name"
        """
    }
}
