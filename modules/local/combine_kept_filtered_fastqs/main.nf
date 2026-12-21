process COMBINE_KEPT_FILTERED_FASTQS{
    tag "${sample_id} combine kept fastqs"

    label 'process_single'

    input:
    tuple val(sample_id), path(kept_host1_minimap2_r1),
                          path(kept_host1_minimap2_r2),
                          path(kept_host1_bwa_r1),
                          path(kept_host1_bwa_r2),
                          path(kept_host2_minimap2_r1),
                          path(kept_host2_minimap2_r2),
                          path(kept_host2_bwa_r1),
                          path(kept_host2_bwa_r2)

    output:
    tuple val(sample_id),
          path("${sample_id}_kept_R1.fastq.gz"),
          path("${sample_id}_kept_R2.fastq.gz")

    script:

    """
    cat ${kept_host1_minimap2_r1} ${kept_host1_bwa_r1} ${kept_host2_minimap2_r1} ${kept_host2_bwa_r1} > ${sample_id}_kept_R1.fastq.gz
    cat ${kept_host1_minimap2_r2} ${kept_host1_bwa_r2} ${kept_host2_minimap2_r2} ${kept_host2_bwa_r2} > ${sample_id}_kept_R2.fastq.gz
    """

    stub:
    """
    echo | gzip > ${sample_id}_kept_R1.fastq.gz
    echo | gzip > ${sample_id}_kept_R2.fastq.gz
    """
}


process COMBINE_KEPT_FILTERED_COUNTS{
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "*.tsv.gz"

    tag "${sample_id} combine kept counts"

    label 'process_single'

    input:
    tuple val(sample_id), val(pub_dir),
                          path(kept_host1_minimap2_filteredByChrom),
                          path(kept_host1_minimap2_totalReadCounts),
                          path(kept_host1_bwa_filteredByChrom),
                          path(kept_host1_bwa_totalReadCounts),
                          path(kept_host2_minimap2_filteredByChrom),
                          path(kept_host2_minimap2_totalReadCounts),
                          path(kept_host2_bwa_filteredByChrom),
                          path(kept_host2_bwa_totalReadCounts)

    output:
    tuple val(sample_id),
          path("${sample_id}_filteredByChrom.tsv.gz"),
          path("${sample_id}_totalReadCounts.tsv.gz")

    script:

    """
    elucidator rBind --contains _filteredByChrom.tab.txt --delim tab --header  --out ${sample_id}_filteredByChrom.tsv.gz
    elucidator rBind --contains _totalReadCounts.tab.txt --delim tab --header  --out ${sample_id}_totalReadCounts.tsv.gz
    """

    stub:
    """
    echo | gzip > ${sample_id}_filteredByChrom.tsv.gz
    echo | gzip > ${sample_id}_totalReadCounts.tsv.gz
    """
}


// any number of BamFilterByChroms count tables, row-bound into one pair of tables.
// Every row carries the pass it came from in its `filter` column, so a consumer
// selects passes from there rather than from separate files.
process COMBINE_FILTER_COUNT_TABLES {
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "*.tsv.gz"

    tag "${sample_id} combine filter counts"

    label 'process_single'

    input:
    tuple val(sample_id), val(pub_dir), path(count_tabs)

    output:
    tuple val(sample_id),
          path("${sample_id}_filteredByChrom.tsv.gz"),
          path("${sample_id}_totalReadCounts.tsv.gz")

    script:
    """
    elucidator rBind --contains _filteredByChrom.tab.txt --delim tab --header  --out ${sample_id}_filteredByChrom.tsv.gz
    elucidator rBind --contains _totalReadCounts.tab.txt --delim tab --header  --out ${sample_id}_totalReadCounts.tsv.gz
    """

    stub:
    """
    echo | gzip > ${sample_id}_filteredByChrom.tsv.gz
    echo | gzip > ${sample_id}_totalReadCounts.tsv.gz
    """
}


// any number of kept pairs, concatenated in the order given
process COMBINE_KEPT_FASTQ_PAIRS {
    tag "${sample_id} combine ${out_name} fastqs"

    label 'process_single'

    input:
    tuple val(sample_id), path(r1s), path(r2s), val(out_name)

    output:
    tuple val(sample_id),
          path("${sample_id}_${out_name}_R1.fastq.gz"),
          path("${sample_id}_${out_name}_R2.fastq.gz")

    script:
    """
    cat ${r1s.join(' ')} > ${sample_id}_${out_name}_R1.fastq.gz
    cat ${r2s.join(' ')} > ${sample_id}_${out_name}_R2.fastq.gz
    """

    stub:
    """
    echo | gzip > ${sample_id}_${out_name}_R1.fastq.gz
    echo | gzip > ${sample_id}_${out_name}_R2.fastq.gz
    """
}
