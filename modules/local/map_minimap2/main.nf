process MAP_MINIMAP2 {

    tag "${sample_id}_align_minimap2"
    label 'process_medium_low_memory'

    input:
    tuple val(sample_id), path(genome_mmi_fnp), path(r1), path(r2)

    output:
    tuple val(sample_id), path("${sample_id}.bam")

    script:
    // unsorted: minimap2's output order keeps mates together, which is all BamFilterByChroms needs; a coordinate sort
    // would add its buffers to the index's memory and split mates apart in the filter's cache
    def aux_cpus = Math.max(1, (task.cpus as int).intdiv(4))
    def extra_args = task.ext.args ? " ${task.ext.args}" : ''
    """

    minimap2 -x sr -a --secondary=no${extra_args} -t ${task.cpus} \\
      "${genome_mmi_fnp}" "${r1}" "${r2}" \\
      2> ${sample_id}.minimap2.log.txt \\
    | samtools view -@ ${aux_cpus} -b -o ${sample_id}.bam - \\
      2> ${sample_id}.samtools.log.txt
    """

    stub:
    """
    touch ${sample_id}.bam
    """
}
