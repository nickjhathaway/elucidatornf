// Species separation for wgs_preprocess_plasmodium.nf; see docs/design/plasmodium_species_screen.md (C3)

process SPECIES_SEPARATE {

    tag "${sample_id}_species_separation"
    label 'process_medium_low_memory'
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "*.tsv"

    input:
    tuple val(sample_id), path(r1), path(r2), val(ambiguous_to)
    path(genome_fasta)
    path(genome_index_files)
    path(contig_labels)
    val(pub_dir)

    output:
    tuple val(sample_id), path("${sample_id}_sep_*_R1.fastq.gz"), path("${sample_id}_sep_*_R2.fastq.gz"), emit: reads
    tuple val(sample_id), path("${sample_id}_sep_speciesAssignment.tsv"), emit: counts
    tuple val(sample_id), path("${sample_id}_sep_ambiguousSets.tsv"), emit: ambiguous_sets

    script:
    def ambiguous_flag = ambiguous_to ? "--ambiguousTo ${ambiguous_to}" : ''
    // every alignment of each read (-a), in bwa's read-name order, which the assigner needs. -P: a pair bwa pairs
    // gets only one record per mate even with -a, so the assigner would score the other species 0. -K: batch size
    // fixed so mate rescue's insert-size estimate, and so the output, doesn't depend on the thread count.
    """
    bwa mem -a -P -K 100000000 -t ${task.cpus} "${genome_fasta}" "${r1}" "${r2}" 2> ${sample_id}.bwa.log.txt \\
      | samtools view -b -o ${sample_id}.all_alns.bam -

    elucidator BamAssignPairsBySpecies \\
      --bam ${sample_id}.all_alns.bam \\
      --contigLabels "${contig_labels}" \\
      --minScoreMargin ${params.species_assign_min_score_margin} \\
      ${ambiguous_flag} \\
      --out ${sample_id}_sep --overWrite

    rm ${sample_id}.all_alns.bam
    """

    stub:
    // every bin the real assigner writes, so a stub run exercises the rerouting of species the screen never saw
    """
    for b in pf pv pm poc pow pk ambiguous unmapped; do
      for r in R1 R2; do echo | gzip > ${sample_id}_sep_\${b}_\${r}.fastq.gz; done
    done
    touch ${sample_id}_sep_speciesAssignment.tsv ${sample_id}_sep_ambiguousSets.tsv
    """
}


// MAP_BWA_MARKDUP with the species carried through, so one sample's per-species BAMs stay apart downstream
process SPECIES_MAP_BWA_MARKDUP {

    tag "${sample_id}_${species}_align_bwa_markdup"
    label 'process_medium_low_memory'

    input:
    tuple val(sample_id), val(species), path(genome_fasta_fnp), path(genome_index_files), path(r1_files), path(r2_files)

    output:
    tuple val(sample_id),
            val(species),
            path("${sample_id}.sorted.bam"),
            path("${sample_id}.sorted.bam.bai"),
            path("${sample_id}.flagstat.txt"),
            path("${sample_id}.markdup_stats.txt")
    script:
    // the samtools stages overlap with bwa in the pipe, so they share the allocation
    // -K: a fixed batch size, so bwa's per-batch insert-size estimate (and the output) doesn't depend on the thread
    // count, and barely on read order
    def aux_cpus = Math.max(1, (task.cpus as int).intdiv(2))
    // the primary species can arrive as several bins (see run_wgs_preprocess_plasmodium.nf): gzip members
    // concatenate, so joining them costs a copy and no recompression
    def r1_names = (r1_files instanceof List ? r1_files : [r1_files]).collect { f -> f.name }
    def r2_names = (r2_files instanceof List ? r2_files : [r2_files]).collect { f -> f.name }
    def r1 = r1_names.size() > 1 ? "${sample_id}.joined_R1.fastq.gz" : r1_names[0]
    def r2 = r2_names.size() > 1 ? "${sample_id}.joined_R2.fastq.gz" : r2_names[0]
    def join_reads = r1_names.size() > 1
        ? "cat ${r1_names.join(' ')} > ${r1}\n    cat ${r2_names.join(' ')} > ${r2}\n"
        : ''
    """
    ${join_reads}
    bwa mem -M -K 100000000 -t ${task.cpus} \\
    -R "@RG\\tID:${sample_id}\\tLB:${sample_id}\\tPL:illumina\\tSM:${sample_id}\\tPU:${sample_id}" \\
      "${genome_fasta_fnp}" "${r1}" "${r2}" \\
      2> ${sample_id}.bwa.log.txt \\
    | samtools fixmate -@ ${aux_cpus} -m -u - - \\
      2> ${sample_id}.samtools.fixmate.log.txt \\
    | samtools sort -@ ${aux_cpus} -u -T ${sample_id}.srt_tmp - \\
      2> ${sample_id}.samtools.sort.log.txt \\
    | samtools markdup -@ ${aux_cpus} --write-index \\
      -f ${sample_id}.markdup_stats.txt \\
      - "${sample_id}.sorted.bam##idx##${sample_id}.sorted.bam.bai" \\
      2> ${sample_id}.samtools.markdup.log.txt

    samtools flagstat -@ ${task.cpus} ${sample_id}.sorted.bam > ${sample_id}.flagstat.txt
    """

    stub:
    """
    touch ${sample_id}.sorted.bam ${sample_id}.sorted.bam.bai ${sample_id}.flagstat.txt ${sample_id}.markdup_stats.txt
    """
}
