// Plasmodium species k-mer screen (plasmodium_species_screen.nf); see docs/design/plasmodium_species_screen.md

process SPECIES_SCREEN_SUBSAMPLE {

    tag "${sample_id}_subsample"
    label 'process_single'

    input:
    tuple val(sample_id), path(reads)
    val(n_pairs)
    val(seed)

    output:
    tuple val(sample_id), path("sub_${sample_id}_R{1,2}.fastq.gz")

    script:
    def (r1, r2) = reads
    // the same seed and record count draw the same records from both mates; -2 reads each file twice instead of holding the reservoir
    """
    seqtk sample -2 -s ${seed} "${r1}" ${n_pairs} | gzip -1 > sub_${sample_id}_R1.fastq.gz
    seqtk sample -2 -s ${seed} "${r2}" ${n_pairs} | gzip -1 > sub_${sample_id}_R2.fastq.gz
    """

    stub:
    """
    echo | gzip > sub_${sample_id}_R1.fastq.gz
    echo | gzip > sub_${sample_id}_R2.fastq.gz
    """
}


process SPECIES_SCREEN_COUNT {

    tag "${sample_id}_species_screen"
    label 'process_medium'
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "*.species_screen.tab.txt"

    input:
    tuple val(sample_id), path(r1), path(r2)
    path(db_dir)
    val(pub_dir)

    output:
    tuple val(sample_id), path("${sample_id}.species_screen.tab.txt"), emit: tab
    tuple val(sample_id), path("${sample_id}.read_length.txt"), emit: read_length

    script:
    """
    elucidator countingUniqKmersFromSetsBestSet \\
      --fastq1gz "${r1}" --fastq2gz "${r2}" \\
      --kmerTable ${db_dir}/uniqueKmers.tsv.gz \\
      --breadthKmerTable ${db_dir}/breadthKmers_core.tsv.gz \\
      --sampleName ${sample_id} --hardCountOff 2 --numThreads ${task.cpus} \\
      --out ${sample_id}.species_screen.tab.txt

    # mean trimmed read length, picks the correction matrix
    zcat "${r1}" | awk -v s=${sample_id} 'NR % 4 == 2 {n++; b += length(\$0)} END {printf "%s\\t%.1f\\n", s, n ? b / n : 0}' > ${sample_id}.read_length.txt
    """

    stub:
    """
    touch ${sample_id}.species_screen.tab.txt
    printf '%s\\t150\\n' "${sample_id}" > ${sample_id}.read_length.txt
    """
}


process SPECIES_SCREEN_CALL {

    tag "species_screen_call"
    label 'process_single'
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true

    input:
    path(counts)
    path(read_lengths)
    path(db_dir)
    val(pub_dir)

    output:
    path("species_screen_species.tsv"), emit: species
    path("species_screen_calls.tsv"), emit: calls

    script:
    """
    elucidator speciesScreenCall \\
      --tabs ${counts} \\
      --readLengths ${read_lengths} \\
      --matrix ${db_dir}/matrix.tsv \\
      --genomeSizes ${db_dir}/genomeSizes.tsv \\
      --minReads ${params.species_screen_min_reads} \\
      --minBreadth ${params.species_screen_min_breadth} \\
      --minFrac ${params.species_coinfection_min_frac} \\
      --confidentReads ${params.species_screen_confident_reads} \\
      --outPrefix species_screen
    """

    stub:
    """
    printf 'sample\\tprimary\\tpresent\\n' > species_screen_calls.tsv
    printf 'sample\\tspecies\\treads\\tfrac\\n' > species_screen_species.tsv
    """
}


// one sample's calls, so a sample's downstream steps don't wait for every other sample's screen
process SPECIES_SCREEN_CALL_SAMPLE {

    tag "${sample_id}_species_screen_call"
    label 'process_single'

    input:
    tuple val(sample_id), path(counts), path(read_length)
    path(db_dir)

    output:
    tuple val(sample_id), path("${sample_id}.species_screen_species.tsv"), emit: species
    tuple val(sample_id), path("${sample_id}.species_screen_calls.tsv"), emit: calls

    script:
    """
    { printf "sample\\treadLength\\n"; cat ${read_length}; } > read_lengths.tsv
    elucidator speciesScreenCall \\
      --tabs ${counts} \\
      --readLengths read_lengths.tsv \\
      --matrix ${db_dir}/matrix.tsv \\
      --genomeSizes ${db_dir}/genomeSizes.tsv \\
      --minReads ${params.species_screen_min_reads} \\
      --minBreadth ${params.species_screen_min_breadth} \\
      --minFrac ${params.species_coinfection_min_frac} \\
      --confidentReads ${params.species_screen_confident_reads} \\
      --outPrefix ${sample_id}.species_screen
    """

    stub:
    """
    printf 'sample\\tprimary\\tpresent\\n' > ${sample_id}.species_screen_calls.tsv
    printf '%s\\tpf\\t.\\n' "${sample_id}" >> ${sample_id}.species_screen_calls.tsv
    printf 'sample\\tspecies\\treads\\tfrac\\n' > ${sample_id}.species_screen_species.tsv
    printf '%s\\tpf\\t0\\t1.0\\n' "${sample_id}" >> ${sample_id}.species_screen_species.tsv
    """
}
