// Species screen of Pf-mapped BAMs (wgs_bam_species_screen.nf); see docs/design/plasmodium_species_screen.md

// Pf-like and organelle pairs are only counted; the rest are written as fastq for SPECIES_SCREEN_COUNT
process BAM_SCREEN_EXTRACT {

    tag "${sample_id}_bam_screen_extract"
    label 'process_low'

    input:
    tuple val(sample_id), path(bam), path(bai)
    val(max_divergence)
    val(max_pairs)
    val(seed)
    val(organelle_contigs)

    output:
    tuple val(sample_id), path("${sample_id}_screen_R1.fastq.gz"), path("${sample_id}_screen_R2.fastq.gz"), emit: reads
    tuple val(sample_id), path("${sample_id}.bam_screen_stats.tsv"), emit: stats

    script:
    """
    elucidator bamSpeciesScreenExtract \\
      --bam ${bam} \\
      --sample ${sample_id} \\
      --maxDivergence ${max_divergence} \\
      --maxPairs ${max_pairs} \\
      --seed ${seed} \\
      --numThreads ${task.cpus} \\
      --organelleContigs '${organelle_contigs}'
    """
}


// Pf-like pairs added back to the counts, then the usual call, plus the sample's reprocess row
process BAM_SCREEN_CALL {

    tag "${sample_id}_bam_screen_call"
    label 'process_single'
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), path(counts), path(stats)
    path(db_dir)
    val(pub_dir)

    output:
    tuple val(sample_id), path("${sample_id}.species_screen_species.tsv"), emit: species
    tuple val(sample_id), path("${sample_id}.species_screen_calls.tsv"), emit: calls
    tuple val(sample_id), path("${sample_id}.species_screen_bam_screen.tsv"), emit: summary

    script:
    """
    elucidator speciesScreenCall \\
      --tabs ${counts} \\
      --bamScreenStats ${stats} \\
      --bamScreenRefSpecies pf \\
      --matrix ${db_dir}/matrix.tsv \\
      --genomeSizes ${db_dir}/genomeSizes.tsv \\
      --minReads ${params.species_screen_min_reads} \\
      --minBreadth ${params.species_screen_min_breadth} \\
      --minFrac ${params.species_coinfection_min_frac} \\
      --confidentReads ${params.species_screen_confident_reads} \\
      --outPrefix ${sample_id}.species_screen
    """
}
