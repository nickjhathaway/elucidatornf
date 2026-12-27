// Residual-host removal for wgs_preprocess_plasmodium.nf; see docs/design/plasmodium_species_screen.md (C4)

// The host passes are absolute: a pair is removed when it maps to a cross-masked host genome. The host regions
// that cross-map to Plasmodium are N in that genome, so host reads from them cannot be removed there, and they
// then land on the parasite reference's AT-repeat tracts. This pass is relative instead -- every pair is scored
// against parasite and the unmasked host in one alignment, and only pairs that score better as host are dropped.
// Ties go to parasite, and pairs matching neither are kept: they do not map to the final reference either.
// The host is human for clinical samples, but needn't be (mosquito midgut WGS, say), hence the labels
// `parasite`/`host` rather than anything species-specific.
process HOST_RESIDUAL_FILTER {

    tag "${sample_id}_host_residual_filter"
    label 'process_medium_low_memory'
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "*_hostfilt_speciesAssignment.tsv"

    input:
    tuple val(sample_id), path(r1), path(r2)
    path(genome_fasta)
    path(genome_index_files)
    path(contig_labels)
    val(pub_dir)

    output:
    tuple val(sample_id),
            path("${sample_id}_hostfilt_R1.fastq.gz"),
            path("${sample_id}_hostfilt_R2.fastq.gz"), emit: reads
    tuple val(sample_id), path("${sample_id}_hostfilt_speciesAssignment.tsv"), emit: counts
    tuple val(sample_id), path("${sample_id}_hostfilt_totalReadCounts.tab.txt"), emit: count_tab

    script:
    // -a -P -K: as SPECIES_SEPARATE, see modules/local/species_separation/main.nf
    """
    bwa mem -a -P -K 100000000 -t ${task.cpus} "${genome_fasta}" "${r1}" "${r2}" 2> ${sample_id}.bwa.log.txt \\
      | samtools view -b -o ${sample_id}.all_alns.bam -

    elucidator BamAssignPairsBySpecies \\
      --bam ${sample_id}.all_alns.bam \\
      --contigLabels "${contig_labels}" \\
      --minScoreMargin ${params.species_assign_min_score_margin} \\
      --ambiguousTo parasite \\
      --out ${sample_id}_hostfilt --overWrite

    rm ${sample_id}.all_alns.bam

    # everything not positively called host. gzip members concatenate, so this costs a copy and no recompression.
    # `ambiguous` is empty while --ambiguousTo folds ties into parasite, and is joined here so that stops mattering.
    for r in R1 R2; do
      for b in parasite ambiguous unmapped; do
        bin=${sample_id}_hostfilt_\${b}_\${r}.fastq.gz
        if [ -s "\${bin}" ]; then
          cat "\${bin}" >> ${sample_id}_hostfilt_\${r}.fastq.gz.part
        fi
      done
      if [ ! -f ${sample_id}_hostfilt_\${r}.fastq.gz.part ]; then
        echo -n | gzip > ${sample_id}_hostfilt_\${r}.fastq.gz.part
      fi
      mv ${sample_id}_hostfilt_\${r}.fastq.gz.part ${sample_id}_hostfilt_\${r}.fastq.gz
    done

    # the same shape as a BAM_FILTER_BY_CHROMS table, so it row-binds with the host and contaminant passes and
    # WGS_BUILD_FINAL_SAMPLE_SUMMARY can read it. Those counts are reads, so the pair counts are doubled.
    # The name must end in _totalReadCounts.tab.txt: COMBINE_FILTER_COUNT_TABLES selects rows to bind with
    # `elucidator rBind --contains _totalReadCounts.tab.txt`, so any other name is dropped without an error.
    # The `filter` value deliberately does not start with `host`: the summary selects the absolute host passes
    # with '^host', which would otherwise swallow these rows too.
    awk -F'\\t' -v sid="${sample_id}" 'BEGIN { OFS = "\\t" }
        NR == 1 { next }
        \$1 == "host" { filtered = \$4 * 2 }
        \$1 == "parasite" || \$1 == "ambiguous" || \$1 == "unmapped" { kept += \$4 * 2 }
        END {
          total = kept + filtered
          print "bam", "condition", "count", "frac", "total", "filter"
          print sid, "keptPairs", kept, (total > 0 ? kept / total : 0), total, "residual_host_filt"
          print sid, "filteredPairs", filtered, (total > 0 ? filtered / total : 0), total, "residual_host_filt"
        }' ${sample_id}_hostfilt_speciesAssignment.tsv \\
      > ${sample_id}_hostfilt_totalReadCounts.tab.txt
    """

    stub:
    """
    for r in R1 R2; do echo -n | gzip > ${sample_id}_hostfilt_\${r}.fastq.gz; done
    touch ${sample_id}_hostfilt_speciesAssignment.tsv
    touch ${sample_id}_hostfilt_totalReadCounts.tab.txt
    """
}
