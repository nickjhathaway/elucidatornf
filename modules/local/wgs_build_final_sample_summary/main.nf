process WGS_BUILD_FINAL_SAMPLE_SUMMARY {

  tag "${sample_id}_final_summary"
  label 'process_single'

  // publish wherever you want; you already have fastp_trim_info_dir
  publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "*.tsv.gz"

  input:
  tuple val(sample_id),
        val(pub_dir),
        path(fastp_json),
        path(totalReadCounts_tsv_gz),
        path(flagstat_txt)

  output:
  path("${sample_id}_final_summary.tsv.gz")

  script:
  """
  set -euo pipefail

  cat_or_zcat () {
    local f="\$1"
    if [[ "\$f" == *.gz ]]; then
      zcat < "\$f"
    else
      cat "\$f"
    fi
  }

  # ---- fastp counts ----
  before_reads=\$(cat_or_zcat "${fastp_json}" | jq -r '.summary.before_filtering.total_reads')
  after_reads=\$(cat_or_zcat "${fastp_json}"  | jq -r '.summary.after_filtering.total_reads')
  fastp_lost=\$(( before_reads - after_reads ))

  # ---- filter pass counts from the combined totalReadCounts ----
  # columns: bam  condition  count  frac  total  filter
  # The counts are reads, not pairs, despite the *Pairs condition names. The host passes'
  # filteredPairs + keptPairs sum to what entered the first of them: fastp's
  # after_filtering.total_reads, less the contam_minimap2 pass's filteredPairs when it ran.
  # `filter` names the pass a row came from (host1_minimap2_filt, contam_bwa_filt, ...).
  # \$1 condition, \$2 pass-name pattern, \$3 'sum' for the read count or 'rows' for a row count
  select_rows () {
    cat_or_zcat "${totalReadCounts_tsv_gz}" \\
      | awk -F'\\t' -v want_cond="\$1" -v want_pass="\$2" -v mode="\$3" '
          NR==1 { for (i = 1; i <= NF; i++) { if (\$i == "filter") fcol = i }; next }
          # a table with no filter column predates it, when every pass was a host pass
          { pass = (fcol == 0 ? "host_unnamed" : \$fcol) }
          \$2 == want_cond && pass ~ want_pass { s += \$3; n += 1 }
          END { print (mode == "rows" ? n+0 : s+0) }'
  }

  host_filtered_pairs=\$(select_rows filteredPairs '^host' sum)
  host_kept_pairs=\$(select_rows keptPairs '^host' sum)

  host_filtered_pct="NA"
  host_kept_pct="NA"
  if [ "\$after_reads" -gt 0 ]; then
    host_filtered_pct=\$(awk -v a="\$host_filtered_pairs" -v b="\$after_reads" 'BEGIN{printf "%.4f", (100.0*a)/b}')
    host_kept_pct=\$(awk -v a="\$host_kept_pairs" -v b="\$after_reads" 'BEGIN{printf "%.4f", (100.0*a)/b}')
  fi

  # ---- contaminant filter counts ----
  # minimap2 runs before the host passes, bwa after them on what the last one kept. So the reads
  # left after all of them, the denominator for the final-BAM percentages below, are the host
  # passes' kept reads less what bwa removed.
  contam_rows=\$(select_rows keptPairs '^contam' rows)
  contam_filtered_reads="NA"
  contam_kept_reads="NA"
  contam_filtered_pct="NA"
  final_denominator="\$host_kept_pairs"
  if [ "\$contam_rows" -gt 0 ]; then
    contam_filtered_reads=\$(select_rows filteredPairs '^contam' sum)
    contam_kept_reads=\$(( host_kept_pairs - \$(select_rows filteredPairs '^contam_bwa' sum) ))
    if [ "\$after_reads" -gt 0 ]; then
      contam_filtered_pct=\$(awk -v a="\$contam_filtered_reads" -v b="\$after_reads" 'BEGIN{printf "%.4f", (100.0*a)/b}')
    fi
    final_denominator="\$contam_kept_reads"
  fi

  # ---- residual host filter counts ----
  # It runs on what the contaminant passes kept, so its keptPairs is what entered the final
  # mapping. Absent (the pass was skipped) the contaminant/host count stays the denominator.
  residual_host_rows=\$(select_rows keptPairs '^residual_host' rows)
  residual_host_filtered_reads="NA"
  residual_host_kept_reads="NA"
  residual_host_filtered_pct="NA"
  if [ "\$residual_host_rows" -gt 0 ]; then
    residual_host_filtered_reads=\$(select_rows filteredPairs '^residual_host' sum)
    residual_host_kept_reads=\$(select_rows keptPairs '^residual_host' sum)
    if [ "\$final_denominator" -gt 0 ]; then
      residual_host_filtered_pct=\$(awk -v a="\$residual_host_filtered_reads" -v b="\$final_denominator" 'BEGIN{printf "%.4f", (100.0*a)/b}')
    fi
    final_denominator="\$residual_host_kept_reads"
  fi

  # ---- final BAM primary mapped ----
  bam_primary_mapped=\$(awk '/ primary mapped /{print \$1+0; exit}' "${flagstat_txt}")
  bam_properly_paired=\$(awk '/ properly paired /{print \$1+0; exit}' "${flagstat_txt}")

  bam_primary_mapped_pct="NA"
  bam_properly_paired_pct="NA"
  if [ "\$final_denominator" -gt 0 ]; then
    bam_primary_mapped_pct=\$(awk -v a="\$bam_primary_mapped" -v b="\$final_denominator" 'BEGIN{printf "%.4f", (100.0*a)/b}')
    bam_properly_paired_pct=\$(awk -v a="\$bam_properly_paired" -v b="\$final_denominator" 'BEGIN{printf "%.4f", (100.0*a)/b}')
  fi

  # ---- write summary ----
  {
    printf "sample_id\\tfastp_before_reads\\tfastp_after_reads\\tfastp_lost_reads\\thost_filtered_pairs\\thost_filtered_pct_of_fastp_after\\thost_kept_pairs\\thost_kept_pct_of_fastp_after\\tcontam_filtered_reads\\tcontam_filtered_pct_of_fastp_after\\tcontam_kept_reads\\tresidual_host_filtered_reads\\tresidual_host_filtered_pct_of_input\\tresidual_host_kept_reads\\tfinal_bam_primary_mapped_reads\\tfinal_bam_primary_mapped_pct\\tfinal_bam_properly_paired_mapped_reads\\tfinal_bam_properly_paired_mapped_pct\\n"
    printf "%s\\t%d\\t%d\\t%d\\t%d\\t%s\\t%d\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%d\\t%s\\t%d\\t%s\\n" \\
      "${sample_id}" "\$before_reads" "\$after_reads" "\$fastp_lost" \\
      "\$host_filtered_pairs" "\$host_filtered_pct" "\$host_kept_pairs" "\$host_kept_pct" \\
      "\$contam_filtered_reads" "\$contam_filtered_pct" "\$contam_kept_reads" \\
      "\$residual_host_filtered_reads" "\$residual_host_filtered_pct" "\$residual_host_kept_reads" \\
      "\$bam_primary_mapped" "\$bam_primary_mapped_pct" "\$bam_properly_paired" "\$bam_properly_paired_pct"
  } | gzip -c > ${sample_id}_final_summary.tsv.gz
  """

  stub:
  """
  echo | gzip > ${sample_id}_final_summary.tsv.gz
  """
}
