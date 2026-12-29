process FASTP_TRIM {

  tag "${sample_id}_fastp_trimming"
  label 'process_medium_low_memory'
  publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "*.json.gz"

  // retried once, then the sample is dropped and CHECK_FASTP_FAILURES reports it. The task has to fail rather than exit 0,
  // or it is cached and -resume never tries the sample again
  maxRetries 2
  errorStrategy { task.attempt <= 1 ? 'retry' : 'ignore' }

  input:
  tuple val(sample_id), path(reads), val(pub_dir)

  output:
  tuple val(sample_id),
        path("trimmed_${sample_id}_R1.fastq.gz"),
        path("trimmed_${sample_id}_R2.fastq.gz"),
        path("${sample_id}.fastp.json.gz"),
        emit: trimmed

  script:
  def (r1, r2) = reads
  """
  fastp \\
    -i "${r1}" -I "${r2}" \\
    -o trimmed_${sample_id}_R1.fastq.gz \\
    -O trimmed_${sample_id}_R2.fastq.gz \\
    --detect_adapter_for_pe \\
    --cut_front --cut_tail --cut_window_size 2 \\
    --trim_tail1 1 --trim_tail2 1 \\
    --cut_mean_quality 20 \\
    --qualified_quality_phred 15 \\
    --unqualified_percent_limit 40 \\
    --n_base_limit 0 \\
    --length_required 50 \\
    --dont_eval_duplication \\
    --trim_poly_g --trim_poly_x \\
    --low_complexity_filter --complexity_threshold 15 \\
    --thread ${task.cpus} \\
    --json "${sample_id}.fastp.json" \\
    --html "${sample_id}.fastp.html"

  pigz -p ${task.cpus} "${sample_id}.fastp.json"
  """

  stub:
  def (r1, r2) = reads
  """
  # an unreadable file fails here as it does in fastp
  gzip -t "${r1}" "${r2}"
  echo | gzip > trimmed_${sample_id}_R1.fastq.gz
  echo | gzip > trimmed_${sample_id}_R2.fastq.gz
  echo '{"summary": {}}' | gzip > ${sample_id}.fastp.json.gz
  """
}


// process FASTP_TRIM {

//     tag "${sample_id}_fastp_trimming"
//     label 'process_medium_low_memory'

//     publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "*.json.gz"

//     input:
//     tuple val(sample_id), path(reads), val(pub_dir)

//     output:
//     tuple val(sample_id),
//           path ("trimmed_${sample_id}_R1.fastq.gz"),
//           path("trimmed_${sample_id}_R2.fastq.gz"),
//           path("${sample_id}.fastp.json.gz")

//     script:
//     def (r1, r2) = reads
//     """

//     fastp \\
//       -i "${r1}" \\
//       -I "${r2}" \\
//       -o trimmed_${sample_id}_R1.fastq.gz \\
//       -O trimmed_${sample_id}_R2.fastq.gz \\
//       --detect_adapter_for_pe \\
//       --cut_front \\
//       --cut_tail \\
//       --cut_window_size 2 \\
//       --trim_tail1 1 \\
//       --trim_tail2 1 \\
//       --cut_mean_quality 20 \\
//       --qualified_quality_phred 15 \\
//       --unqualified_percent_limit 40 \\
//       --n_base_limit 0 \\
//       --length_required 50 \\
//       --dont_eval_duplication \\
//       --trim_poly_g \\
//       --trim_poly_x \\
//       --low_complexity_filter \\
//       --complexity_threshold 15 \\
//       --thread ${task.cpus} \\
//       --json "${sample_id}.fastp.json" \\
//       --html "${sample_id}.fastp.html"
//     pigz -p ${task.cpus} "${sample_id}.fastp.json"
//     """
// }
//
