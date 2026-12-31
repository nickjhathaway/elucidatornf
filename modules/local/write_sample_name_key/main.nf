
process WRITE_SAMPLE_NAME_KEY {
  tag "sample_name_key"

  // dated because batches can share an output directory; the stamp is the one on the run's pipeline_info files
  publishDir { meta_dir }, mode: 'copy', overwrite: true, saveAs: { name -> "${params.trace_timestamp}_${name}" }

  input:
    val lines
    val meta_dir

  output:
    path "sample_name_key.tsv"

  script:
    def header = "old_sample_name\tnew_sample_name\n"

    // sort by old_sample_name (first column)
    def sorted = (lines ?: []).sort { a, b ->
      def aOld = a.split('\t', 2)[0]
      def bOld = b.split('\t', 2)[0]
      aOld <=> bOld
    }

    def body = sorted.join('\n')
    def text = header + (body ? body : "")

    """
    cat > sample_name_key.tsv <<'EOF'
${text}
EOF
    """

  // the table is built in groovy, not by a tool, so the stub writes the real thing
  stub:
  def header = "old_sample_name\tnew_sample_name\n"
  def sorted = (lines ?: []).sort { a, b ->
    a.split('\t', 2)[0] <=> b.split('\t', 2)[0]
  }
  def body = sorted.join('\n')
  def text = header + (body ? body : "")

  """
  cat > sample_name_key.tsv <<'EOF'
${text}
EOF
  """
}
