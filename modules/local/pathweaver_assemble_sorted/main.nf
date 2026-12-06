// PathWeaver assembly of one gene/gene family's k-mer-sorted reads for one sample.
// In the sorted fastqs R2 is on the opposite strand to R1, hence --revCompMate.
// Only output_aboveCutOff.fasta is kept; it is written empty when nothing assembles,
// since PathWeaver then writes no fasta at all.

process PATHWEAVER_ASSEMBLE_SORTED {

    tag "${sample_id} ${gene} PathWeaver"
    label 'process_medium_low_memory'
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "*_output_aboveCutOff.fasta"

    input:
    // singles: the set's unpaired reads, [] when there are none
    tuple val(sample_id), val(gene), path(r1), path(r2), path(singles), val(pub_dir)

    output:
    tuple val(sample_id), val(gene), path("${gene}_output_aboveCutOff.fasta"), emit: assemblies

    script:
    def singles_arg = singles ? "--fastq ${singles}" : ''
    def pw_args = params.rnaseq_pathweaver_args ?: ''
    def set_branch = !pw_args.contains('--relativePruneMaxBranchLen')
    def max_branch = params.rnaseq_pathweaver_max_branch_len
    """
    # relative pruning's longest branch: the set value, else the median read length (of the first
    # 100k R1) + 31 so it reaches errors near read ends; 0 leaves PathWeaver's default
    branch_arg=""
    if ${set_branch}; then
        max_branch="${max_branch != null ? max_branch : ''}"
        if [ -z "\${max_branch}" ]; then
            median_len=\$(set +o pipefail; zcat ${r1} | awk 'NR % 4 == 2 {c[length(\$0)]++; n++} NR >= 400000 {exit}
                END {half = n / 2; for (l = 0; l <= 100000 && n; l++) if (l in c) {s += c[l]; if (s >= half) {print l; exit}} print 0}')
            max_branch=\$(( median_len > 0 ? median_len + 31 : 0 ))
        fi
        if [ "\${max_branch}" -gt 0 ]; then
            branch_arg="--relativePruneMaxBranchLen \${max_branch}"
        fi
        echo "PathWeaver relative pruning max branch length: \${max_branch}"
    fi

    PathWeaver SeqsExtractPathways \\
        ${singles_arg} \\
        --fastq1 ${r1} \\
        --fastq2 ${r2} \\
        --revCompMate \\
        --dout ${gene}_PathWeaver \\
        --overWriteDir \\
        --numThreads ${task.cpus} \\
        --sampName ${sample_id} \\
        \${branch_arg} \\
        ${pw_args}

    if [ -f ${gene}_PathWeaver/${sample_id}/output_aboveCutOff.fasta ]; then
        cp ${gene}_PathWeaver/${sample_id}/output_aboveCutOff.fasta ${gene}_output_aboveCutOff.fasta
    else
        touch ${gene}_output_aboveCutOff.fasta
    fi
    """

    stub:
    """
    touch ${gene}_output_aboveCutOff.fasta
    """
}
