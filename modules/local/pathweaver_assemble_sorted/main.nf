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


// PathWeaver assembly of one set of a sample's multigene k-mer extraction (multigene_kmer_extraction.nf).
// The arguments come in whole (the default or the set's override); a reference (--ref) and HMM
// models (--hmmModelFnp) are staged when the set's override gives them, [] otherwise. The result
// dir is published as one and ends with the cache sidecars, cache_key.json written last.
process PATHWEAVER_ASSEMBLE_KMER_SET {

    tag "${sample_id} ${gene} PathWeaver"
    label 'process_medium_low_memory'
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true

    input:
    // singles: the set's unpaired reads, [] when there are none
    tuple val(sample_id), val(gene), path(r1, stageAs: 'reads/*'), path(r2, stageAs: 'reads/*'), path(singles, stageAs: 'reads/*'), path(ref, stageAs: 'ref/*'), path(hmm, stageAs: 'hmm/*'), val(pw_args), val(cache_key_json), val(pub_dir)

    output:
    tuple val(sample_id), val(gene), path("${sample_id}"), emit: assembly_dir

    script:
    def singles_arg = singles ? "--fastq ${singles}" : ''
    def ref_arg = ref ? "--ref ${ref}" : ''
    def hmm_arg = hmm ? "--hmmModelFnp ${hmm}" : ''
    // one line of JSON, single-quoted for the shell
    def key_json = cache_key_json.toString().replace("'", "'\\''")
    """
    PathWeaver SeqsExtractPathways \\
        ${singles_arg} \\
        --fastq1 ${r1} \\
        --fastq2 ${r2} \\
        --revCompMate \\
        --dout pw \\
        --overWriteDir \\
        --numThreads ${task.cpus} \\
        --sampName ${sample_id} \\
        ${ref_arg} \\
        ${hmm_arg} \\
        ${pw_args}

    # keep the contigs and their info, not the reads PathWeaver writes beside them
    mkdir ${sample_id}
    for f in output.fasta output_aboveCutOff.fasta outputInfo_aboveCutOff.tab.txt optimizationInfoBest.json; do
        if [ -f "pw/${sample_id}/\${f}" ]; then
            cp "pw/${sample_id}/\${f}" ${sample_id}/
        fi
    done
    for f in pw/extractionLog.json pw/runLog_*; do
        if [ -f "\${f}" ]; then
            cp "\${f}" ${sample_id}/
        fi
    done
    # nothing assembled leaves no fasta at all
    for f in output.fasta output_aboveCutOff.fasta; do
        if [ ! -f "${sample_id}/\${f}" ]; then
            touch "${sample_id}/\${f}"
        fi
    done

    printf '%s\\n' '${key_json}' > ${sample_id}/cache_key.json.tmp
    write_cache_outputs.sh ${sample_id}
    mv ${sample_id}/cache_key.json.tmp ${sample_id}/cache_key.json
    """

    stub:
    def key_json = cache_key_json.toString().replace("'", "'\\''")
    """
    mkdir ${sample_id}
    printf '>contig0[sample=${sample_id}]\\nACGT\\n' > ${sample_id}/output.fasta
    cp ${sample_id}/output.fasta ${sample_id}/output_aboveCutOff.fasta
    printf '%s\\n' '${key_json}' > ${sample_id}/cache_key.json.tmp
    write_cache_outputs.sh ${sample_id}
    mv ${sample_id}/cache_key.json.tmp ${sample_id}/cache_key.json
    """
}
