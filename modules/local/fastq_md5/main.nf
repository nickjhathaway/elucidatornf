// md5 of a sample's paired fastqs, part of the multigene k-mer extraction cache key.
// Only run for fastqs whose md5 isn't already recorded for their size and modification time.

process FASTQ_MD5 {

    tag "${sample_id} md5"
    label 'process_single'

    input:
    tuple val(sample_id), path(r1, stageAs: 'r1/*'), path(r2, stageAs: 'r2/*')

    output:
    tuple val(sample_id), env('R1_MD5'), env('R2_MD5'), emit: md5s

    script:
    """
    R1_MD5=\$(md5sum ${r1} | cut -d ' ' -f 1)
    R2_MD5=\$(md5sum ${r2} | cut -d ' ' -f 1)
    """

    stub:
    """
    R1_MD5=stub_r1_${sample_id}
    R2_MD5=stub_r2_${sample_id}
    """
}
