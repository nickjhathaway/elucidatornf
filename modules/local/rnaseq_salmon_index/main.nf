// The salmon index the quants use, checked against the salmon that is going to quantify and rebuilt when the two
// do not match. salmon refuses an index built by another version of itself - 2.11.0 will not read a 2.8.0 index,
// the format went from v2 to v3 - so an index shipped with a reference package pins the pipeline to one salmon, and
// the mismatch used to surface as a failed run. Rebuilding takes about 11 minutes at 16 threads from the gentrome
// and decoy list the RNA-seq reference package ships in salmon_build/.

// Is the index that was given readable by this salmon? Writes one line: state, version, why.
// This runs only when the index exists; a missing index goes straight to the build.
process RNASEQ_SALMON_INDEX_CHECK {

    tag "salmon_index_check"
    label 'process_single'

    input:
    path index, stageAs: 'given_index'

    output:
    path "salmon_index_verdict.tsv"

    script:
    """
    version=\$(salmon --version | awk '{print \$2}')
    [ -n "\$version" ] || { echo "could not read a version out of 'salmon --version'" >&2; exit 1; }

    state=rebuild
    if [ -f given_index/info.json ]; then
        built=\$(tr ',{}' '\\n\\n\\n' < given_index/info.json \\
            | sed -n 's/.*"salmon_version"[[:space:]]*:[[:space:]]*"\\([^"]*\\)".*/\\1/p' | head -1)
        if [ "\$built" = "\$version" ]; then
            state=ok
            why="built by salmon \$built, which is the salmon here"
        else
            why="built by salmon \${built:-an unrecorded version}, and this is salmon \$version"
        fi
    elif [ -f given_index/versionInfo.json ]; then
        why="built by salmon 1.x, which salmon \$version cannot read"
    else
        why="not a salmon index: no info.json in it"
    fi

    printf '%s\\t%s\\t%s\\n' "\$state" "\$version" "\$why" > salmon_index_verdict.tsv
    echo "salmon index: \$state - \$why"
    """

    stub:
    """
    if [ -f given_index/info.json ]; then
        printf 'ok\\t0.0.0\\tstub: the index records a version\\n' > salmon_index_verdict.tsv
    else
        printf 'rebuild\\t0.0.0\\tstub: no info.json to read\\n' > salmon_index_verdict.tsv
    fi
    """
}


// Build the index with this salmon, under a name that says which salmon built it, so several can sit side by
// side and a salmon change costs a rebuild instead of a failed run. It is published beside the index that was
// given, which is where the reference setup script and the next run look for it.
process RNASEQ_SALMON_INDEX_BUILD {

    tag "salmon_index_build"
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, failOnError: false

    input:
    tuple path(gentrome), path(decoys), val(pub_dir)

    output:
    path "salmon_index_*"

    script:
    """
    version=\$(salmon --version | awk '{print \$2}')
    [ -n "\$version" ] || { echo "could not read a version out of 'salmon --version'" >&2; exit 1; }
    echo "building a salmon index for salmon \$version"
    salmon index \\
        -t ${gentrome} \\
        -d ${decoys} \\
        -i "salmon_index_\$version" \\
        -k ${params.rnaseq_salmon_index_kmer} \\
        -p ${task.cpus}
    """

    stub:
    """
    mkdir -p salmon_index_stub
    printf '{"salmon_version": "stub"}' > salmon_index_stub/info.json
    """
}
