process MERGE_NANOPORE_SAMPLE_INPUTS {
    tag "${sample_name}_merge_inputs"
    label 'process_single'

    input:
    // all the input files of one sample, e.g. the same barcode from each run of a flow cell that was restarted,
    // either all unaligned .bam or all .fastq(.gz). Staged into their own numbered directories as files from
    // different runs can have the same name
    tuple val(sample_name), path(reads_fnps, stageAs: "inputs*/*")

    output:
    tuple path("merged/${sample_name}.*"), val(sample_name), emit: reads

    script:
    def is_bam = reads_fnps[0].name.endsWith(".bam")
    if (is_bam) {
        // merge rather than cat, cat keeps only the first file's header, leaving the other runs' reads with read groups
        // that aren't in it. -c and -p keep one copy of read group and program lines with the same ID
        """
        mkdir -p merged
        samtools merge -c -p -f -@ ${task.cpus} merged/${sample_name}.bam ${reads_fnps}
        """
    } else {
        """
        mkdir -p merged
        for f in ${reads_fnps}; do
            case "\$f" in
                *.gz) cat "\$f" ;;
                *) gzip -c "\$f" ;;
            esac
        done > merged/${sample_name}.fastq.gz
        """
    }
}
