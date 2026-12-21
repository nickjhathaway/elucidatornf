process GEN_TARGET_INFO_FROM_GENOMES_NANOPORE {
    // label 'process_medium'
    cpus   { ncpus }


    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "genome_extraction/forSeekDeep"
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "genome_extraction/locationsByGenome"
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "genome_extraction/allExtractionCounts.tab.txt"
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "targets_with_extractions.txt"
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "primers.tsv"



    input:
    path primers_fnp, name : "primers.tsv"
    val pub_dir
    path genome_dir
    path gff_dir
    val selected_genomes // comma separated genomes of genome_dir to use, blank for all of them
    val errors_allowed
    val ncpus

    output:
    path "genome_extraction/forSeekDeep", emit: for_seek_deep_info
    path "genome_extraction/locationsByGenome", emit: locations_by_genome
    path "genome_extraction/allExtractionCounts.tab.txt", emit: all_extraction_counts
    path "targets_with_extractions.txt", emit: targets_with_extractions
    path "primers.tsv", emit: primers
    path "inner_primers.tsv", emit: inner_primers

    script:
    def selected_genomes_arg = selected_genomes ? "--selectedGenomes ${selected_genomes}" : ""
    """
    SeekDeep genTargetInfoFromGenomes \
            --primers ${primers_fnp} \
            --longRangeAmplicon \
            --genomeDir ${genome_dir} \
            --gffDir ${gff_dir} ${selected_genomes_arg} \
            --dout genome_extraction \
            --errors ${errors_allowed} \
            --numThreads ${ncpus} \
            --useBlast
    elucidator tableExtractCriteria --file genome_extraction/allExtractionCounts.tab.txt \
            --delim tab \
            --columnName extractionCounts \
            --header \
            --cutOff 0 | elucidator printCol \
                                    --file STDIN \
                                    --delim tab \
                                    --header \
                                    --columnName target \
                                    --sort \
                                    --unique  > targets_with_extractions.txt
    for x in genome_extraction/forSeekDeep/refSeqs/*.fasta; do elucidator revCompSeq --fasta \${x} --overWrite; done;
    for x in genome_extraction/forSeekDeep/refSeqs/*.fasta; do elucidator trimToLen --fasta \${x} --length 25 --overWrite --out genome_extraction/forSeekDeep/refSeqs/trimmed_toFront25_\$(basename \${x}); done;
    #echo -e "target\tforward\treverse" > inner_primers.tsv && for x in `/bin/ls genome_extraction/forSeekDeep/refSeqs/trimmed_toFront25_*.fasta | egrep -v revComp`; do echo -e \$(echo \$(basename \${x%%.fasta}) | sed 's/trimmed_toFront25_//g')"\t"\$(elucidator createDegenerativeStr --fasta \${x})"\t"\$(elucidator createDegenerativeStr --fasta \$(echo \${x} | sed 's/trimmed_toFront25_/trimmed_toFront25_revComp_/g')) >> inner_primers.tsv; done;
    echo -e "target\tforward\treverse" > inner_primers.tsv && for x in `/bin/ls genome_extraction/forSeekDeep/refSeqs/trimmed_toFront25_*.fasta | egrep -v revComp`; do echo -e \$(echo \$(basename \${x%%.fasta}) | sed 's/trimmed_toFront25_//g')"\t"\$(elucidator printSeqs --fasta \${x} | sort | uniq | tr '\n' ',' | sed 's/,\$//g')"\t"\$(elucidator printSeqs --fasta \$(echo \${x} | sed 's/trimmed_toFront25_/trimmed_toFront25_revComp_/g') | sort | uniq | tr '\n' ',' | sed 's/,\$//g') >> inner_primers.tsv; done;
    """
}


process GEN_TARGET_INFO_FROM_GENOME_NANOPORE {
    // label 'process_medium'
    cpus   { ncpus }


    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "genome_extraction/forSeekDeep"
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "genome_extraction/locationsByGenome"
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "genome_extraction/allExtractionCounts.tab.txt"
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "targets_with_extractions.txt"
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "primers.tsv"


    input:
    path primers_fnp, name : "primers.tsv"
    val pub_dir
    path genome_dir
    path gff_dir
    val selected_genomes // comma separated genomes of genome_dir to use, blank for all of them
    val primary_genome
    val errors_allowed
    val ncpus

    output:
    path "genome_extraction/forSeekDeep", emit: for_seek_deep_info
    path "genome_extraction/locationsByGenome", emit: locations_by_genome
    path "genome_extraction/allExtractionCounts.tab.txt", emit: all_extraction_counts
    path "targets_with_extractions.txt", emit: targets_with_extractions
    path "primers.tsv", emit: primers
    path "genome_extraction/locationsByGenome/${primary_genome}.bed", emit: amplicon_bed
    path "genome_extraction/locationsByGenome/${primary_genome}_inner.bed", emit: inner_bed
    path "genome_extraction/locationsByGenome/${primary_genome}_primersLocs.bed", emit: primers_bed

    script:
    def selected_genomes_arg = selected_genomes ? "--selectedGenomes ${selected_genomes}" : ""
    """
    SeekDeep genTargetInfoFromGenomes \
            --primers ${primers_fnp} \
            --longRangeAmplicon \
            --genomeDir ${genome_dir} \
            --gffDir ${gff_dir} ${selected_genomes_arg} \
            --dout genome_extraction \
            --errors ${errors_allowed} \
            --numThreads ${ncpus} \
            --useBlast
    elucidator tableExtractCriteria --file genome_extraction/allExtractionCounts.tab.txt \
            --delim tab \
            --columnName extractionCounts \
            --header \
            --cutOff 0 | elucidator printCol \
                                    --file STDIN \
                                    --delim tab \
                                    --header \
                                    --columnName target \
                                    --sort \
                                    --unique  > targets_with_extractions.txt
    """
}

process GEN_TARGET_INFO_FROM_GENOMES_ILLUMINA {
    // label 'process_medium'
    cpus   { ncpus }


    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "genome_extraction/forSeekDeep"
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "genome_extraction/locationsByGenome"
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "genome_extraction/allExtractionCounts.tab.txt"
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "targets_with_extractions.txt"
    publishDir { "${pub_dir}" }, mode: 'copy', overwrite: true, pattern: "primers.tsv"


    input:
    path primers_fnp, name : "primers.tsv"
    val pub_dir
    path genome_dir
    path gff_dir
    val selected_genomes // comma separated genomes of genome_dir to use, blank for all of them
    val paired_end_length
    val barcode_size // bases of MIDs in the reads (forward plus reverse), taken into account for the overlap statuses
    val errors_allowed
    val ncpus

    output:
    path "genome_extraction/forSeekDeep", emit: for_seek_deep_info
    path "genome_extraction/locationsByGenome", emit: locations_by_genome
    path "genome_extraction/allExtractionCounts.tab.txt", emit: all_extraction_counts
    path "targets_with_extractions.txt", emit: targets_with_extractions
    path "primers.tsv", emit: primers

    script:
    def selected_genomes_arg = selected_genomes ? "--selectedGenomes ${selected_genomes}" : ""
    """
        SeekDeep genTargetInfoFromGenomes \
                --primers ${primers_fnp} \
                --pairedEndLength ${paired_end_length} \
                --barcodeSize ${barcode_size} \
                --genomeDir ${genome_dir} \
                --gffDir ${gff_dir} ${selected_genomes_arg} \
                --dout genome_extraction \
                --errors ${errors_allowed} \
                --numThreads ${ncpus} \
                --useBlast
        # the extractor needs an overlap status for every target, which only comes from finding the target in a genome
        awk 'NR > 1 {print \$1}' genome_extraction/forSeekDeep/overlapStatuses.txt | sort -u > targets_with_overlap_status.txt
        tr -d '\\r' < ${primers_fnp} | awk 'NR > 1 && NF {print \$1}' | sort -u | comm -23 - targets_with_overlap_status.txt > targets_not_in_genomes.txt
        if [ -s targets_not_in_genomes.txt ]; then
            echo "error, these targets weren't found in any genome used so they have no overlap status, give every species the panel targets to --species, or a --genome_dir with the genomes of them all: \$(paste -sd ' ' targets_not_in_genomes.txt)" >&2
            exit 1
        fi
        ln -s genome_extraction/forSeekDeep
        ln -s genome_extraction/locationsByGenome
        elucidator tableExtractCriteria --file genome_extraction/allExtractionCounts.tab.txt \
            --delim tab \
            --columnName extractionCounts \
            --header \
            --cutOff 0 | elucidator printCol \
                                    --file STDIN \
                                    --delim tab \
                                    --header \
                                    --columnName target \
                                    --sort \
                                    --unique  > targets_with_extractions.txt
    """
}
