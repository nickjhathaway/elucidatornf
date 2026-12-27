#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

/*
    WGS preprocess for one named species. The filter chain is the same as
    run_wgs_preprocess_plasmodium.nf -- reagent contaminants/mycoplasma around the host passes, then
    residual-host removal -- and only the end differs: everything that survives is mapped to the one
    reference named by --species rather than screened and split by species.
    See docs/design/plasmodium_species_screen.md.
*/

include { FASTP_TRIM } from '../../../modules/local/run_fastp_pf_wgs'
include { MAP_BWA as HOST1_FILT_MAP_BWA } from '../../../modules/local/map_bwa'
include { MAP_BWA as HOST2_FILT_MAP_BWA } from '../../../modules/local/map_bwa'
include { MAP_BWA_MARKDUP as FINAL_MAP_BWA } from '../../../modules/local/map_bwa'
include { MAP_MINIMAP2 as HOST1_FILT_MAP_MINIMAP2 } from '../../../modules/local/map_minimap2'
include { MAP_MINIMAP2 as HOST2_FILT_MAP_MINIMAP2 } from '../../../modules/local/map_minimap2'

include { BAM_FILTER_BY_CHROMS as HOST1_MINIMAP2_BAM_FILTER_BY_CHROMS } from '../../../modules/local/bam_filter_by_chroms'
include { BAM_FILTER_BY_CHROMS as HOST1_BWA_BAM_FILTER_BY_CHROMS } from '../../../modules/local/bam_filter_by_chroms'
include { BAM_FILTER_BY_CHROMS as HOST2_MINIMAP2_BAM_FILTER_BY_CHROMS } from '../../../modules/local/bam_filter_by_chroms'
include { BAM_FILTER_BY_CHROMS as HOST2_BWA_BAM_FILTER_BY_CHROMS } from '../../../modules/local/bam_filter_by_chroms'
include { MAP_MINIMAP2 as CONTAM_FILT_MAP_MINIMAP2 } from '../../../modules/local/map_minimap2'
include { BAM_FILTER_BY_CHROMS as CONTAM_MINIMAP2_BAM_FILTER_BY_CHROMS } from '../../../modules/local/bam_filter_by_chroms'
include { MAP_BWA as CONTAM_FILT_MAP_BWA } from '../../../modules/local/map_bwa'
include { BAM_FILTER_BY_CHROMS as CONTAM_BWA_BAM_FILTER_BY_CHROMS } from '../../../modules/local/bam_filter_by_chroms'

include { COMBINE_KEPT_FASTQ_PAIRS as COMBINE_KEPT_FASTQS } from '../../../modules/local/combine_kept_filtered_fastqs'
include { COMBINE_KEPT_FASTQ_PAIRS as MERGE_SAMPLE_INPUT_PAIRS } from '../../../modules/local/combine_kept_filtered_fastqs'
include { COMBINE_FILTER_COUNT_TABLES } from '../../../modules/local/combine_kept_filtered_fastqs'

include { HOST_RESIDUAL_FILTER } from '../../../modules/local/host_residual_filter'

include { WGS_BUILD_FINAL_SAMPLE_SUMMARY } from "../../../modules/local/wgs_build_final_sample_summary"


process WRITE_FASTP_FAILURE_LIST {

    tag "write_fastp_failures"
    label 'process_single'
    publishDir { "${outdir}" }, mode: 'copy', overwrite: true, pattern: "*_failed_fastp_samples.txt"

    input:
    tuple val(sample_ids), val(outdir)


    output:
    path("*_failed_fastp_samples.txt")

    script:
    """
    DATE=\$(date +%Y-%m-%d_%H-%M)
    OUT=\${DATE}_failed_fastp_samples.txt

    printf "%s\n" ${sample_ids.join(' ')} | tr ' ' '\\n' > \$OUT
    """
}


workflow RUN_WGS_PREPROCESS_ONE_SPECIES{
    take:
    input_fastq_dir //a directory with all fastqs to be analyzed
    output_dir // the output directory
    wgs_host1_filter_genome_fasta_fnp
    wgs_host1_filter_contigs_fnp
    wgs_host2_filter_genome_fasta_fnp  // or NO_HOST2_FILTER to run host1's passes alone
    wgs_host2_filter_contigs_fnp
    wgs_final_genome_fasta_fnp
    contam_filter_genome_fasta_fnp  // parasites + reagent contaminants + mycoplasma, or NO_CONTAM_FILTER to skip
    contam_filter_contigs_fnp       // its contaminant/mycoplasma contigs
    host_residual_genome_fasta_fnp   // parasite + the unmasked host, or NO_HOST_RESIDUAL_FILTER to skip
    host_residual_contig_labels_fnp  // its contig<TAB>label table, labelled parasite/host
    main:

    /********************************
    * Helper: build rename map
    ********************************/

    def rename_map = SampleRename.loadRenameKey(params.wgs_rename_tsv)


    /********************************
    * Input channel: paired fastqs
    * supports *_1.fastq.gz/_2.fastq.gz and *_R1.fastq.gz/_R2.fastq.gz
    ********************************/
    def keep_set = null
    if( params.wgs_samples_keep_file ) {
        keep_set = new HashSet<String>()
        new File(params.wgs_samples_keep_file).eachLine { line ->
            def s = line.trim()
            if( !s || s.startsWith('#') ) return
            keep_set.add(s)
        }
    }

    def fastp_trim_info_dir = file("${output_dir}/fastp_and_filter_info")
    fastp_trim_info_dir.mkdirs()
    def host_residual_dir = file("${output_dir}/host_residual_filter")
    host_residual_dir.mkdirs()

    // given on the command line this is the string "false", which groovy would take as true
    def merge_same_sample_inputs = params.wgs_merge_same_sample_inputs.toString().toBoolean()
    def sample_name_strip_regex = merge_same_sample_inputs ? params.wgs_sample_name_strip_regex?.toString() : null

    /*
    * fromFilePairs keys a pair on its file name up to the R1/R2 token, which for a library sequenced over several
    * lanes carries the lane and the sample index too, so the lanes of one library get different keys
    * (TC5-1k_S14_L001, TC5-1k_S12_L002). With merging on, wgs_sample_name_strip_regex comes off that key before
    * anything else, so the keep file and the rename key are written in sample names rather than file names.
    *
    * sid examples produced by fromFilePairs:
    *   PAT-020
    *   S3_WGS-batchD_8045353103-ST170_S19
    */
    def sample_pairs_ch = channel
        .fromFilePairs(
            "${input_fastq_dir}/*_{R,}{1,2}*.{fq,fastq}.gz",
            flat: true
        )
        .map { pair_key, r1, r2 ->
            tuple(sample_name_strip_regex ? pair_key.replaceAll(sample_name_strip_regex, '') : pair_key, r1, r2)
        }
        .filter { sid, _r1, _r2 ->
            // if no keep file, keep everything
            keep_set == null || keep_set.contains(sid)
        }
        .map { sid, r1, r2 -> tuple(rename_map.get(sid, sid), [r1, r2]) }
        .unique()
        .filter { final_id, _reads ->
            // Skip if final BAM exists and skip_existing is true
            !(params.wgs_skip_existing && file("${output_dir}/${final_id}.sorted.bam").exists())
        }
        .groupTuple()
        // ordered by R1's name so a merge is in a fixed order and -resume holds across runs. With merging off the
        // regex is not applied, each pair keeps its own file-name key and every group here holds one pair
        .map { final_id, pairs -> tuple(final_id, pairs.sort(false) { pair -> pair[0].name }) }
        .branch { _final_id, pairs ->
            single: pairs.size() == 1
            multiple: true
        }

    // one library over several lanes: its pairs are concatenated into the one pair fastp then trims. gzip members
    // join as they are, so this is a copy rather than a decompress and recompress
    def merged_pairs_ch = MERGE_SAMPLE_INPUT_PAIRS(
        sample_pairs_ch.multiple
            .map { final_id, pairs ->
                tuple(final_id, pairs.collect { pair -> pair[0] }, pairs.collect { pair -> pair[1] }, 'merged_input')
            }
    )

    READS_CH = sample_pairs_ch.single
        .map { final_id, pairs -> tuple(final_id, pairs[0]) }
        .mix(merged_pairs_ch.map { final_id, r1, r2 -> tuple(final_id, [r1, r2]) })
        .map { final_id, reads -> tuple(final_id, reads, fastp_trim_info_dir) }

    // set up paths for minimap2 index files
    def host1_mmi_path = file(wgs_host1_filter_genome_fasta_fnp.toString().replaceFirst(/\.(fa|fasta|fna)(\.gz)?$/, '.mmi'))

    // run fastp
    fastp_ch = FASTP_TRIM(READS_CH)
    trimmed_ch = fastp_ch.trimmed

    // write out failed samples if any
    fastp_status_ch = fastp_ch.status
    fastp_failed_ch = fastp_status_ch
        .filter { _sid, status -> status.text.trim().startsWith('FAIL') }
        .map { sid, _status -> sid }

    // Make a single list per run; only run the writer if list is non-empty
    fastp_failed_list_in =
        fastp_failed_ch
            .collect()
            .filter { ids -> ids && ids.size() > 0 }
            .map { ids -> tuple(ids, fastp_trim_info_dir.toString()) }

    WRITE_FASTP_FAILURE_LIST(fastp_failed_list_in)

    /********************************
    * reagent contaminants and mycoplasma: pairs on the contaminant contigs of a parasites + contaminants genome are
    * removed, unmapped pairs stay (a genome apart from the host's, whose minimap2 index the bacteria would push over a
    * hash-table doubling). minimap2 runs before the host passes, which would otherwise count bacteria they align weakly
    * as host. bwa, which catches the divergent strains minimap2's seeds miss, runs after them (below), so it doesn't
    * have to align every host read.
    ********************************/
    def run_contam_filter = contam_filter_genome_fasta_fnp.name != 'NO_CONTAM_FILTER'
    if (run_contam_filter) {
        def contam_mmi_path = file(contam_filter_genome_fasta_fnp.toString().replaceFirst(/\.(fa|fasta|fna)(\.gz)?$/, '.mmi'))
        contam_minimap2_out = CONTAM_FILT_MAP_MINIMAP2(trimmed_ch.map { sid, r1_trim, r2_trim, _json ->
            tuple(sid, contam_mmi_path, r1_trim, r2_trim)
        })
        contam_minimap2_filter_out = CONTAM_MINIMAP2_BAM_FILTER_BY_CHROMS(contam_minimap2_out.map { sid, bam_fnp ->
            tuple(sid, "contam_minimap2_filt", bam_fnp, contam_filter_contigs_fnp, false)
        })
        host_filter_in = contam_minimap2_filter_out.map { r -> tuple(r[0], r[1], r[2]) }
    } else {
        host_filter_in = trimmed_ch.map { sid, r1_trim, r2_trim, _json -> tuple(sid, r1_trim, r2_trim) }
    }

    /********************************
    * the host filter chain. Each pass hands its unmapped pairs to the next; the last one keeps them, since
    * nothing after it would pick them up.
    ********************************/
    def run_host2_filter = wgs_host2_filter_genome_fasta_fnp.name != 'NO_HOST2_FILTER'

    host1_minimap2_out = HOST1_FILT_MAP_MINIMAP2(host_filter_in.map { sid, r1, r2 -> tuple(sid, host1_mmi_path, r1, r2) })
    host1_minimap2_filter_out = HOST1_MINIMAP2_BAM_FILTER_BY_CHROMS(host1_minimap2_out.map { sid, bam_fnp ->
        tuple(sid, "host1_minimap2_filt", bam_fnp, wgs_host1_filter_contigs_fnp, true)
    })

    host1_bwa_out = HOST1_FILT_MAP_BWA(host1_minimap2_filter_out.map { sid, _kept_r1, _kept_r2, unmapped_r1, unmapped_r2, _chrom_tab, _total_tab ->
        tuple(sid, wgs_host1_filter_genome_fasta_fnp, files("${wgs_host1_filter_genome_fasta_fnp}.*"), unmapped_r1, unmapped_r2)
    })
    host1_bwa_filter_out = HOST1_BWA_BAM_FILTER_BY_CHROMS(host1_bwa_out.map { sid, bam_fnp, _flagstat ->
        tuple(sid, "host1_bwa_filt", bam_fnp, wgs_host1_filter_contigs_fnp, run_host2_filter)
    })

    /********************************
    * The second host genome, optional. Skipped when NO_HOST2_FILTER is passed in, which leaves host1's two
    * passes as the whole absolute filter; see the note on --wgs_host2_filter in conf/params/wgs.config.
    ********************************/
    def host_pass_order = ['h1_mm', 'h1_bwa']
    host_passes = host1_minimap2_filter_out.map { r -> tuple(r[0], 'h1_mm', r) }
        .mix(host1_bwa_filter_out.map { r -> tuple(r[0], 'h1_bwa', r) })

    if (run_host2_filter) {
        def host2_mmi_path = file(wgs_host2_filter_genome_fasta_fnp.toString().replaceFirst(/\.(fa|fasta|fna)(\.gz)?$/, '.mmi'))
        host2_minimap2_out = HOST2_FILT_MAP_MINIMAP2(host1_bwa_filter_out.map { sid, _kept_r1, _kept_r2, unmapped_r1, unmapped_r2, _chrom_tab, _total_tab ->
            tuple(sid, host2_mmi_path, unmapped_r1, unmapped_r2)
        })
        host2_minimap2_filter_out = HOST2_MINIMAP2_BAM_FILTER_BY_CHROMS(host2_minimap2_out.map { sid, bam_fnp ->
            tuple(sid, "host2_minimap2_filt", bam_fnp, wgs_host2_filter_contigs_fnp, true)
        })

        host2_bwa_out = HOST2_FILT_MAP_BWA(host2_minimap2_filter_out.map { sid, _kept_r1, _kept_r2, unmapped_r1, unmapped_r2, _chrom_tab, _total_tab ->
            tuple(sid, wgs_host2_filter_genome_fasta_fnp, files("${wgs_host2_filter_genome_fasta_fnp}.*"), unmapped_r1, unmapped_r2)
        })
        host2_bwa_filter_out = HOST2_BWA_BAM_FILTER_BY_CHROMS(host2_bwa_out.map { sid, bam_fnp, _flagstat ->
            tuple(sid, "host2_bwa_filt", bam_fnp, wgs_host2_filter_contigs_fnp, false)
        })

        host_pass_order = ['h1_mm', 'h1_bwa', 'h2_mm', 'h2_bwa']
        host_passes = host_passes
            .mix(host2_minimap2_filter_out.map { r -> tuple(r[0], 'h2_mm', r) })
            .mix(host2_bwa_filter_out.map { r -> tuple(r[0], 'h2_bwa', r) })
    }

    // each pass's kept reads and counts, grouped per sample, in the order the passes ran
    all_filter_out = host_passes
        .map { sid, tag, r -> tuple(sid, [tag, r]) }
        .groupTuple(size: host_pass_order.size())
        .map { sid, recs -> tuple(sid, recs.collectEntries { rec -> [(rec[0]): rec[1]] }) }

    // BAM_FILTER_BY_CHROMS emits: sid, kept_r1, kept_r2, unmapped_r1, unmapped_r2, chrom_tab, total_tab
    // the last bwa pass keeps what no aligner placed so far, contaminants minimap2 missed among it, so its kept reads
    // go through bwa against the contaminants; every other pass's kept reads aligned to a parasite
    if (run_contam_filter) {
        contam_bwa_out = CONTAM_FILT_MAP_BWA(all_filter_out.map { sid, byTag ->
            def last = byTag[host_pass_order.last()]
            tuple(sid, contam_filter_genome_fasta_fnp, files("${contam_filter_genome_fasta_fnp}.*"), last[1], last[2])
        })
        contam_bwa_filter_out = CONTAM_BWA_BAM_FILTER_BY_CHROMS(contam_bwa_out.map { sid, bam_fnp, _flagstat ->
            tuple(sid, "contam_bwa_filt", bam_fnp, contam_filter_contigs_fnp, false)
        })
        kept_by_pass = all_filter_out
            .join(contam_bwa_filter_out.map { r -> tuple(r[0], r) })
            .map { sid, byTag, contam_bwa -> tuple(sid, host_pass_order.init().collect { t -> byTag[t] } + [contam_bwa]) }
        contam_count_tabs = contam_minimap2_filter_out
            .map { r -> tuple(r[0], [r[5], r[6]]) }
            .join(contam_bwa_filter_out.map { r -> tuple(r[0], [r[5], r[6]]) })
            .map { sid, mm_tabs, bwa_tabs -> tuple(sid, mm_tabs + bwa_tabs) }
    } else {
        kept_by_pass = all_filter_out.map { sid, byTag -> tuple(sid, host_pass_order.collect { t -> byTag[t] }) }
        contam_count_tabs = all_filter_out.map { sid, _byTag -> tuple(sid, []) }
    }
    combined_kept = COMBINE_KEPT_FASTQS(kept_by_pass.map { sid, passes ->
        tuple(sid, passes.collect { r -> r[1] }, passes.collect { r -> r[2] }, 'kept')
    })
    // row-bound with the contaminant and residual-host tables, below
    host_count_tabs = all_filter_out.map { sid, byTag ->
        tuple(sid, host_pass_order.collectMany { t -> [byTag[t][5], byTag[t][6]] })
    }

    /********************************
    * residual host. The host passes are absolute -- a pair goes if it maps to a cross-masked host genome -- so
    * host reads from the regions that cross-map to Plasmodium cannot be removed there (that sequence is N), and
    * they end up on the final reference's AT-repeat tracts. This pass scores parasite against the unmasked host
    * in one alignment and drops only the pairs that score better as host.
    ********************************/
    if (host_residual_genome_fasta_fnp.name != 'NO_HOST_RESIDUAL_FILTER') {
        host_residual_filtered = HOST_RESIDUAL_FILTER(
            combined_kept,
            host_residual_genome_fasta_fnp,
            files("${host_residual_genome_fasta_fnp}.*"),
            host_residual_contig_labels_fnp,
            host_residual_dir)
        filtered_kept = host_residual_filtered.reads
        host_residual_count_tabs = host_residual_filtered.count_tab.map { sid, tab -> tuple(sid, [tab]) }
    } else {
        filtered_kept = combined_kept
        host_residual_count_tabs = combined_kept.map { sid, _r1, _r2 -> tuple(sid, []) }
    }

    // one pair of tables per sample covering every filter pass -- host, contaminant and residual host;
    // rows stay distinguishable by their `filter` column
    combined_counts = COMBINE_FILTER_COUNT_TABLES(
        host_count_tabs.join(contam_count_tabs).join(host_residual_count_tabs).map { sid, host_tabs, contam_tabs, residual_tabs ->
            tuple(sid, fastp_trim_info_dir, host_tabs + contam_tabs + residual_tabs)
        })

    // map to final bam
    final_map_in = filtered_kept.map { sid, kept_r1, kept_r2 ->
        tuple(
            sid,
            wgs_final_genome_fasta_fnp,
            files("${wgs_final_genome_fasta_fnp}.*"),
            kept_r1,
            kept_r2
        )
    }

    final_bam_out = FINAL_MAP_BWA(final_map_in)

    //summarize
    fastp_json_tagged = trimmed_ch.map { sid, _r1, _r2, json ->
        tuple(sid, 'fastp', json)
    }

    total_counts_tagged = combined_counts.map { sid, _chrom, total ->
        tuple(sid, 'counts', total)
    }

    final_flagstat_tagged = final_bam_out.map { sid, _bam, _bai, flagstat, _dupstats ->
        tuple(sid, 'flagstat', flagstat)
    }


    all_summary_inputs =
        fastp_json_tagged
            .mix(total_counts_tagged)
            .mix(final_flagstat_tagged)

    summary_in =
    all_summary_inputs
        .map { sid, tag, obj -> tuple(sid, [tag, obj]) }
        .groupTuple(size: 3)
        .map { sid, recs ->
            def byTag = recs.collectEntries { r -> [(r[0]): r[1]] }
            tuple(sid, fastp_trim_info_dir, byTag['fastp'], byTag['counts'], byTag['flagstat'])
        }

    WGS_BUILD_FINAL_SAMPLE_SUMMARY(summary_in)

}
