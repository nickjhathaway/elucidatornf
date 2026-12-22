#!/usr/bin/env nextflow

nextflow.enable.dsl = 2


include { FASTP_TRIM } from '../../../modules/local/run_fastp_pf_rna_seq'
include { MAP_BWA as HOST1_FILT_MAP_BWA} from '../../../modules/local/map_bwa'
include { MAP_BWA as HOST2_FILT_MAP_BWA} from '../../../modules/local/map_bwa'
include { MAP_MINIMAP2 as HOST1_FILT_MAP_MINIMAP2 } from '../../../modules/local/map_minimap2'
include { MAP_MINIMAP2 as HOST2_FILT_MAP_MINIMAP2} from '../../../modules/local/map_minimap2'

include { BAM_FILTER_BY_CHROMS as HOST1_MINIMAP2_BAM_FILTER_BY_CHROMS } from '../../../modules/local/bam_filter_by_chroms'
include { BAM_FILTER_BY_CHROMS as HOST1_BWA_BAM_FILTER_BY_CHROMS} from '../../../modules/local/bam_filter_by_chroms'
include { BAM_FILTER_BY_CHROMS as HOST2_MINIMAP2_BAM_FILTER_BY_CHROMS} from '../../../modules/local/bam_filter_by_chroms'
include { BAM_FILTER_BY_CHROMS as HOST2_BWA_BAM_FILTER_BY_CHROMS} from '../../../modules/local/bam_filter_by_chroms'
include { MAP_MINIMAP2 as CONTAM_FILT_MAP_MINIMAP2 } from '../../../modules/local/map_minimap2'
include { MAP_BWA as CONTAM_FILT_MAP_BWA } from '../../../modules/local/map_bwa'
include { BAM_FILTER_BY_CHROMS as CONTAM_MINIMAP2_BAM_FILTER_BY_CHROMS } from '../../../modules/local/bam_filter_by_chroms'
include { BAM_FILTER_BY_CHROMS as CONTAM_BWA_BAM_FILTER_BY_CHROMS } from '../../../modules/local/bam_filter_by_chroms'
include { COMBINE_KEPT_FASTQ_PAIRS as COMBINE_CONTAM_KEPT_FASTQS } from '../../../modules/local/combine_kept_filtered_fastqs'
include { COMBINE_FILTER_COUNT_TABLES as COMBINE_CONTAM_COUNT_TABLES } from '../../../modules/local/combine_kept_filtered_fastqs'

include { COMBINE_KEPT_FILTERED_FASTQS } from '../../../modules/local/combine_kept_filtered_fastqs'
include { COMBINE_KEPT_FILTERED_COUNTS } from '../../../modules/local/combine_kept_filtered_fastqs'

include { RNASEQ_SALMON_INDEX_CHECK } from '../../../modules/local/rnaseq_salmon_index'
include { RNASEQ_SALMON_INDEX_BUILD } from '../../../modules/local/rnaseq_salmon_index'
include { SALMON_QUANT as FINAL_SALMON_QUANT } from '../../../modules/local/salmon_quant'
include { SALMON_QUANT as INITIAL_SALMON_QUANT } from '../../../modules/local/salmon_quant'
include { SALMON_QUANT_COMBINE as FINAL_SALMON_QUANT_COMBINE} from '../../../modules/local/salmon_quant_combine'
include { SALMON_QUANT_COMBINE as INITIAL_SALMON_QUANT_COMBINE} from '../../../modules/local/salmon_quant_combine'

include { RUN_MUSIC_DECOMP_PF } from '../../../modules/local/running_music_decomp_pf'
include { RUN_INSTAPRISM_DECONVOLUTION_PF } from '../../../modules/local/running_instaprism_deconvolution_pf'

include { KMER_SET_FILTER } from '../../../modules/local/extract_by_kmer_sets'
include { KMER_SET_SORT } from '../../../modules/local/extract_by_kmer_sets'
include { COMBINE_KMER_EXTRACTION_COUNTS as COMBINE_KMER_FILTER_COUNTS } from '../../../modules/local/extract_by_kmer_sets'
include { COMBINE_KMER_EXTRACTION_COUNTS as COMBINE_KMER_SORT_COUNTS } from '../../../modules/local/extract_by_kmer_sets'

include { RNASEQ_SAMPLE_SUMMARY } from '../../../modules/local/rnaseq_summary'
include { RNASEQ_RUN_SUMMARY } from '../../../modules/local/rnaseq_summary'
include { RNASEQ_RESULTS_README } from '../../../modules/local/rnaseq_summary'

include { PATHWEAVER_ASSEMBLE_SORTED } from '../../../modules/local/pathweaver_assemble_sorted'
include { RNASEQ_JOINT_QUANT_REFS } from '../../../modules/local/rnaseq_joint_quant'
include { RNASEQ_JOINT_QUANT } from '../../../modules/local/rnaseq_joint_quant'


// Published per-sample outputs that the cohort-level steps (quant combining,
// deconvolution, count combining, run summary) need from every sample, including
// samples processed by an earlier run into the same output directory.
def rnaseqPublishedOutputs(output_dir, sample_id) {
    def counts_dir = "${output_dir}/kmer_extraction/counts"
    def count_tabs = ['extractionCounts', 'multihitCounts', 'inversePairsCounts']
    return [
        initial_quant      : file("${output_dir}/initial_quants/${sample_id}_salmon_quants_quant.sf.gz"),
        filtered_quant     : file("${output_dir}/filtered_quants/${sample_id}_salmon_quants_quant.sf.gz"),
        kmer_filter_counts : count_tabs.collect { tab -> file("${counts_dir}/${sample_id}_kmer_filter_${tab}.tab.txt") },
        kmer_sort_counts   : count_tabs.collect { tab -> file("${counts_dir}/${sample_id}_kmer_sort_${tab}.tab.txt") },
        summary            : file("${output_dir}/summary/${sample_id}_rnaseq_summary.tab.txt"),
    ]
}

// PATHWEAVER_ASSEMBLE_SORTED inputs for one sample: one per set with paired sorted reads
def pathweaverInputs(sets, pathweaver_dir, sample_id, fastqs) {
    def by_name = fastqs.collectEntries { f -> [(f.name): f] }
    return sets.findAll { set -> by_name["${set}_R1.fastq.gz"] && by_name["${set}_R2.fastq.gz"] }
        .collect { set ->
            tuple(sample_id, set, by_name["${set}_R1.fastq.gz"], by_name["${set}_R2.fastq.gz"],
                  by_name["${set}.fastq.gz"] ?: [], "${pathweaver_dir}/${sample_id}")
        }
}

// per-sample tables of the joint quant, published in joint_quants/
def jointQuantTableNames() {
    return ['set_counts', 'pathweaver_group_counts', 'contig_counts', 'vsa_gene_counts', 'domain_counts']
}

def jointQuantTables(joint_dir, sample_id) {
    return jointQuantTableNames()
        .collect { table -> file("${joint_dir}/${sample_id}_${table}.tsv") }
}

// A sample is skipped only when every output above exists; anything less reruns it in full.
def rnaseqSampleComplete(output_dir, sample_id) {
    def outs = rnaseqPublishedOutputs(output_dir, sample_id)
    def all_files = [outs.initial_quant, outs.filtered_quant, outs.summary] + outs.kmer_filter_counts + outs.kmer_sort_counts
    return all_files.every { f -> f.exists() }
}


workflow RUN_RNASEQ_PROCESS_PF{
    take:
    input_fastq_dir //a directory with all fastqs to be analyzed
    output_dir // the output directory
    rnaseq_host1_filter_genome_fasta_fnp
    rnaseq_host1_filter_contigs_fnp
    rnaseq_host2_filter_genome_fasta_fnp
    rnaseq_host2_filter_contigs_fnp
    salmon_index
    salmon_build          // gentrome and decoys a salmon index can be rebuilt from, from RnaseqRefFiles.resolveSalmonBuild
    single_cell_seurat_r_object_fnp
    kmer_filter_table_fnp // k-mer sets whose reads are removed before sorting (e.g. mycoplasma, Pf rRNA)
    kmer_sort_table_fnp   // k-mer sets to sort the remaining reads into (e.g. vars, rifins, stevors)
    joint_quant           // joint quant inputs, from RnaseqRefFiles.resolveJointQuant
    contam                // contaminant filter inputs, from RnaseqRefFiles.resolveContam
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

    /*
    Create output directories
    Publish dirs are handed to processes as strings: a Path val is hashed like a
    file, by mtime, so publishing into the dir would invalidate -resume for every
    task that received it.
    */
    def fastp_trim_info_dir = "${output_dir}/fastp_and_filter_info"
    file(fastp_trim_info_dir).mkdirs()

    def human_removed_fastqs_dir = file("${output_dir}/human_removed_fastqs")
    human_removed_fastqs_dir.mkdirs()

    // CLI params arrive as strings, so a plain truthiness test would treat "false" as on
    def skip_existing = params.rnaseq_skip_existing.toString().toBoolean()

    samples_ch = channel
        .fromFilePairs(
            "${input_fastq_dir}/*_{R,}{1,2}*.{fq,fastq}.gz",
            flat: true
        )
        .filter { sid, _r1, _r2 ->
            // if no keep file, keep everything
            keep_set == null || keep_set.contains(sid)
        }
        .map { sid, r1, r2 ->
            tuple(rename_map.get(sid, sid), [r1, r2])
        }
        .unique()
        .branch { final_id, _reads ->
            done: skip_existing && rnaseqSampleComplete(output_dir, final_id)
            todo: true
        }

    READS_CH = samples_ch.todo.map { final_id, reads ->
        tuple(final_id, reads, fastp_trim_info_dir)
    }

    // processed by an earlier run into this output dir: only their published
    // per-sample outputs are fed into the cohort-level steps below
    samples_ch.done.subscribe { final_id, _reads ->
        log.info "skipping ${final_id}, already processed in ${output_dir}"
    }
    done_outputs_ch = samples_ch.done.map { final_id, _reads ->
        rnaseqPublishedOutputs(output_dir, final_id)
    }

    // set up paths for minimap2 index files
    def host1_mmi = rnaseq_host1_filter_genome_fasta_fnp
        .toString()
        .replaceFirst(/\.(fa|fasta|fna)(\.gz)?$/, '.mmi')
    def host1_mmi_path = file(host1_mmi)

    def host2_mmi = rnaseq_host2_filter_genome_fasta_fnp
        .toString()
        .replaceFirst(/\.(fa|fasta|fna)(\.gz)?$/, '.mmi')
    def host2_mmi_path = file(host2_mmi)

    // run fastp
    fastp_ch = FASTP_TRIM(READS_CH)
    trimmed_ch = fastp_ch.trimmed

    /********************************
    * The salmon index
    *
    * salmon refuses an index built by another version of itself, 2.8.0 against 2.11.0 included, so the index a
    * reference package ships pins the pipeline to one salmon. Only the salmon in the container knows whether it
    * can read the index we were given, so it is asked here; when it cannot, and the package ships the gentrome
    * and decoy list, a new index is built and published as salmon_index_<version> beside the old one. That is
    * about 11 minutes once, rather than a run that dies at the first quant.
    ********************************/
    def salmon_rebuild_dir = params.rnaseq_salmon_index_rebuild_dir ?: "${salmon_index.parent}"
    if (!salmon_build.enabled) {
        salmon_index_ch = channel.value(salmon_index)
    }
    else {
        if (!salmon_index.exists()) {
            log.info "salmon index: none at ${salmon_index}, building one from ${salmon_build.files.rnaseq_salmon_gentrome_fnp}"
            salmon_index_ch = RNASEQ_SALMON_INDEX_BUILD(channel.value(
                tuple(salmon_build.files.rnaseq_salmon_gentrome_fnp,
                      salmon_build.files.rnaseq_salmon_decoys_fnp,
                      salmon_rebuild_dir)))
        }
        else {
            salmon_verdict_ch = RNASEQ_SALMON_INDEX_CHECK(salmon_index)
                .map { verdict -> verdict.text.trim().tokenize('\t') }
            salmon_verdict_ch.subscribe { verdict ->
                log.info verdict[0] == 'ok'
                    ? "salmon index: using ${salmon_index} (${verdict[2]})"
                    : "salmon index: rebuilding, ${verdict[2]}. The new index is published as " +
                      "salmon_index_${verdict[1]} in ${salmon_rebuild_dir}; point salmon_index at it, or rerun " +
                      "assets/reference_setup/build_reference_indexes.py, so later runs skip this"
            }
            salmon_checked_ch = salmon_verdict_ch.branch { verdict ->
                usable: verdict[0] == 'ok'
                rebuild: true
            }
            salmon_rebuild_in = salmon_checked_ch.rebuild.map { _verdict ->
                tuple(salmon_build.files.rnaseq_salmon_gentrome_fnp,
                      salmon_build.files.rnaseq_salmon_decoys_fnp,
                      salmon_rebuild_dir)
            }
            salmon_index_ch = salmon_checked_ch.usable
                .map { _verdict -> salmon_index }
                .mix(RNASEQ_SALMON_INDEX_BUILD(salmon_rebuild_in))
                .first()
        }
    }

    // initial quant sf
    def initial_quants_dir = "${output_dir}/initial_quants"
    file(initial_quants_dir).mkdirs()
    initial_salmon_in = trimmed_ch.combine(salmon_index_ch).map { sid, r1_trim, r2_trim, _json, index ->
        tuple(sid, index, r1_trim, r2_trim, initial_quants_dir)
    }
    //combine initial quants
    INITIAL_SALMON_QUANT(initial_salmon_in)
    initial_salmon_combine_in = INITIAL_SALMON_QUANT.out
        .map { _sample_id, quant_sf, _lib_format, _meta_info -> quant_sf }
        .mix(done_outputs_ch.map { outs -> outs.initial_quant })
        .collect()
        .map {all_quant_fnps -> tuple(all_quant_fnps, initial_quants_dir) }

    INITIAL_SALMON_QUANT_COMBINE(initial_salmon_combine_in)

    // map minimap2 to host 1 filter
    host1_minimap2_in = trimmed_ch.map { sid, r1_trim, r2_trim, _json ->
        tuple(sid, host1_mmi_path, r1_trim, r2_trim)
    }
    host1_minimap2_out = HOST1_FILT_MAP_MINIMAP2(host1_minimap2_in)
    // filter by host 1 filter on minimap2
    host1_minimap2_filt_in = host1_minimap2_out.map{sid, bam_fnp ->
        tuple(sid, "host1_minimap2_filt", bam_fnp, rnaseq_host1_filter_contigs_fnp, true)
    }
    host1_minimap2_filter_out = HOST1_MINIMAP2_BAM_FILTER_BY_CHROMS(host1_minimap2_filt_in)

    // map bwa to host 1 filter
    host1_bwa_map_in = host1_minimap2_filter_out.map{sid, _kept_r1, _kept_r2, unmapped_r1, unmapped_r2, _chrom_tab, _total_tab ->
        tuple(sid, rnaseq_host1_filter_genome_fasta_fnp, files("${rnaseq_host1_filter_genome_fasta_fnp}.*"), unmapped_r1, unmapped_r2)
    }
    host1_bwa_map_out = HOST1_FILT_MAP_BWA(host1_bwa_map_in)
    // filter by host 1 filter on bwa
    host1_bwa_filt_in = host1_bwa_map_out.map{sid, bam_fnp, _flagstat ->
        tuple(sid, "host1_bwa_filt", bam_fnp, rnaseq_host1_filter_contigs_fnp, true)
    }
    host1_bwa_filter_out = HOST1_BWA_BAM_FILTER_BY_CHROMS(host1_bwa_filt_in)

    // map minimap2 to host 2 filter
    host2_minimap2_in = host1_bwa_filter_out.map { sid, _kept_r1, _kept_r2, unmapped_r1, unmapped_r2, _chrom_tab, _total_tab ->
        tuple(sid, host2_mmi_path, unmapped_r1, unmapped_r2)
    }
    host2_minimap2_out = HOST2_FILT_MAP_MINIMAP2(host2_minimap2_in)
    // filter by host 2 filter on minimap2
    host2_minimap2_filt_in = host2_minimap2_out.map{sid, bam_fnp ->
        tuple(sid, "host2_minimap2_filt", bam_fnp, rnaseq_host2_filter_contigs_fnp, true)
    }
    host2_minimap2_filter_out = HOST2_MINIMAP2_BAM_FILTER_BY_CHROMS(host2_minimap2_filt_in)

    // map bwa to host 2 filter
    host2_bwa_map_in = host2_minimap2_filter_out.map{sid, _kept_r1, _kept_r2, unmapped_r1, unmapped_r2, _chrom_tab, _total_tab ->
        tuple(sid, rnaseq_host2_filter_genome_fasta_fnp, files("${rnaseq_host2_filter_genome_fasta_fnp}.*"), unmapped_r1, unmapped_r2)
    }
    host2_bwa_map_out = HOST2_FILT_MAP_BWA(host2_bwa_map_in)
    // filter by host 2 filter on bwa
    host2_bwa_filt_in = host2_bwa_map_out.map{sid, bam_fnp, _flagstat ->
        tuple(sid, "host2_bwa_filt", bam_fnp, rnaseq_host2_filter_contigs_fnp, false)
    }
    host2_bwa_filter_out = HOST2_BWA_BAM_FILTER_BY_CHROMS(host2_bwa_filt_in)

    //combine all kept files
    // kept reads from each pass
    kept_host1_minimap2 = host1_minimap2_filter_out.map { sid, kept_r1, kept_r2, _unm1, _unm2, _chrom, _total ->
        tuple(sid, kept_r1, kept_r2)
    }

    kept_host1_bwa = host1_bwa_filter_out.map { sid, kept_r1, kept_r2, _unm1, _unm2, _chrom, _total ->
        tuple(sid, kept_r1, kept_r2)
    }

    kept_host2_minimap2 = host2_minimap2_filter_out.map { sid, kept_r1, kept_r2, _unm1, _unm2, _chrom, _total ->
        tuple(sid, kept_r1, kept_r2)
    }

    kept_host2_bwa = host2_bwa_filter_out.map { sid, kept_r1, kept_r2, _unm1, _unm2, _chrom, _total ->
        tuple(sid, kept_r1, kept_r2)
    }
    kept_host1_minimap2_tagged = kept_host1_minimap2.map { sid, r1, r2 -> tuple(sid, 'h1_mm',  r1, r2) }
    kept_host1_bwa_tagged      = kept_host1_bwa.map      { sid, r1, r2 -> tuple(sid, 'h1_bwa', r1, r2) }
    kept_host2_minimap2_tagged = kept_host2_minimap2.map { sid, r1, r2 -> tuple(sid, 'h2_mm',  r1, r2) }
    kept_host2_bwa_tagged      = kept_host2_bwa.map      { sid, r1, r2 -> tuple(sid, 'h2_bwa', r1, r2) }

    all_kept =
        kept_host1_minimap2_tagged
            .mix(kept_host1_bwa_tagged)
            .mix(kept_host2_minimap2_tagged)
            .mix(kept_host2_bwa_tagged)

    // group by sample_id; each record is [tag, r1, r2]
    combine_in =
        all_kept
            .map { sid, tag, r1, r2 -> tuple(sid, [tag, r1, r2]) }
            .groupTuple(size: 4)
            .map { sid, recs ->
                def byTag = recs.collectEntries { r -> [(r[0]): r] }

                tuple(
                    sid,
                    byTag['h1_mm'][1],  byTag['h1_mm'][2],
                    byTag['h1_bwa'][1], byTag['h1_bwa'][2],
                    byTag['h2_mm'][1],  byTag['h2_mm'][2],
                    byTag['h2_bwa'][1], byTag['h2_bwa'][2]
                )
            }
    combined_kept = COMBINE_KEPT_FILTERED_FASTQS(combine_in)
    // emits: tuple(sid, sid_kept_R1.fastq.gz, sid_kept_R2.fastq.gz)

    /********************************
    * reagent contaminants and mycoplasma, the same pass the WGS workflow runs: the host-depleted reads mapped to
    * parasites + contaminants, pairs on the contaminant contigs removed, unmapped pairs kept. minimap2 first, then
    * bwa on what minimap2 left unmapped, which catches the divergent strains minimap2's seeds miss. Reads spanning
    * an intron simply stay unmapped here, and unmapped pairs are kept, so nothing parasite is lost to the genome
    * being unspliced. Off when --rnaseq_contam_filter is false, and then the host-kept reads pass straight through.
    ********************************/
    if (contam.enabled) {
        def contam_fasta = contam.files.rnaseq_contam_filter_genome_fasta_fnp
        def contam_contigs = contam.files.rnaseq_contam_filter_contigs_fnp
        def contam_mmi_path = file(contam_fasta.toString().replaceFirst(/\.(fa|fasta|fna)(\.gz)?$/, '.mmi'))

        contam_minimap2_out = CONTAM_FILT_MAP_MINIMAP2(combined_kept.map { sid, r1, r2 ->
            tuple(sid, contam_mmi_path, r1, r2)
        })
        contam_minimap2_filter_out = CONTAM_MINIMAP2_BAM_FILTER_BY_CHROMS(contam_minimap2_out.map { sid, bam_fnp ->
            tuple(sid, "contam_minimap2_filt", bam_fnp, contam_contigs, true)
        })
        contam_bwa_out = CONTAM_FILT_MAP_BWA(contam_minimap2_filter_out.map { sid, _kept_r1, _kept_r2, unmapped_r1, unmapped_r2, _chrom_tab, _total_tab ->
            tuple(sid, contam_fasta, files("${contam_fasta}.*"), unmapped_r1, unmapped_r2)
        })
        contam_bwa_filter_out = CONTAM_BWA_BAM_FILTER_BY_CHROMS(contam_bwa_out.map { sid, bam_fnp, _flagstat ->
            tuple(sid, "contam_bwa_filt", bam_fnp, contam_contigs, false)
        })

        contam_filter_out = contam_minimap2_filter_out.join(contam_bwa_filter_out)

        clean_kept = COMBINE_CONTAM_KEPT_FASTQS(contam_filter_out
            .map { sid, mm_r1, mm_r2, _mm_un_r1, _mm_un_r2, _mm_chrom, _mm_total, bwa_r1, bwa_r2, _bwa_un_r1, _bwa_un_r2, _bwa_chrom, _bwa_total ->
                tuple(sid, [mm_r1, bwa_r1], [mm_r2, bwa_r2], 'contam_kept')
            })

        // published beside the other filter info; what this pass caught is the point of running it
        COMBINE_CONTAM_COUNT_TABLES(contam_filter_out
            .map { sid, _mm_r1, _mm_r2, _mm_un_r1, _mm_un_r2, mm_chrom, mm_total, _bwa_r1, _bwa_r2, _bwa_un_r1, _bwa_un_r2, bwa_chrom, bwa_total ->
                tuple(sid, fastp_trim_info_dir, [mm_chrom, mm_total, bwa_chrom, bwa_total])
            })
    } else {
        clean_kept = combined_kept
    }

    //combine the filtered counts
    filt_counts_host1_minimap2 = host1_minimap2_filter_out.map { sid, _kept_r1, _kept_r2, _unm1, _unm2, chrom, total ->
        tuple(sid, chrom, total)
    }

    filt_counts_host1_bwa = host1_bwa_filter_out.map { sid, _kept_r1, _kept_r2, _unm1, _unm2, chrom, total ->
        tuple(sid, chrom, total)
    }

    filt_counts_host2_minimap2 = host2_minimap2_filter_out.map { sid, _kept_r1, _kept_r2, _unm1, _unm2, chrom, total ->
        tuple(sid, chrom, total)
    }

    filt_counts_host2_bwa = host2_bwa_filter_out.map { sid, _kept_r1, _kept_r2, _unm1, _unm2, chrom, total ->
        tuple(sid, chrom, total)
    }
    filt_counts_host1_minimap2_tagged = filt_counts_host1_minimap2.map { sid, chrom, total -> tuple(sid, 'h1_mm',  chrom, total) }
    filt_counts_host1_bwa_tagged      = filt_counts_host1_bwa.map      { sid, chrom, total -> tuple(sid, 'h1_bwa', chrom, total) }
    filt_counts_host2_minimap2_tagged = filt_counts_host2_minimap2.map { sid, chrom, total -> tuple(sid, 'h2_mm',  chrom, total) }
    filt_counts_host2_bwa_tagged      = filt_counts_host2_bwa.map      { sid, chrom, total -> tuple(sid, 'h2_bwa', chrom, total) }

    all_filt_counts =
        filt_counts_host1_minimap2_tagged
            .mix(filt_counts_host1_bwa_tagged)
            .mix(filt_counts_host2_minimap2_tagged)
            .mix(filt_counts_host2_bwa_tagged)

    // group by sample_id; each record is [tag, chrom, total]
    combine_filt_counts_in =
        all_filt_counts
            .map { sid, tag, chrom, total -> tuple(sid, [tag, chrom, total]) }
            .groupTuple(size: 4)
            .map { sid, recs ->
                def byTag = recs.collectEntries { r -> [(r[0]): r] }
                tuple(
                    sid, fastp_trim_info_dir,
                    byTag['h1_mm'][1],  byTag['h1_mm'][2],
                    byTag['h1_bwa'][1], byTag['h1_bwa'][2],
                    byTag['h2_mm'][1],  byTag['h2_mm'][2],
                    byTag['h2_bwa'][1], byTag['h2_bwa'][2]
                )
            }
    //combined_counts =
    COMBINE_KEPT_FILTERED_COUNTS(combine_filt_counts_in)


    // quant filtered results
    def filtered_quants_dir = "${output_dir}/filtered_quants"
    file(filtered_quants_dir).mkdirs()
    final_salmon_in = clean_kept.combine(salmon_index_ch).map { sid, kept_r1, kept_r2, index ->
        tuple(
            sid,
            index,
            kept_r1,
            kept_r2,
            filtered_quants_dir
        )
    }

    //combine the initial quants so summary can be run on them

    // run quant on filtered fastqs
    FINAL_SALMON_QUANT(final_salmon_in)

    // combining the quants and running music on it
    final_salmon_combine_in = FINAL_SALMON_QUANT.out
        .map { _sample_id, quant_sf, _lib_format, _meta_info -> quant_sf }
        .mix(done_outputs_ch.map { outs -> outs.filtered_quant })
        .collect()
        .map {all_quant_fnps -> tuple(all_quant_fnps, filtered_quants_dir) }

    FINAL_SALMON_QUANT_COMBINE(final_salmon_combine_in)
    RUN_MUSIC_DECOMP_PF(FINAL_SALMON_QUANT_COMBINE.out.combined_quants_fnp.map { combined_quants_fnp -> tuple(combined_quants_fnp, single_cell_seurat_r_object_fnp, filtered_quants_dir)})
    RUN_INSTAPRISM_DECONVOLUTION_PF(FINAL_SALMON_QUANT_COMBINE.out.combined_quants_fnp.map { combined_quants_fnp -> tuple(combined_quants_fnp, single_cell_seurat_r_object_fnp, filtered_quants_dir)})

    // k-mer set extraction on the host-depleted reads: first remove mycoplasma and
    // Pf rRNA reads, then sort what remains by gene/gene family
    def kmer_extraction_dir = "${output_dir}/kmer_extraction"
    file(kmer_extraction_dir).mkdirs()

    // nonUniqueKmers_<table name> beside each table, staged alongside it when present
    def kmer_filter_non_unique = RnaseqRefFiles.nonUniqueKmerTable(kmer_filter_table_fnp) ?: []
    def kmer_sort_non_unique = RnaseqRefFiles.nonUniqueKmerTable(kmer_sort_table_fnp) ?: []

    KMER_SET_FILTER(clean_kept.map { sid, kept_r1, kept_r2 ->
        tuple(sid, kept_r1, kept_r2, kmer_filter_table_fnp, kmer_filter_non_unique, kmer_extraction_dir)
    })
    KMER_SET_SORT(KMER_SET_FILTER.out.kept.map { sid, kept_r1, kept_r2 ->
        tuple(sid, kept_r1, kept_r2, kmer_sort_table_fnp, kmer_sort_non_unique, kmer_extraction_dir)
    })
    // a sample with no reads sorted to any gene has nothing to assemble; say so instead of finishing quietly
    KMER_SET_SORT.out.counts
        .map { sid, _extraction, _multihit, _inverse_pairs -> tuple(sid, true) }
        .join(KMER_SET_SORT.out.fastqs.map { sid, _fastqs -> tuple(sid, true) }, remainder: true)
        .filter { _sid, _counted, sorted -> sorted == null }
        .subscribe { sid, _counted, _sorted ->
            log.warn "${sid}: the k-mer sort assigned no reads to any gene, so nothing is assembled; check its read length against --rnaseq_kmer_sort_min_read_length"
        }

    COMBINE_KMER_FILTER_COUNTS(KMER_SET_FILTER.out.counts
        .map { _sid, extraction, multihit, inverse_pairs -> [extraction, multihit, inverse_pairs] }
        .mix(done_outputs_ch.map { outs -> outs.kmer_filter_counts })
        .collect()
        .map { all_tabs -> tuple('kmer_filter', all_tabs, kmer_extraction_dir) })
    COMBINE_KMER_SORT_COUNTS(KMER_SET_SORT.out.counts
        .map { _sid, extraction, multihit, inverse_pairs -> [extraction, multihit, inverse_pairs] }
        .mix(done_outputs_ch.map { outs -> outs.kmer_sort_counts })
        .collect()
        .map { all_tabs -> tuple('kmer_sort', all_tabs, kmer_extraction_dir) })

    // read accounting and QC per sample: input -> fastp -> host / non-host ->
    // Pf, mycoplasma, undetermined -> sorted genes, plus salmon mapping rates
    def summary_dir = "${output_dir}/summary"
    file(summary_dir).mkdirs()

    sample_summary_in = trimmed_ch
        .map { sid, _r1_trim, _r2_trim, fastp_json -> tuple(sid, fastp_json) }
        .join(COMBINE_KEPT_FILTERED_COUNTS.out.map { sid, _by_chrom, total_counts -> tuple(sid, total_counts) }, failOnMismatch: true)
        .join(KMER_SET_FILTER.out.counts.map { sid, extraction, _multihit, _inverse_pairs -> tuple(sid, extraction) }, failOnMismatch: true)
        .join(KMER_SET_SORT.out.counts.map { sid, extraction, _multihit, _inverse_pairs -> tuple(sid, extraction) }, failOnMismatch: true)
        .join(INITIAL_SALMON_QUANT.out.map { sid, _quant_sf, lib_format, meta_info -> tuple(sid, meta_info, lib_format) }, failOnMismatch: true)
        .join(FINAL_SALMON_QUANT.out.map { sid, _quant_sf, _lib_format, meta_info -> tuple(sid, meta_info) }, failOnMismatch: true)
        .map { sid, fastp_json, total_counts, filter_counts, sort_counts, initial_meta, initial_lib_format, filtered_meta ->
            tuple(sid, fastp_json, total_counts, filter_counts, sort_counts, initial_meta, initial_lib_format, filtered_meta, summary_dir)
        }
    RNASEQ_SAMPLE_SUMMARY(sample_summary_in)

    RNASEQ_RUN_SUMMARY(RNASEQ_SAMPLE_SUMMARY.out
        .map { _sid, sample_summary -> sample_summary }
        .mix(done_outputs_ch.map { outs -> outs.summary })
        .collect()
        .map { summaries -> tuple(summaries, summary_dir) })

    // a README describing this results directory, written after the run summary
    def readme_refs = [
        ref_files_dir          : params.rnaseq_ref_files_dir ?: 'none (each file set by its own flag)',
        host1_genome           : "${rnaseq_host1_filter_genome_fasta_fnp}",
        host1_contigs          : "${rnaseq_host1_filter_contigs_fnp}",
        host2_genome           : "${rnaseq_host2_filter_genome_fasta_fnp}",
        host2_contigs          : "${rnaseq_host2_filter_contigs_fnp}",
        salmon_index           : salmon_build.enabled
            ? "${salmon_index} (rebuilt as salmon_index_<salmon version> in ${salmon_rebuild_dir} when this salmon cannot read it)"
            : "${salmon_index}",
        kmer_filter_table      : "${kmer_filter_table_fnp}",
        kmer_sort_table        : "${kmer_sort_table_fnp}",
        single_cell            : "${single_cell_seurat_r_object_fnp}",
        non_unique_kmer_tables : [kmer_filter_non_unique, kmer_sort_non_unique].findAll { f -> f }.collect { f -> f.name }.join(', ') ?: 'none',
        joint_pf_genome        : joint_quant.enabled ? "${joint_quant.files.rnaseq_pf_genome_fnp}" : 'joint quant off',
        joint_pf_transcripts   : joint_quant.enabled ? (joint_quant.files.rnaseq_pf_transcripts_fnp ? "${joint_quant.files.rnaseq_pf_transcripts_fnp}" : 'host2 sequences not in the host2 contigs file') : 'joint quant off',
        joint_gene_sets        : joint_quant.enabled ? "${joint_quant.files.rnaseq_joint_quant_gene_sets_fnp}" : 'joint quant off',
        joint_hmms             : joint_quant.enabled ? (joint_quant.hmms.collect { set, f -> "${set}: ${f}" }.join(', ') ?: 'none') : 'joint quant off',
    ]
    RNASEQ_RESULTS_README(RNASEQ_RUN_SUMMARY.out.map { run_summary ->
        tuple(run_summary, file("${projectDir}/assets/rnaseq_results_README.md"), readme_refs, "${output_dir}")
    })

    // PathWeaver on the sorted reads of the chosen sets. Skipped samples are assembled from their
    // published sorted fastqs when an assembly is missing, so sets can be added to an existing outdir.
    def pathweaver_sets = params.rnaseq_pathweaver_gene_sets.toString().tokenize(',')*.trim().findAll { s -> s }
    def pathweaver_dir = "${output_dir}/pathweaver_assemblies"
    def sorted_fastqs_dir = "${kmer_extraction_dir}/sorted_fastqs"

    pathweaver_new_in = KMER_SET_SORT.out.fastqs
        .flatMap { sid, fastqs -> pathweaverInputs(pathweaver_sets, pathweaver_dir, sid, fastqs instanceof List ? fastqs : [fastqs]) }
    pathweaver_done_in = samples_ch.done
        .flatMap { final_id, _reads ->
            def missing = pathweaver_sets.findAll { set -> !file("${pathweaver_dir}/${final_id}/${set}_output_aboveCutOff.fasta").exists() }
            def published = missing.collectMany { set -> ["${set}_R1.fastq.gz", "${set}_R2.fastq.gz", "${set}.fastq.gz"] }
                .collect { name -> file("${sorted_fastqs_dir}/${final_id}/${name}") }
                .findAll { f -> f.exists() }
            pathweaverInputs(pathweaver_sets, pathweaver_dir, final_id, published)
        }
    PATHWEAVER_ASSEMBLE_SORTED(pathweaver_new_in.mix(pathweaver_done_in))

    // Joint salmon quant of the Pf transcripts plus a sample's contigs, once all its sets are assembled.
    // A skipped sample is quantified again when its tables are missing or one of its assemblies is rebuilt.
    if( joint_quant.enabled ) {
        def joint_dir = "${output_dir}/joint_quants"
        file(joint_dir).mkdirs()
        // skipped samples: (sample, sets with sorted reads, published assemblies, needs a joint quant)
        joint_done = samples_ch.done
            .map { final_id, _reads ->
                def sets = pathweaver_sets.findAll { set ->
                    ["${set}_R1.fastq.gz", "${set}_R2.fastq.gz"].every { name -> file("${sorted_fastqs_dir}/${final_id}/${name}").exists() }
                }
                def assemblies = sets.collect { set -> file("${pathweaver_dir}/${final_id}/${set}_output_aboveCutOff.fasta") }
                def rebuilt = assemblies.any { f -> !f.exists() }
                def complete = jointQuantTables(joint_dir, final_id).every { f -> f.exists() }
                tuple(final_id, sets.size(), assemblies.findAll { f -> f.exists() }, rebuilt || !complete)
            }
        joint_done_todo = joint_done.filter { _sid, n_sets, _assemblies, todo -> todo && n_sets > 0 }

        // number of assemblies each sample waits for
        joint_expected = KMER_SET_SORT.out.fastqs
            .map { sid, fastqs -> tuple(sid, pathweaverInputs(pathweaver_sets, pathweaver_dir, sid, fastqs instanceof List ? fastqs : [fastqs]).size()) }
            .mix(joint_done_todo.map { sid, n_sets, _assemblies, _todo -> tuple(sid, n_sets) })
            .filter { _sid, n_sets -> n_sets > 0 }

        // the shared references, built only when some sample needs a joint quant
        def hmm_sets = joint_quant.hmms.keySet().toList().sort()
        RNASEQ_JOINT_QUANT_REFS(joint_expected.first().map { _first ->
            tuple(rnaseq_host2_filter_genome_fasta_fnp,
                  rnaseq_host2_filter_contigs_fnp,
                  joint_quant.files.rnaseq_pf_transcripts_fnp ?: [],
                  joint_quant.files.rnaseq_pf_genome_fnp,
                  joint_quant.files.rnaseq_joint_quant_gene_sets_fnp,
                  hmm_sets.collect { set -> joint_quant.hmms[set] },
                  hmm_sets)
        })

        joint_contigs = PATHWEAVER_ASSEMBLE_SORTED.out.assemblies
            .map { sid, _set, fasta -> tuple(sid, fasta) }
            .mix(joint_done_todo.flatMap { sid, _n_sets, assemblies, _todo -> assemblies.collect { f -> tuple(sid, f) } })
            .combine(joint_expected, by: 0)
            .map { sid, fasta, n_sets -> tuple(groupKey(sid, n_sets), fasta) }
            .groupTuple()
            .map { key, fastas -> tuple(key.toString(), fastas.sort { f -> f.name }) }

        // host-removed reads, the filtered quant and the k-mer sort counts of each sample
        joint_reads = clean_kept
            .join(FINAL_SALMON_QUANT.out.map { sid, quant_sf, _lib_format, _meta_info -> tuple(sid, quant_sf) }, failOnMismatch: true)
            .join(KMER_SET_SORT.out.counts.map { sid, extraction, _multihit, _inverse_pairs -> tuple(sid, extraction) }, failOnMismatch: true)
            .mix(joint_done_todo.map { sid, _n_sets, _assemblies, _todo ->
                def outs = rnaseqPublishedOutputs(output_dir, sid)
                tuple(sid, file("${human_removed_fastqs_dir}/${sid}_kept_R1.fastq.gz"), file("${human_removed_fastqs_dir}/${sid}_kept_R2.fastq.gz"),
                      outs.filtered_quant, outs.kmer_sort_counts[0])
            })

        RNASEQ_JOINT_QUANT(joint_contigs
            .join(joint_reads)
            .combine(RNASEQ_JOINT_QUANT_REFS.out)
            .map { sid, fastas, r1, r2, quant_sf, kmer_counts, gentrome, decoys, tx2gene, vsa_tx, gene_sets, hmm_db ->
                tuple(sid, fastas, r1, r2, quant_sf, kmer_counts, gentrome, decoys, tx2gene, vsa_tx, gene_sets, hmm_db, joint_dir)
            })

        // run-wide tables, from this run's samples and the skipped samples' published tables
        def joint_table_names = jointQuantTableNames()
        RNASEQ_JOINT_QUANT.out
            .flatMap { _sid, _quant_sf, _lib_format, _meta_info, set_counts, group_counts, contig_counts, gene_counts, domain_counts ->
                [set_counts, group_counts, contig_counts, gene_counts, domain_counts]
            }
            .mix(joint_done.filter { _sid, _n_sets, _assemblies, todo -> !todo }
                .flatMap { sid, _n_sets, _assemblies, _todo -> jointQuantTables(joint_dir, sid) })
            .collectFile(keepHeader: true, sort: { f -> f.name }, storeDir: joint_dir) { f ->
                def table = joint_table_names.find { name -> f.name.endsWith("_${name}.tsv") }
                ["all_${table}.tsv", f]
            }
    }

}
