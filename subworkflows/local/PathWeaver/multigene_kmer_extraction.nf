#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include { FASTQ_MD5 } from '../../../modules/local/fastq_md5'
include { KMER_SET_EXTRACT } from '../../../modules/local/extract_by_kmer_sets'
include { PATHWEAVER_ASSEMBLE_KMER_SET } from '../../../modules/local/pathweaver_assemble_sorted'


// the extraction arguments besides the inputs, output and threads; part of the cache key.
// Not --doNotWriteUndetermined: it stops every pass writing the undetermined reads, and the
// iterations re-scan those to recruit reads, so the final undetermined reads are deleted instead.
def mkeExtractionArgs() {
    return KmerExtractionCache.normalizeArgs([
        "--smallLenCutOff ${params.mke_extraction_small_len_cut_off}",
        params.mke_extraction_extra_args ?: '',
    ].join(' '))
}


// one table of a count table across samples, <counts_dir>/<tab>.tsv
def combineCountTables(extractions, tab, counts_dir) {
    return extractions
        .map { _sid, dir, _key -> dir.resolve("${tab}.tab.txt") }
        .collectFile(name: "${tab}.tsv", keepHeader: true, skip: 1, sort: { f -> f.parent.name }, storeDir: counts_dir)
}

// every sample's contigs of a set in one fasta, <pathweaver_dir>/<set>_<out>.fasta
def combineAssemblies(assemblies, out, pathweaver_dir) {
    return assemblies
        .map { _sid, gene, dir -> tuple("${gene}_${out}.fasta".toString(), dir.resolve("${out}.fasta")) }
        .collectFile(sort: { f -> f.parent.name }, storeDir: pathweaver_dir)
}


/*
Multigene k-mer extraction: sorts each sample's reads into the sets of a k-mer table
(elucidator extractByCountingUniqKmersFromSets), then optionally assembles chosen sets with
PathWeaver. Both steps are cached in the output dir by content (lib/KmerExtractionCache.groovy):
a sample is extracted again only when the k-mer tables, its input or the extraction arguments
change, and a set is assembled again only when its extraction or the PathWeaver arguments
change. So a first run can extract only, and a later run on the same output dir with
--mke_pathweaver_gene_sets assembles what is missing.
*/
workflow MULTIGENE_KMER_EXTRACTION {
    take:
    output_dir     // the output dir, a string
    kmer_table     // the k-mer table, a Path; nonUniqueKmers_<name> beside it is used too
    gene_overrides // per-set PathWeaver settings, set -> [args, ref, hmm]; sets not in it use --mke_pathweaver_args

    main:
    // Publish dirs are handed to processes as strings: a Path val is hashed by mtime,
    // so publishing into it would invalidate -resume.
    def extraction_dir = "${output_dir}/kmer_extraction"
    def pathweaver_dir = "${output_dir}/pathweaver"
    file(extraction_dir).mkdirs()

    def non_unique = RnaseqRefFiles.nonUniqueKmerTable(kmer_table)
    def table_md5 = KmerExtractionCache.fileMd5(kmer_table)
    def non_unique_md5 = non_unique ? KmerExtractionCache.fileMd5(non_unique) : null
    def extraction_args = mkeExtractionArgs()
    // CLI params arrive as strings, so a plain truthiness test would treat "false" as on
    def write_undetermined = params.mke_extraction_write_undetermined.toString().toBoolean()
    def keep = SampleSelection.load(params.mke_samples_file)
    log.info "k-mer table ${kmer_table} (md5 ${table_md5}), non-unique k-mers: ${non_unique ? "${non_unique} (md5 ${non_unique_md5})" : 'none'}"
    log.info "extraction arguments: ${extraction_args}${write_undetermined ? '' : ' (undetermined reads not kept)'}"

    def samples_in = channel.empty()
    channel.empty().set { assemblies }

    /********************************
    * Inputs: (sample, input type, reads, md5s of what the key covers)
    ********************************/
    if( params.bams_dir ) {
        // a BAM is keyed by its index, which changes whenever the BAM does
        def ending = params.bams_file_ending.toString()
        samples_in = channel.fromPath("${params.bams_dir}/*${ending}")
            .map { bam -> tuple(bam.name.substring(0, bam.name.length() - ending.length()), bam) }
            .filter { sid, _bam -> keep == null || keep.contains(sid) }
            .map { sid, bam ->
                def bai = file("${bam}.bai")
                if( !bai.exists() ) {
                    error "no index for ${bam}: expected ${bai}, whose md5 is part of the cache key"
                }
                tuple(sid, 'bam', [bam], [KmerExtractionCache.fileMd5(bai)])
            }
    } else {
        // fastqs are hashed in a task, and only when their size or modification time differs
        // from what the sample's last extraction recorded
        fastq_pairs = channel
            .fromFilePairs("${params.input_fastq_dir}/*_{R,}{1,2}*.{fq,fastq}.gz", flat: true)
            .filter { sid, _r1, _r2 -> keep == null || keep.contains(sid) }
            .map { sid, r1, r2 -> tuple(sid, r1, r2, KmerExtractionCache.storedFastqMd5s(file("${extraction_dir}/${sid}"), [r1, r2])) }
            .branch { _sid, _r1, _r2, stored ->
                known: stored != null
                todo: true
            }
        FASTQ_MD5(fastq_pairs.todo.map { sid, r1, r2, _stored -> tuple(sid, r1, r2) })
        samples_in = fastq_pairs.known
            .map { sid, r1, r2, stored -> tuple(sid, 'fastq', [r1, r2], stored) }
            .mix(fastq_pairs.todo
                .map { sid, r1, r2, _stored -> tuple(sid, r1, r2) }
                .join(FASTQ_MD5.out.md5s, failOnMismatch: true)
                .map { sid, r1, r2, md5_1, md5_2 -> tuple(sid, 'fastq', [r1, r2], [md5_1, md5_2]) })
    }

    /********************************
    * Extraction, skipped when the published result has the same key
    ********************************/
    extraction = samples_in
        .map { sid, input_type, reads, md5s ->
            def key = KmerExtractionCache.extractionKey(table_md5, non_unique_md5, input_type, md5s, "${extraction_args} write_undetermined=${write_undetermined}".toString())
            def inputs = input_type == 'bam'
                ? [[name: "${reads[0].name}.bai".toString(), md5: md5s[0]]]
                : [0, 1].collect { i -> KmerExtractionCache.fileStamp(reads[i]) + [md5: md5s[i]] }
            def info = [key: key, sample: sid, input_type: input_type, inputs: inputs,
                        kmer_table: kmer_table.toString(), kmer_table_md5: table_md5,
                        non_unique_kmer_table: non_unique ? non_unique.toString() : null, non_unique_kmer_table_md5: non_unique_md5,
                        args: extraction_args, write_undetermined: write_undetermined]
            tuple(sid, input_type, reads, key, info)
        }
        .branch { sid, _input_type, _reads, key, _info ->
            done: KmerExtractionCache.isCached(file("${extraction_dir}/${sid}"), key)
            todo: true
        }

    extraction.done.subscribe { sid, _input_type, _reads, _key, info -> KmerExtractionCache.refreshInputs(file("${extraction_dir}/${sid}"), info) }
    extraction.done.count().subscribe { n -> if( n > 0 ) log.info "${n} samples already extracted in ${extraction_dir}, not extracted again" }

    KMER_SET_EXTRACT(extraction.todo.map { sid, input_type, reads, _key, info ->
        tuple(sid, input_type == 'bam' ? reads[0] : reads, input_type, kmer_table, non_unique ?: [],
              extraction_args, write_undetermined, KmerExtractionCache.toJson(info), extraction_dir)
    })

    // (sample, extraction dir, extraction key): new ones from the task's dir, the rest from the output dir
    extractions = KMER_SET_EXTRACT.out.sample_dir
        .map { sid, dir -> tuple(sid, dir, KmerExtractionCache.readKey(dir).key) }
        .mix(extraction.done.map { sid, _input_type, _reads, key, _info -> tuple(sid, file("${extraction_dir}/${sid}"), key) })

    // the count tables of every sample of this run, one table each
    def counts_dir = "${output_dir}/kmer_extraction_counts"
    combineCountTables(extractions, 'extractionCounts', counts_dir)
    combineCountTables(extractions, 'multihitCounts', counts_dir)
    combineCountTables(extractions, 'inversePairsCounts', counts_dir)

    /********************************
    * PathWeaver on the chosen sets
    ********************************/
    def pw_sets = params.mke_pathweaver_gene_sets.toString().tokenize(',')*.trim().findAll { s -> s }
    if( pw_sets ) {
        def override_md5s = gene_overrides.collectEntries { gene, o ->
            [(gene): [ref: o.ref ? KmerExtractionCache.fileMd5(o.ref) : null, hmm: o.hmm ? KmerExtractionCache.fileMd5(o.hmm) : null]]
        }

        // a set a sample has no reads for is skipped
        pw_candidates = extractions.flatMap { sid, dir, ext_key ->
            pw_sets.collect { gene ->
                def has_reads = ["${gene}_R1.fastq.gz", "${gene}_R2.fastq.gz"].every { name -> dir.resolve("finalExtraction/${name}").exists() }
                tuple(sid, gene, dir, ext_key, has_reads)
            }
        }
        pw_candidates
            .map { _sid, gene, _dir, _key, has_reads -> tuple(gene, has_reads) }
            .groupTuple()
            .subscribe { gene, flags ->
                def n = flags.count { f -> f }
                log.info "PathWeaver ${gene}: ${n} of ${flags.size()} samples have reads" + (n < flags.size() ? ", the others are skipped for it" : '')
                if( n == 0 ) {
                    log.warn "no sample has reads for ${gene}; check it against the set names of ${kmer_table.name}"
                }
            }

        pw_in = pw_candidates
            .filter { _sid, _gene, _dir, _key, has_reads -> has_reads }
            .map { sid, gene, dir, ext_key, _has_reads ->
                def o = gene_overrides[gene] ?: [:]
                def md5s = override_md5s[gene] ?: [:]
                def args = KmerExtractionCache.normalizeArgs(o.args ?: params.mke_pathweaver_args)
                def key = KmerExtractionCache.pathweaverKey(ext_key, gene, args, md5s.ref, md5s.hmm)
                def info = [key: key, sample: sid, gene: gene, extraction_key: ext_key, args: args,
                            ref: o.ref ? o.ref.toString() : null, ref_md5: md5s.ref,
                            hmm: o.hmm ? o.hmm.toString() : null, hmm_md5: md5s.hmm]
                tuple(sid, gene, dir, args, o.ref ?: [], o.hmm ?: [], key, info)
            }
            .branch { sid, gene, _dir, _args, _ref, _hmm, key, _info ->
                done: KmerExtractionCache.isCached(file("${pathweaver_dir}/${gene}/${sid}"), key)
                todo: true
            }

        pw_in.done.count().subscribe { n -> if( n > 0 ) log.info "${n} assemblies already in ${pathweaver_dir}, not assembled again" }

        PATHWEAVER_ASSEMBLE_KMER_SET(pw_in.todo.map { sid, gene, dir, args, ref, hmm, _key, info ->
            def singles = dir.resolve("finalExtraction/${gene}.fastq.gz")
            tuple(sid, gene,
                  dir.resolve("finalExtraction/${gene}_R1.fastq.gz"),
                  dir.resolve("finalExtraction/${gene}_R2.fastq.gz"),
                  singles.exists() ? singles : [],
                  ref, hmm, args, KmerExtractionCache.toJson(info), "${pathweaver_dir}/${gene}".toString())
        })

        assemblies = PATHWEAVER_ASSEMBLE_KMER_SET.out.assembly_dir
            .mix(pw_in.done.map { sid, gene, _dir, _args, _ref, _hmm, _key, _info -> tuple(sid, gene, file("${pathweaver_dir}/${gene}/${sid}")) })

        combineAssemblies(assemblies, 'output', pathweaver_dir)
        combineAssemblies(assemblies, 'output_aboveCutOff', pathweaver_dir)
    }

    emit:
    extractions = extractions // (sample, extraction dir, extraction key)
    assemblies = assemblies   // (sample, set, assembly dir)
}
