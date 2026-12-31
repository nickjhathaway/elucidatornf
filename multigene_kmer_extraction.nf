#!/usr/bin/env nextflow
nextflow.enable.dsl = 2


include { MULTIGENE_KMER_EXTRACTION } from './subworkflows/local/PathWeaver/multigene_kmer_extraction.nf'


workflow {

main:
    // Validate inputs
    if (params.outdir == null) {
        error "flag '--outdir' must be specified!"
    }
    // without either flag the P. falciparum sets of --genome_ref_dir
    def kmer_set_dir = params.mke_kmer_set_dir
    if (kmer_set_dir == null && params.mke_kmer_table == null && params.genome_ref_dir) {
        if (params.species && params.species.toString().trim().toLowerCase() != "pf") {
            error "--genome_ref_dir only has k-mer sets for --species pf, give --mke_kmer_set_dir or --mke_kmer_table"
        }
        def tree = ResourceManifest.read(file(params.genome_ref_dir), ['multigene_kmer_sets_dir'])
        if (tree.errors) {
            error "Problems with --genome_ref_dir:\n  - " + tree.errors.join("\n  - ")
        }
        kmer_set_dir = tree.paths.multigene_kmer_sets_dir
        if (kmer_set_dir == null) {
            error "${params.genome_ref_dir} has no k-mer sets: ${ResourceManifest.unpackHint('multigene')}, or give --mke_kmer_set_dir or --mke_kmer_table"
        }
        log.info "k-mer sets: ${kmer_set_dir}  [--genome_ref_dir]"
    }
    if ((kmer_set_dir == null) == (params.mke_kmer_table == null)) {
        error "give one of '--mke_kmer_set_dir' (elucidator findUniqKmersFromGenomeSubRegionsMultiple --dout), '--mke_kmer_table' or '--genome_ref_dir', not both"
    }
    if ((params.bams_dir == null) == (params.input_fastq_dir == null)) {
        error "give one of '--bams_dir' (with '--bams_file_ending') or '--input_fastq_dir', not both"
    }
    def input_dir = params.bams_dir ?: params.input_fastq_dir
    if (!file(input_dir).isDirectory()) {
        error "input directory does not exist: ${input_dir}"
    }
    // a k-mer set dir holds the table and refs/<set>.fasta; a bare table has refs only from --mke_kmer_refs_dir
    def kmer_table = kmer_set_dir
        ? file("${kmer_set_dir}/kmerSets.tsv.gz")
        : file(params.mke_kmer_table)
    if (!kmer_table.exists()) {
        def from_ref_dir = params.mke_kmer_set_dir == null && params.mke_kmer_table == null
        error "k-mer table does not exist: ${kmer_table}" + (from_ref_dir
            ? "\nTo add it, ${ResourceManifest.unpackHint('multigene')}, or give --mke_kmer_set_dir or --mke_kmer_table"
            : '')
    }
    def refs_dir = kmer_set_dir ? "${kmer_set_dir}/refs" : params.mke_kmer_refs_dir
    if (refs_dir != null && !file(refs_dir).isDirectory()) {
        error "refs directory does not exist: ${refs_dir}"
    }

    def pw_sets = params.mke_pathweaver_gene_sets.toString().tokenize(',')*.trim().findAll { s -> s }
    def overrides = KmerExtractionCache.loadGeneOverrides(params.mke_pathweaver_gene_overrides) { p -> file(p) }
    if (overrides.errors) {
        error "Problems with the PathWeaver gene overrides:\n  - " + overrides.errors.join("\n  - ")
    }
    def unused = overrides.overrides.keySet().findAll { gene -> !pw_sets.contains(gene) }
    if (unused) {
        log.warn "--mke_pathweaver_gene_overrides has sets not in --mke_pathweaver_gene_sets, not used: ${unused.join(', ')}"
    }
    // single-copy sets are trimmed to their reference; a row of the overrides file replaces that
    def ref_trim = params.mke_pathweaver_ref_trim.toString().toBoolean()
    def gene_settings = (ref_trim
        ? KmerExtractionCache.refTrimSettings(pw_sets, refs_dir, params.mke_pathweaver_ref_args.toString()) { p -> file(p) }
        : [:]) + overrides.overrides
    if (pw_sets) {
        log.info "PathWeaver sets: ${pw_sets.join(', ')}"
        pw_sets.each { gene ->
            def o = gene_settings[gene]
            def args = o?.args ?: params.mke_pathweaver_args
            def source = overrides.overrides.containsKey(gene) ? 'overrides file' : (o ? 'single-sequence ref' : 'default')
            log.info "  ${gene} (${source}): ${args}${o?.ref ? " --ref ${o.ref}" : ''}${o?.hmm ? " --hmmModelFnp ${o.hmm}" : ''}"
        }
    } else {
        log.info "no --mke_pathweaver_gene_sets, extraction only"
    }

    file(params.outdir).mkdirs()

    MULTIGENE_KMER_EXTRACTION(params.outdir.toString(), kmer_table, gene_settings)
}
