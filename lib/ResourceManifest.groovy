import java.nio.file.Files
import java.nio.file.Path

class ResourceManifest {
/**
* The packaged reference tree's master manifest: param<TAB>path<TAB>archive, one row per reference
* input of any workflow, paths relative to the tree's root.
*
* The tree is one namespace that several downloads populate -- the parasite genomes, the shared host
* and contaminant filters, the WGS resources, the RNA-seq resources and the unmasked host genomes are
* separate archives that all unpack into the same root. So a path is resolved against the root no
* matter which resource names it, and a file the run needs but nobody downloaded is reported with the
* archive that carries it rather than as a bare missing path.
*
* Every param is listed here rather than each workflow looking for a file of an expected name, so the
* files keep the descriptive names they were built with (allPfPvPmPocPowPk_maxcrossmasked-T2T-CHM13v2.0
* .fasta, not host1_genome.fasta) and swapping one for another is a manifest edit. A param this class
* does not know is an error: it is a typo, not another resource's row, because this list is the union
* across all of them.
*/

  static final String MANIFEST = 'manifest.tsv'
  static final String SETUP = 'setup_reference_tree.sh'

  /**
  * param -> the archive whose contents it lives in, for the "you have not downloaded X" message. The
  * manifest's own third column is preferred where it has one; this is the fallback, and the list of
  * params that are known at all -- a param not here is a typo rather than another resource's row.
  */
  static final Map<String, String> PARAMS = [
    // the parasite genomes and annotations: the core download, which every workflow needs.
    // The HMMs and the two k-mer collections were in core until 2026-12-28 and are now archives
    // of their own, so an amplicon or PathWeaver run downloads 620 MB instead of 960
    plasmodium_genomes_table              : 'core',
    plasmodium_species_table              : 'wgs',
    multigene_kmer_sets_dir               : 'multigene',
    pf_drug_resistant_positions_fnp       : 'core',
    rnaseq_joint_quant_gene_sets_fnp      : 'core',
    hmm_vars                              : 'multigene',
    hmm_vars_intron1                      : 'multigene',
    hmm_vars_protein                      : 'multigene',
    hmm_vars_subdomains                   : 'multigene',
    hmm_vars_subdomains_protein           : 'multigene',
    hmm_rifins                            : 'multigene',
    hmm_stevors                           : 'multigene',
    hmm_surfins                           : 'multigene',
    rnaseq_kmer_filter_table_fnp          : 'rnaseq_kmers',
    rnaseq_kmer_sort_table_fnp            : 'rnaseq_kmers',

    // the host and reagent-contaminant filters, shared by the WGS and RNA-seq workflows
    wgs_host1_filter_genome_fasta_fnp     : 'host_filter',
    wgs_host1_filter_contigs_fnp          : 'host_filter',
    wgs_host2_filter_genome_fasta_fnp     : 'host_filter',
    wgs_host2_filter_contigs_fnp          : 'host_filter',
    wgs_contam_filter_genome_fasta_fnp    : 'host_filter',
    wgs_contam_filter_contigs_fnp         : 'host_filter',
    rnaseq_host1_filter_genome_fasta_fnp  : 'host_filter',
    rnaseq_host1_filter_contigs_fnp       : 'host_filter',
    rnaseq_contam_filter_genome_fasta_fnp : 'host_filter',
    rnaseq_contam_filter_contigs_fnp      : 'host_filter',
    host_gap_regions_fnp                  : 'host_filter',

    // WGS-only resources
    species_screen_db_dir                 : 'wgs',
    species_separation_genome_fasta_fnp   : 'wgs',
    species_separation_contig_labels_fnp  : 'wgs',
    pf_vqsr_resources_dir                 : 'wgs',

    // its own archive since 2026-12-28: it is shipped rather than built, because
    // make_host_residual_genome.sh needs the unmasked host genome from the human archive
    wgs_host_residual_filter_genome_fasta_fnp : 'host_residual_filter',
    wgs_host_residual_filter_contig_labels_fnp: 'host_residual_filter',

    // RNA-seq-only resources
    rnaseq_host2_filter_genome_fasta_fnp  : 'rnaseq',
    rnaseq_host2_filter_contigs_fnp       : 'rnaseq',
    rnaseq_salmon_index                   : 'rnaseq',
    rnaseq_salmon_gentrome_fnp            : 'rnaseq',
    rnaseq_salmon_decoys_fnp              : 'rnaseq',
    single_cell_seurat_r_object_fnp       : 'rnaseq',
    rnaseq_pf_genome_fnp                  : 'core',
    rnaseq_pf_transcripts_fnp             : 'rnaseq',

    // the unmasked host genomes: their own archive, because they are the largest part of the tree
    host_unmasked_grch38_fasta_fnp        : 'human',
    host_unmasked_t2t_fasta_fnp           : 'human',
  ]

  /**
  * Read the root's master manifest. Returns [paths: param -> absolute path string, rows: param ->
  * relative path, errors: [...]]. Only the params in `want` are returned, so each workflow asks for
  * its own; rows for other resources are still validated, since a typo anywhere is worth reporting.
  */
  static Map read(Path root, Collection<String> want) {
    if( !Files.isDirectory(root) )
      return [paths: [:], rows: [:], archives: [:], errors: ["the reference directory does not exist: ${root}".toString()]]
    def manifest = root.resolve(MANIFEST)
    if( !Files.isRegularFile(manifest) )
      return [paths: [:], rows: [:], archives: [:], errors: ["${root} has no ${MANIFEST}: unpack the archives of the reference tree there and run ${SETUP}, which writes it".toString()]]

    def rows = [:]
    def archives = [:]
    def errors = []
    manifest.readLines().each { line ->
      if( !line.trim() || line.startsWith('#') || line.startsWith('param\t') ) return
      def cols = line.split('\t')
      if( cols.size() < 2 ) {
        errors << "${manifest}: expected param<TAB>path<TAB>archive, got '${line}'".toString()
        return
      }
      def param = cols[0].trim()
      if( !PARAMS.containsKey(param) ) errors << "${manifest}: unknown param ${param}".toString()
      else {
        rows[param] = cols[1].trim()
        if( cols.size() > 2 && cols[2].trim() ) archives[param] = cols[2].trim()
      }
    }

    def paths = [:]
    want.each { param -> if( rows.containsKey(param) ) paths[param] = root.resolve(rows[param]).toString() }
    return [paths: paths, rows: rows, archives: archives, errors: errors]
  }

  /** The archive a param's file is in: the tree's own manifest when it has the row, else the list above */
  static String archiveOf(String param, Map archives = [:]) {
    return archives[param] ?: PARAMS[param]
  }

  /** What to do about files of an archive that are not in the tree */
  static String unpackHint(String archive) {
    return "unpack the ${archive} archive of the reference tree there and run its ${SETUP} again".toString()
  }

  /** A file with something in it, or a directory */
  static boolean present(Path f) {
    return Files.isDirectory(f) || (Files.isRegularFile(f) && Files.size(f) > 0)
  }
}
