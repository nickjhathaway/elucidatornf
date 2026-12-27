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

  /** param -> the archive whose contents it lives in, for the "you have not downloaded X" message */
  static final Map<String, String> PARAMS = [
    // the parasite genomes, annotations, HMMs and k-mer sets: the core download
    plasmodium_genomes_table              : 'core',
    plasmodium_species_table              : 'core',
    multigene_kmer_sets_dir               : 'core',
    pf_drug_resistant_positions_fnp       : 'core',
    rnaseq_joint_quant_gene_sets_fnp      : 'core',
    hmm_vars                              : 'core',
    hmm_vars_intron1                      : 'core',
    hmm_vars_protein                      : 'core',
    hmm_vars_subdomains                   : 'core',
    hmm_vars_subdomains_protein           : 'core',
    hmm_rifins                            : 'core',
    hmm_stevors                           : 'core',
    hmm_surfins                           : 'core',
    rnaseq_kmer_filter_table_fnp          : 'core',
    rnaseq_kmer_sort_table_fnp            : 'core',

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

    // built after download by make_host_residual_genome.sh, so it is in no archive
    wgs_host_residual_filter_genome_fasta_fnp : 'built locally',
    wgs_host_residual_filter_contig_labels_fnp: 'built locally',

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
    def manifest = root.resolve(MANIFEST)
    if( !Files.isRegularFile(manifest) )
      return [paths: [:], rows: [:], errors: ["${root} has no ${MANIFEST}".toString()]]

    def rows = [:]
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
      else rows[param] = cols[1].trim()
    }

    def paths = [:]
    want.each { param -> if( rows.containsKey(param) ) paths[param] = root.resolve(rows[param]).toString() }
    return [paths: paths, rows: rows, errors: errors]
  }

  /**
  * The params a run needs whose files are not in the tree, worded with the archive that carries them,
  * so "no such file" becomes "that is in the host_filter archive, which is not unpacked here".
  * Takes the relative rows read above, not resolved paths, so the root's own filesystem does the
  * resolving (a Nextflow path need not be on the default one).
  */
  static List<String> missing(Path root, Map<String, String> rows) {
    def byArchive = [:].withDefault { [] }
    rows.each { param, relative ->
      if( relative == null ) return
      def f = root.resolve(relative)
      def there = Files.isDirectory(f) || (Files.isRegularFile(f) && Files.size(f) > 0)
      if( !there ) byArchive[PARAMS[param] ?: 'unknown'] << param
    }
    return byArchive.collect { archive, params ->
      archive == 'built locally'
        ? "${params.join(', ')}: not built yet in ${root}; build it with make_host_residual_genome.sh".toString()
        : "${params.join(', ')}: not in ${root}; unpack the ${archive} archive of the reference tree there".toString()
    }
  }
}
