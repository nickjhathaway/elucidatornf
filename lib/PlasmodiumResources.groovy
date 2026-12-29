import java.nio.file.Files
import java.nio.file.Path

class PlasmodiumResources {
/**
* Reference files of the Plasmodium species workflows, from one packaged directory
* (--plasmodium_resource_dir) and/or their individual flags.
*
* --plasmodium_resource_dir is the root of the reference tree: one directory that several archives
* populate, whose master manifest.tsv (param<TAB>path<TAB>archive, paths relative to the root) says
* which file each param gets. An individual flag overrides it. A genome and its contig list go
* together, so giving one by flag means giving both.
*
* A workflow names the params its run needs, and only those are looked at: an archive another
* workflow uses need not be there, nor a file that a flag replaces or whose filter is off.
* Built by assets/plasmodium_wgs_resources/build_wgs_resources.sh; see ResourceManifest.
*/

  // a genome with its contig list
  static final List<List<String>> PAIRS = [
    ['wgs_host1_filter_genome_fasta_fnp', 'wgs_host1_filter_contigs_fnp'],
    ['wgs_host2_filter_genome_fasta_fnp', 'wgs_host2_filter_contigs_fnp'],
    ['wgs_contam_filter_genome_fasta_fnp', 'wgs_contam_filter_contigs_fnp'],
    ['species_separation_genome_fasta_fnp', 'species_separation_contig_labels_fnp'],
    ['wgs_host_residual_filter_genome_fasta_fnp', 'wgs_host_residual_filter_contig_labels_fnp'],
  ]

  // the genomes reads are mapped to with bwa; the ones here with true are mapped to with minimap2 too
  static final Map<String, Boolean> INDEXED = [
    wgs_host1_filter_genome_fasta_fnp        : true,
    wgs_host2_filter_genome_fasta_fnp        : true,
    wgs_contam_filter_genome_fasta_fnp       : true,
    wgs_host_residual_filter_genome_fasta_fnp: false,
    species_separation_genome_fasta_fnp      : false,
    wgs_final_genome_fasta_fnp               : false,
  ]
  static final List<String> BWA_EXTS = ['amb', 'ann', 'bwt', 'pac', 'sa']

  // the filters a run can do without: the start of their params -> how to go without them
  static final Map<String, String> OPTIONAL = [
    wgs_host2_filter        : '--wgs_host2_filter false',
    wgs_contam_filter       : '--wgs_contam_filter false',
    wgs_host_residual_filter: '--wgs_host_residual_filter false',
  ]

  static final List<String> SCREEN_DB_FILES = ['uniqueKmers.tsv.gz', 'breadthKmers_core.tsv.gz', 'matrix.tsv', 'genomeSizes.tsv']

  /**
  * Resolve and check the reference files in `wanted`, the params this run needs. Returns
  * [files: param -> path string or null, errors: [...]]; `toPath` turns a string into a Path (the
  * workflow passes Nextflow's file()).
  */
  static Map resolve(Map params, List<String> wanted, Closure toPath) {
    def files = [:]
    def errors = []
    def dir = params.plasmodium_resource_dir ? toPath(params.plasmodium_resource_dir.toString()) as Path : null
    def tree = dir == null ? [rows: [:], archives: [:], errors: []] : ResourceManifest.read(dir, wanted)
    errors.addAll(tree.errors)
    // without its manifest nothing in the directory can be found, and saying so for every file adds nothing
    def unreadable = dir != null && !tree.rows

    def notInTree = [:].withDefault { [] }
    def notGiven = []
    groups(wanted).each { group ->
      def given = group.findAll { param -> params[param] != null }
      if( given && given.size() < group.size() ) {
        errors << ("--${given[0]} was given without --${(group - given)[0]}: a genome and its contig list go together, " +
          "so give both, or neither to use those of --plasmodium_resource_dir").toString()
        return
      }
      group.each { param ->
        if( given ) {
          files[param] = params[param].toString()
          def f = toPath(files[param]) as Path
          if( !ResourceManifest.present(f) ) errors << "--${param} does not exist or is empty: ${files[param]}".toString()
          else errors.addAll(contentProblems(param, f, dir))
        }
        else if( dir == null ) notGiven << param
        else if( tree.rows[param] == null ) notInTree[ResourceManifest.archiveOf(param, tree.archives as Map)] << param
        else {
          def f = dir.resolve(tree.rows[param] as String)
          files[param] = f.toString()
          if( !ResourceManifest.present(f) ) notInTree[ResourceManifest.archiveOf(param, tree.archives as Map)] << param
          else errors.addAll(contentProblems(param, f, dir))
        }
      }
    }

    if( !unreadable ) notInTree.each { archive, names ->
      // the shipped tree has no second host genome, so there is no archive to unpack for it
      def host2 = names.findAll { name -> name.startsWith('wgs_host2_filter') && tree.rows[name] == null }
      if( host2 ) errors << "${dir} has no second host genome, give one with ${flags(host2)}${goWithout(host2)}".toString()
      def rest = names - host2
      if( rest ) {
        def what = rest.collect { name -> tree.rows[name] ? "${name} (${tree.rows[name]})" : name }.join(', ')
        errors << "not in ${dir}: ${what}. To add them, ${ResourceManifest.unpackHint(archive)}, or give ${flags(rest)}${goWithout(rest)}".toString()
      }
    }
    if( notGiven )
      errors << "no ${flags(notGiven)} given: set --plasmodium_resource_dir to the reference tree, which has all of them, or give each one${goWithout(notGiven)}".toString()
    return [files: files, errors: errors]
  }

  /** `wanted` with each genome and its contig list together */
  private static List<List<String>> groups(List<String> wanted) {
    return wanted.collect { param -> PAIRS.find { pair -> pair.contains(param) } ?: [param] }.unique()
  }

  private static String flags(List<String> names) {
    return names.collect { name -> "--${name}" }.join(', ')
  }

  /** The way out for params that are all of filters that can be turned off, else nothing */
  private static String goWithout(List<String> names) {
    def off = names.collect { name -> OPTIONAL.find { filter, _flag -> name.startsWith(filter) }?.value }.unique()
    return off.any { flag -> flag == null } ? '' : ", or pass ${off.join(' ')}"
  }

  /** What a file that is there still lacks: a genome its indexes, the k-mer database any of its files */
  private static List<String> contentProblems(String param, Path f, Path dir) {
    if( INDEXED.containsKey(param) ) return indexProblems(f, INDEXED[param], dir, "--${param}")
    if( param == 'species_screen_db_dir' ) {
      def gone = SCREEN_DB_FILES.findAll { name -> !ResourceManifest.present(f.resolve(name)) }
      if( gone ) return ["--species_screen_db_dir ${f} has no ${gone.join(', ')}${inTree(f, dir) ? ': ' + ResourceManifest.unpackHint('wgs') : ''}".toString()]
    }
    return []
  }

  private static boolean inTree(Path f, Path dir) {
    return dir != null && f.toAbsolutePath().normalize().startsWith(dir.toAbsolutePath().normalize())
  }

  /** The bwa index next to a genome, and its minimap2 one when `minimap2` */
  static List<String> indexProblems(Path fasta, boolean minimap2, Path dir, String label) {
    def problems = []
    def howTo = { String command -> inTree(fasta, dir) ? "build it with ${dir}/${ResourceManifest.SETUP}" : "make it with: ${command}" }
    def gone = BWA_EXTS.findAll { ext -> !ResourceManifest.present(fasta.resolveSibling("${fasta.fileName}.${ext}")) }
    if( gone )
      problems << "${label} has no complete bwa index, missing ${gone.collect { ext -> "${fasta}.${ext}" }.join(', ')}; ${howTo("bwa index ${fasta}")}".toString()
    if( minimap2 ) {
      def mmi = RnaseqRefFiles.mmiPath(fasta)
      if( mmi == fasta )
        problems << "${label} has to end in .fa, .fasta or .fna (or those with .gz), which its minimap2 index is named from: ${fasta}".toString()
      else if( !ResourceManifest.present(mmi) )
        problems << "${label} has no minimap2 index, missing ${mmi}; ${howTo("minimap2 -d ${mmi} ${fasta}")}".toString()
    }
    return problems
  }

  /**
  * The references of a species table that reads will be mapped to (species -> path, from speciesRefs) exist and have
  * their bwa index. The packaged table names the genomes of the core archive.
  */
  static List<String> speciesRefProblems(Map<String, String> refs, String table, Map params, Closure toPath) {
    def dir = params.plasmodium_resource_dir ? toPath(params.plasmodium_resource_dir.toString()) as Path : null
    def paths = refs.collectEntries { species, fasta -> [(species): (toPath(fasta) as Path).normalize()] }
    def (there, gone) = paths.keySet().toList().split { species -> ResourceManifest.present(paths[species] as Path) }
    def problems = there.collectMany { species -> indexProblems(paths[species] as Path, false, dir, "the ${species} reference of ${table}") }
    if( gone ) {
      def fix = gone.every { species -> inTree(paths[species] as Path, dir) } ? ". To add them, ${ResourceManifest.unpackHint('core')}" : ''
      problems << "references of ${table} that do not exist or are empty: ${gone.collect { species -> "${species} ${paths[species]}" }.join(', ')}${fix}".toString()
    }
    return problems
  }

  /**
  * The single reference a one-species workflow maps to: its own flag or the directory's manifest
  * row if either names one, else the given species' row of the packaged species table, case
  * ignored. A packaged directory covers several species and nothing in it says which one a run is
  * about, so the species has to be given rather than assumed. Returns [path: String or null,
  * errors: [...]]; null with no errors means there is no table to look in, which resolve reports.
  */
  static Map finalGenome(Map files, String species, Closure toPath) {
    if( files.wgs_final_genome_fasta_fnp != null )
      return [path: files.wgs_final_genome_fasta_fnp, errors: []]
    if( files.plasmodium_species_table == null ) return [path: null, errors: []]

    def table = toPath(files.plasmodium_species_table.toString()) as Path
    if( !ResourceManifest.present(table) ) return [path: null, errors: []]   // already reported by resolve
    def refs = speciesRefs(table)
    if( !species )
      return [path: null, errors: ["--species has to say which of ${table}'s references to map to, one of ${refs.keySet().join(', ')}, or give --wgs_final_genome_fasta_fnp".toString()]]
    if( refs[species] == null )
      return [path: null, errors: ["${table} has no row for the species '${species}', only ${refs.keySet().join(', ')}; give --wgs_final_genome_fasta_fnp instead".toString()]]
    return [path: refs[species], errors: []]
  }

  /**
  * species -> final reference fasta path; a relative path is relative to the table's own directory.
  * The map ignores case, so a table that says Pf answers to pf: --species, a species call and the
  * table are written by different hands and all of them mean the same species.
  */
  static Map<String, String> speciesRefs(Path table) {
    def rows = table.readLines().findAll { line -> line.trim() }.collect { line -> line.split('\t').toList() }
    def header = rows ? rows[0]*.trim() : []
    def speciesCol = header.indexOf('species')
    def fastaCol = header.indexOf('final_genome_fasta')
    if( speciesCol < 0 || fastaCol < 0 )
      throw new IllegalArgumentException("--plasmodium_species_table needs the columns species and final_genome_fasta: ${table}")
    def refs = new TreeMap<String, String>(String.CASE_INSENSITIVE_ORDER)
    rows.drop(1).each { row ->
      if( row.size() <= Math.max(speciesCol, fastaCol) )
        throw new IllegalArgumentException("${table}: too few columns in '${row.join('\t')}'")
      def species = row[speciesCol].trim()
      if( refs.containsKey(species) )
        throw new IllegalArgumentException("${table} has more than one row for ${species} (case is ignored)")
      def fasta = row[fastaCol].trim()
      def isFullPath = fasta.startsWith('/') || fasta.contains('://')
      refs[species] = isFullPath ? fasta : table.toAbsolutePath().resolveSibling(fasta).toString()
    }
    return refs
  }
}
