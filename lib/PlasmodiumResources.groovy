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
* together, so giving either one by flag takes neither from the directory.
* Built by assets/plasmodium_wgs_resources/build_wgs_resources.sh; see ResourceManifest.
*/

  static final List<List<String>> GROUPS = [
    ['wgs_host1_filter_genome_fasta_fnp', 'wgs_host1_filter_contigs_fnp'],
    ['wgs_host2_filter_genome_fasta_fnp', 'wgs_host2_filter_contigs_fnp'],
    ['wgs_contam_filter_genome_fasta_fnp', 'wgs_contam_filter_contigs_fnp'],
    ['species_separation_genome_fasta_fnp', 'species_separation_contig_labels_fnp'],
    ['wgs_host_residual_filter_genome_fasta_fnp', 'wgs_host_residual_filter_contig_labels_fnp'],
    ['plasmodium_species_table'],
    ['species_screen_db_dir'],
    ['wgs_final_genome_fasta_fnp'],
  ]

  /**
  * Returns [files: param -> path string or null, errors: [...]]; `toPath` turns a string into a
  * Path (the workflow passes Nextflow's file()).
  */
  static Map resolve(Map params, Closure toPath) {
    def files = [:]
    GROUPS.flatten().each { name -> files[name] = params[name] == null ? null : params[name].toString() }
    if( !params.plasmodium_resource_dir ) return [files: files, errors: []]

    def dir = toPath(params.plasmodium_resource_dir.toString()) as Path
    def read = ResourceManifest.read(dir, GROUPS.flatten())
    def errors = read.errors as List
    def packaged = read.paths
    // the params this run will take from the tree, so an archive nobody unpacked is named as such
    def wanted = read.rows.findAll { param, _ -> files.containsKey(param) }
    errors.addAll(ResourceManifest.missing(dir, wanted))
    errors.addAll(missingFiles(dir))
    GROUPS.each { group ->
      if( group.every { name -> files[name] == null } ) group.each { name -> files[name] = packaged[name] }
    }
    return [files: files, errors: errors]
  }

  /**
  * Files listed in the tree's per-archive checksum lists (indexes included) that are missing or empty.
  * The manifest names the inputs a workflow asks for; these lists cover everything an archive carries,
  * the bwa and minimap2 indexes among them, which no param names but every mapping step needs.
  * An archive that was never unpacked has no list, so it is not reported here -- ResourceManifest.missing
  * reports that, against the params the run actually wants.
  */
  static List<String> missingFiles(Path dir) {
    def lists = dir.resolve('checksums')
    if( !Files.isDirectory(lists) ) return ["${dir} has no checksums/ directory".toString()]
    def missing = Files.list(lists).toList()
      .findAll { f -> f.fileName.toString().endsWith('.md5') }
      .collectMany { f -> f.readLines() }
      .findAll { line -> line.trim() }
      .collect { line -> line.split(/\s+/, 2)[1] }
      .findAll { name ->
        def f = dir.resolve(name)
        !Files.isRegularFile(f) || Files.size(f) == 0
      }
    def (indexes, others) = missing.split { name -> name ==~ /.*\.(bwt|sa|pac|amb|ann|mmi)/ }
    def errors = others.collect { name -> "${dir}: ${name} is missing or empty".toString() }
    if( indexes )
      errors << "${dir}: ${indexes.size()} bwa/minimap2 index files are missing or empty (${indexes[0]}, ...), build them with ${dir}/reference_setup/build_reference_indexes.py".toString()
    return errors
  }

  /**
  * The single reference a one-species workflow maps to: its own flag or the directory's manifest
  * row if either names one, else the given species' row of the packaged species table, case
  * ignored. A packaged directory covers several species and nothing in it says which one a run is
  * about, so the species has to be given rather than assumed. Returns [path: String or null,
  * errors: [...]]; null with no errors means no directory and no flag, which the caller reports
  * with the rest of what is missing.
  */
  static Map finalGenome(Map files, String species, Closure toPath) {
    if( files.wgs_final_genome_fasta_fnp != null )
      return [path: files.wgs_final_genome_fasta_fnp, errors: []]
    if( files.plasmodium_species_table == null ) return [path: null, errors: []]

    def table = toPath(files.plasmodium_species_table.toString()) as Path
    if( !Files.isRegularFile(table) )
      return [path: null, errors: ["${table} does not exist".toString()]]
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
