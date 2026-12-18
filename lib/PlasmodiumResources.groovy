import java.nio.file.Files
import java.nio.file.Path

class PlasmodiumResources {
/**
* Reference files of the Plasmodium species workflows, from one packaged directory
* (--plasmodium_resource_dir) and/or their individual flags.
*
* The directory's manifest.tsv (param<TAB>path, paths relative to the directory) says which file
* each param gets. An individual flag overrides it. A genome and its contig list go together, so
* giving either one by flag takes neither from the directory.
* Built by assets/plasmodium_wgs_resources/build_resource_dir.sh.
*/

  static final List<List<String>> GROUPS = [
    ['wgs_host1_filter_genome_fasta_fnp', 'wgs_host1_filter_contigs_fnp'],
    ['wgs_host2_filter_genome_fasta_fnp', 'wgs_host2_filter_contigs_fnp'],
    ['wgs_contam_filter_genome_fasta_fnp', 'wgs_contam_filter_contigs_fnp'],
    ['species_separation_genome_fasta_fnp', 'species_separation_contig_labels_fnp'],
    ['plasmodium_species_table'],
    ['species_screen_db_dir'],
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
    def manifest = dir.resolve('manifest.tsv')
    if( !Files.isRegularFile(manifest) )
      return [files: files, errors: ["${dir} has no manifest.tsv".toString()]]

    def packaged = [:]
    def errors = []
    manifest.readLines().each { line ->
      if( !line.trim() || line.startsWith('#') || line.startsWith('param\t') ) return
      def cols = line.split('\t')
      if( cols.size() != 2 ) errors << "${manifest}: expected param<TAB>path, got '${line}'".toString()
      else if( !files.containsKey(cols[0]) ) errors << "${manifest}: unknown param ${cols[0]}".toString()
      else packaged[cols[0]] = dir.resolve(cols[1].trim()).toString()
    }
    errors.addAll(missingFiles(dir))
    GROUPS.each { group ->
      if( group.every { name -> files[name] == null } ) group.each { name -> files[name] = packaged[name] }
    }
    return [files: files, errors: errors]
  }

  /** Files listed in the directory's md5sum.txt (indexes included) that are missing or empty. */
  static List<String> missingFiles(Path dir) {
    def sums = dir.resolve('md5sum.txt')
    if( !Files.isRegularFile(sums) ) return ["${dir} has no md5sum.txt".toString()]
    def missing = sums.readLines()
      .findAll { line -> line.trim() }
      .collect { line -> line.split(/\s+/, 2)[1] }
      .findAll { name ->
        def f = dir.resolve(name)
        !Files.isRegularFile(f) || Files.size(f) == 0
      }
    def (indexes, others) = missing.split { name -> name ==~ /.*\.(bwt|sa|pac|amb|ann|mmi)/ }
    def errors = others.collect { name -> "${dir}: ${name} is missing or empty".toString() }
    if( indexes )
      errors << "${dir}: ${indexes.size()} bwa/minimap2 index files are missing or empty (${indexes[0]}, ...), build them with ${dir}/setup_resource_dir.sh".toString()
    return errors
  }

  /** species -> final reference fasta path; a relative path is relative to the table's own directory. */
  static Map<String, String> speciesRefs(Path table) {
    def rows = table.readLines().findAll { line -> line.trim() }.collect { line -> line.split('\t').toList() }
    def header = rows ? rows[0]*.trim() : []
    def speciesCol = header.indexOf('species')
    def fastaCol = header.indexOf('final_genome_fasta')
    if( speciesCol < 0 || fastaCol < 0 )
      throw new IllegalArgumentException("--plasmodium_species_table needs the columns species and final_genome_fasta: ${table}")
    def refs = [:]
    rows.drop(1).each { row ->
      if( row.size() <= Math.max(speciesCol, fastaCol) )
        throw new IllegalArgumentException("${table}: too few columns in '${row.join('\t')}'")
      def fasta = row[fastaCol].trim()
      def isFullPath = fasta.startsWith('/') || fasta.contains('://')
      refs[row[speciesCol].trim()] = isFullPath ? fasta : table.toAbsolutePath().resolveSibling(fasta).toString()
    }
    return refs
  }
}
