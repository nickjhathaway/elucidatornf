import groovy.json.JsonOutput
import groovy.json.JsonSlurper
import java.nio.file.Files
import java.nio.file.Path
import java.security.MessageDigest

/**
 * Content-keyed cache of the multigene k-mer extraction and its PathWeaver assemblies
 * (multigene_kmer_extraction.nf).
 *
 * Every cached result dir holds two sidecars, written by the task that made it:
 *   cache_key.json      the key and what went into it
 *   cache_outputs.tsv   every other file of the dir with its size, ending in a "#files<TAB>N" line
 * A dir is reused only when its key matches and every listed file is present at its listed size,
 * so a dir left half-copied by an interrupted publish is redone.
 */
class KmerExtractionCache {

  static final String KEY_FILE = 'cache_key.json'
  static final String OUTPUTS_FILE = 'cache_outputs.tsv'

  /** md5 of a file's bytes, the same as md5sum */
  static String fileMd5(Path path) {
    def md = MessageDigest.getInstance('MD5')
    path.withInputStream { stream ->
      byte[] chunk = new byte[1 << 16]
      int n
      while( (n = stream.read(chunk)) != -1 ) {
        md.update(chunk, 0, n)
      }
    }
    return md.digest().encodeHex().toString()
  }

  static String stringMd5(String text) {
    return MessageDigest.getInstance('MD5').digest(text.getBytes('UTF-8')).encodeHex().toString()
  }

  /** an argument string with its whitespace collapsed, so spacing alone doesn't change a key */
  static String normalizeArgs(def args) {
    return (args ?: '').toString().trim().tokenize().join(' ')
  }

  /** size and modification time of a file, what a stored fastq md5 is checked against */
  static Map fileStamp(Path path) {
    return [name: path.fileName.toString(), size: Files.size(path), mtime: Files.getLastModifiedTime(path).toMillis()]
  }

  /**
   * The extraction key: the k-mer table, its non-unique table (null when there is none),
   * the input's md5s (the .bai for a BAM, both fastqs otherwise) and the extraction arguments.
   */
  static String extractionKey(String tableMd5, String nonUniqueMd5, String inputType, List<String> inputMd5s, String args) {
    def parts = ["kmer_table=${tableMd5}", "non_unique=${nonUniqueMd5 ?: 'none'}", "input_type=${inputType}",
                 "inputs=${inputMd5s.join(',')}", "args=${normalizeArgs(args)}"]
    return stringMd5(parts.join('|'))
  }

  /** The assembly key: the sample's extraction key, the gene, the PathWeaver arguments and any reference/hmm file */
  static String pathweaverKey(String extractionKey, String gene, String args, String refMd5, String hmmMd5) {
    def parts = ["extraction=${extractionKey}", "gene=${gene}", "args=${normalizeArgs(args)}",
                 "ref=${refMd5 ?: 'none'}", "hmm=${hmmMd5 ?: 'none'}"]
    return stringMd5(parts.join('|'))
  }

  /** one line of JSON, what the tasks write as cache_key.json */
  static String toJson(Map info) {
    return JsonOutput.toJson(info)
  }

  /** the parsed cache_key.json of a dir, null when it is missing or unreadable */
  static Map readKey(Path dir) {
    def f = dir.resolve(KEY_FILE)
    if( !Files.isRegularFile(f) ) return null
    try {
      return new JsonSlurper().parse(f.toFile()) as Map
    } catch( Exception ignored ) {
      return null
    }
  }

  /** true when every file cache_outputs.tsv lists is present at its listed size */
  static boolean outputsComplete(Path dir) {
    def f = dir.resolve(OUTPUTS_FILE)
    if( !Files.isRegularFile(f) ) return false
    def lines = f.readLines().findAll { line -> line.trim() }
    if( !lines || !lines[-1].startsWith('#files\t') ) return false
    def entries = lines.take(lines.size() - 1)
    if( entries.size() != (lines[-1].tokenize('\t')[1] as int) ) return false
    return entries.every { line ->
      def cols = line.tokenize('\t')
      def out = dir.resolve(cols[0])
      Files.isRegularFile(out) && Files.size(out) == (cols[1] as long)
    }
  }

  /** true when the dir holds a complete result made with this key */
  static boolean isCached(Path dir, String key) {
    def info = readKey(dir)
    return info != null && info.key == key && outputsComplete(dir)
  }

  /**
   * md5s of fastqs recorded in a sample's cache_key.json, reused when every fastq still has the
   * recorded name, size and modification time; null when any must be hashed again.
   */
  static List<String> storedFastqMd5s(Path dir, List<Path> fastqs) {
    def info = readKey(dir)
    if( info == null || info.input_type != 'fastq' ) return null
    def inputs = info.inputs as List<Map>
    if( inputs == null || inputs.size() != fastqs.size() ) return null
    def md5s = []
    for( int i = 0; i < fastqs.size(); i++ ) {
      def stamp = fileStamp(fastqs[i])
      def rec = inputs[i]
      if( rec.name != stamp.name || (rec.size as long) != stamp.size || (rec.mtime as long) != stamp.mtime || !rec.md5 ) return null
      md5s << (rec.md5 as String)
    }
    return md5s
  }

  /**
   * Record the current input stamps of a reused result whose key matched (fastqs copied or touched
   * without changing), so their md5s aren't computed again on every run.
   */
  static void refreshInputs(Path dir, Map info) {
    def stored = readKey(dir)
    if( stored == null || stored.key != info.key || stored.inputs == info.inputs ) return
    def tmp = dir.resolve("${KEY_FILE}.tmp")
    tmp.text = toJson(info) + '\n'
    Files.move(tmp, dir.resolve(KEY_FILE), java.nio.file.StandardCopyOption.REPLACE_EXISTING)
  }

  /**
   * The per-gene PathWeaver overrides: a tab-separated file with a header holding the column gene
   * and any of args (replaces the default arguments when not empty), ref (fasta for --ref) and
   * hmm (HMMER3 models for --hmmModelFnp). Returns [gene: [args:, ref: Path, hmm: Path]] and the
   * problems found.
   */
  static Map loadGeneOverrides(def fnp, Closure toPath) {
    def overrides = [:]
    def errors = []
    if( fnp == null || fnp.toString().trim() == '' ) return [overrides: overrides, errors: errors]
    def f = toPath(fnp.toString()) as Path
    if( !Files.isRegularFile(f) ) return [overrides: overrides, errors: ["--mke_pathweaver_gene_overrides does not exist: ${fnp}".toString()]]
    def lines = f.readLines().findAll { line -> line.trim() && !line.startsWith('#') }
    if( !lines ) return [overrides: overrides, errors: ["--mke_pathweaver_gene_overrides is empty: ${fnp}".toString()]]
    def header = lines[0].split('\t', -1)*.trim()
    if( !header.contains('gene') ) return [overrides: overrides, errors: ["--mke_pathweaver_gene_overrides needs a gene column: ${fnp}".toString()]]
    def unknown = header.findAll { col -> !(col in ['gene', 'args', 'ref', 'hmm']) }
    if( unknown ) errors << "--mke_pathweaver_gene_overrides has unknown columns ${unknown.join(', ')} (known: gene, args, ref, hmm)".toString()
    lines.drop(1).each { line ->
      def cols = line.split('\t', -1)*.trim()
      def row = [:]
      header.eachWithIndex { col, i -> row[col] = i < cols.size() ? cols[i] : '' }
      def gene = row.gene
      if( !gene ) return
      if( overrides.containsKey(gene) ) {
        errors << "--mke_pathweaver_gene_overrides lists ${gene} more than once".toString()
        return
      }
      def entry = [args: row.args ?: null, ref: null, hmm: null]
      ['ref', 'hmm'].each { col ->
        if( row[col] ) {
          def p = toPath(row[col]) as Path
          if( !Files.isRegularFile(p) ) errors << "--mke_pathweaver_gene_overrides ${col} for ${gene} does not exist: ${row[col]}".toString()
          entry[col] = p
        }
      }
      overrides[gene] = entry
    }
    return [overrides: overrides, errors: errors]
  }

  /**
   * Reference trimming for the sets with one sequence in refs_dir/<set>.fasta (single-copy
   * genes): set -> [args: ref_args, ref: the fasta, hmm: null]. Sets with several sequences
   * there (families) or none are left out, so they keep the default arguments.
   */
  static Map refTrimSettings(List<String> sets, def refs_dir, String ref_args, Closure toPath) {
    def settings = [:]
    if( refs_dir == null ) return settings
    sets.each { set ->
      def ref = (toPath(refs_dir.toString()) as Path).resolve("${set}.fasta".toString())
      if( Files.isRegularFile(ref) && ref.readLines().count { line -> line.startsWith('>') } == 1 ) {
        settings[set] = [args: ref_args, ref: ref, hmm: null]
      }
    }
    return settings
  }
}
