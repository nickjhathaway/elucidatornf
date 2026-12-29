import java.nio.file.Files
import java.nio.file.Path
import java.util.zip.GZIPInputStream

class MipRunCheck {
/**
* Whether any read pairs of a MIPWrangler run passed, from its sampleStats and targetStats tables.
*
* MIPWrangler finishes normally when nothing passes, so an arms file for another panel, or one with its arms the wrong
* way round, would otherwise look like a successful run with empty results.
*/

  // targetStats column -> what it means. A pair assigned to a mip that doesn't pass is in one of these
  static final Map<String, String> FAILURES = [
    failedLigationArm  : "the ligation arm wasn't found in R2",
    badStitch          : "R1 and R2 didn't stitch as the mip allows",
    armDimer           : 'arm dimer',
    mismatchedArmDimer : 'arm dimer of two mips',
    failedMinLen       : 'capture too short',
    failedQuality      : 'low quality',
    containsNs         : 'contains Ns',
  ]

  static final String UNMATCHED = 'no extension arm of the arms file was found in R1'

  /** Returns [samples, empty: samples with no passing pairs, total: read pairs, passed, reasons: [[text, pairs], ...] most first] */
  static Map summarize(Path sampleStats, Path targetStats) {
    def samples = readTable(sampleStats)
    def reasons = [[UNMATCHED, samples.sum(0L) { row -> count(row, 'unmatched') }]]
    def targets = readTable(targetStats)
    FAILURES.each { col, text -> reasons << [text, targets.sum(0L) { row -> count(row, col) }] }
    return [
      samples: samples.collect { row -> row.sample },
      empty  : samples.findAll { row -> count(row, 'passedQC') == 0 }.collect { row -> row.sample },
      total  : samples.sum(0L) { row -> count(row, 'totalPairs') },
      passed : samples.sum(0L) { row -> count(row, 'passedQC') },
      reasons: reasons.findAll { r -> r[1] > 0 }.sort { a, b -> b[1] <=> a[1] },
    ]
  }

  /** The error for a run in which no pair of any sample passed, null when some did. */
  static String problem(Map summary, String resultsDir) {
    if( summary.passed > 0 ) return null
    def lines = ["MIPWrangler: none of the ${summary.total} read pairs of ${summary.samples.size()} sample(s) passed, so the results are empty."]
    if( summary.reasons ) {
      lines << 'Why pairs were dropped:'
      summary.reasons.each { r -> lines << "  - ${r[0]}: ${r[1]}" }
      def top = summary.reasons[0][0]
      if( top == FAILURES.failedLigationArm )
        lines << 'Check the ligation_arm column of --mipwrangler_mip_arms_fnp: it has to be written as it reads in R2, after the UMI, not as its reverse complement. Check ligation_barcode_length too.'
      else if( top == UNMATCHED )
        lines << 'Check that --mipwrangler_mip_arms_fnp is for the panel these samples were sequenced with, and its extension_barcode_length.'
    }
    lines << "The counts for each sample and mip are in sampleStats.tsv.gz and targetStats.tsv.gz of ${resultsDir}"
    return lines.join('\n')
  }

  /** The warning for the samples with no passing pairs, null when every sample has some. */
  static String warning(Map summary) {
    if( !summary.empty ) return null
    def shown = summary.empty.take(10).join(', ') + (summary.empty.size() > 10 ? ', ...' : '')
    return "MIPWrangler: ${summary.empty.size()} of ${summary.samples.size()} samples have no passing read pairs: ${shown}".toString()
  }

  private static long count(Map row, String col) {
    if( !row.containsKey(col) ) throw new IllegalArgumentException("MIPWrangler's stats have no ${col} column, columns are: ${row.keySet().join(', ')}")
    return row[col] ? row[col] as long : 0L
  }

  private static List<Map> readTable(Path fnp) {
    def lines = new GZIPInputStream(Files.newInputStream(fnp)).withReader { r -> r.readLines() }.findAll { l -> l }
    if( !lines ) return []
    def header = lines[0].split('\t', -1) as List
    return lines.drop(1).collect { l -> [header, l.split('\t', -1) as List].transpose().collectEntries() }
  }
}
