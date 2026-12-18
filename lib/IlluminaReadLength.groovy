import java.nio.file.Files
import java.nio.file.Path
import java.util.zip.GZIPInputStream

/**
* Guesses the paired end read length of illumina input when --illumina_clustering_paired_end_length isn't given.
*
* A sample's read length is the shorter of its two mates' longest read in the first readsToCheck reads (the same way
* SeekDeep ampliconReadQC guesses it). Lengths within tolerance bases of each other are grouped, and a group is an
* outlier when it holds no more than outlierFrac of the samples (the largest group never is). Outlier samples are
* excluded. More than one group that isn't an outlier is a mix of read lengths, which is an error rather than trimming
* the longer reads, as a target's overlap status can differ between read lengths. The length used is the shortest
* length of the group, so 2x151 reads in a 2x150/2x151 group are analyzed as 2x150 without being trimmed.
*/
class IlluminaReadLength {
  static final int readsToCheck = 1000

/**
* The length of the longest read in the first n reads of a fastq(.gz), 0 when it has no reads
*/
  static int maxReadLength(Path fastq, int n = readsToCheck) {
    def input = Files.newInputStream(fastq)
    if( fastq.fileName.toString().endsWith(".gz") ) {
      input = new GZIPInputStream(input, 65536)
    }
    def maxLen = 0
    def reader = new BufferedReader(new InputStreamReader(input), 65536)
    try {
      String line
      long lineNum = 0
      while( lineNum < 4L * n && (line = reader.readLine()) != null ) {
        if( lineNum % 4 == 1 ) {
          maxLen = Math.max(maxLen, line.trim().length())
        }
        ++lineNum
      }
    } finally {
      reader.close()
    }
    return maxLen
  }

/**
* The read lengths of the fastq pairs that will be processed
*
* @return sample name -> [r1: longest R1 read, r2: longest R2 read, length: the shorter of the two]
*/
  static Map<String, Map> measure(Map<String, List<Path>> pairs) {
    def lengths = new TreeMap<String, Map>()
    pairs.each { sample, fastqs ->
      def r1 = maxReadLength(fastqs[0])
      def r2 = maxReadLength(fastqs[1])
      lengths[sample] = [r1: r1, r2: r2, length: Math.min(r1, r2)]
    }
    return lengths
  }

/**
* Choose the read length to analyze the samples with
*
* @param lengths from measure
* @return [length: the read length (0 when no sample has reads or the lengths are mixed), excluded: the outlier
*   samples, groups: [min, max, count, outlier, samples] of the samples with reads, warnings: messages for the run,
*   error: why the run can't go ahead, null when it can]
*/
  static Map choose(Map<String, Map> lengths, double outlierFrac, int tolerance) {
    def withReads = lengths.findAll { _sample, len -> len.length > 0 }
    def result = [length: 0, excluded: [] as List<String>, groups: [], warnings: [] as List<String>, error: null]
    if( withReads.isEmpty() ) {
      result.error = ("Couldn't guess the read length, ${lengths.size()} fastq pair${lengths.size() == 1 ? " was" : "s were"} found in --input_fastq_dir but " +
        "none have reads in both mates (the fastqs are empty), e.g. ${lengths.keySet().take(3).join(", ")}").toString()
      return result
    }
    def groups = []
    withReads.entrySet().sort { entry -> entry.value.length }.each { entry ->
      def len = entry.value.length
      if( groups && len - groups[-1].max <= tolerance ) {
        groups[-1].max = len
        groups[-1].samples << entry.key
      } else {
        groups << [min: len, max: len, samples: [entry.key]]
      }
    }
    groups.each { group -> group.count = group.samples.size() }
    def largest = groups.max { group -> group.count }
    groups.each { group -> group.outlier = !group.is(largest) && group.count <= outlierFrac * withReads.size() }
    result.groups = groups
    def kept = groups.findAll { group -> !group.outlier }
    def outliers = groups.findAll { group -> group.outlier }

    def describe = { group -> group.min == group.max ? "2x${group.min}" : "2x${group.min}-${group.max}" }
    def sampleDesc = { sample -> "${sample} (${lengths[sample].r1}/${lengths[sample].r2})" }
    if( kept.size() > 1 ) {
      result.error = ("The input has a mix of read lengths: " +
        kept.collect { group -> "${group.count} sample${group.count == 1 ? "" : "s"} ${describe(group)}" }.join(", ") +
        ". A target can have a different overlap status at each read length, so analyzing them together would throw out " +
        "data. Run each read length as its own project").toString()
      return result
    }
    result.length = kept[0].min
    if( outliers ) {
      result.excluded = outliers.collectMany { group -> group.samples }.sort()
      result.warnings << ("Excluded ${result.excluded.size()} of ${withReads.size()} samples whose read length differs " +
        "from the ${describe(kept[0])} of the rest (read lengths with no more than ${outlierFrac} of the samples " +
        "are outliers, see --illumina_read_length_outlier_frac): ${result.excluded.collect(sampleDesc).join(", ")}").toString()
    }
    def noReads = lengths.findAll { _sample, len -> len.length == 0 }.keySet()
    if( noReads ) {
      result.warnings << ("These samples have no reads in at least one mate, so they weren't used to guess the read length: ${noReads.join(", ")}").toString()
    }
    return result
  }

/**
* Write the read length of each sample (meta/readLengths.tsv), with a mix of lengths a samples keep file for each
* (meta/readLengthSamples_2x<length>.txt), and the warnings or error (readLengthWarnings.txt) when there are any
*/
  static void write(Map<String, Map> lengths, Map choice, Path outDir) {
    def metaDir = outDir.resolve("meta")
    Files.createDirectories(metaDir)
    def groupOf = [:]
    choice.groups.each { group -> group.samples.each { sample -> groupOf[sample] = group } }
    metaDir.resolve("readLengths.tsv").withWriter { writer ->
      writer.println("sample\tr1_length\tr2_length\tread_length\tlength_group\tstatus")
      lengths.each { sample, len ->
        def group = groupOf[sample]
        def groupName = group == null ? "" : (group.min == group.max ? "${group.min}" : "${group.min}-${group.max}")
        def status = len.length == 0 ? "no_reads" :
          choice.error ? "mixed" :
          choice.excluded.contains(sample) ? "excluded" : "used"
        writer.println("${sample}\t${len.r1}\t${len.r2}\t${len.length}\t${groupName}\t${status}")
      }
    }
    if( choice.error && choice.groups.size() > 1 ) {
      choice.groups.each { group ->
        metaDir.resolve("readLengthSamples_2x${group.min}.txt").text = group.samples.sort().join("\n") + "\n"
      }
    }
    def listsHint = choice.error && choice.groups.size() > 1 ?
      ", the samples of each length are in meta/readLengthSamples_2x<length>.txt to give to --amplicon_samples_keep_file" : ""
    def messages = (choice.error ? ["ERROR: ${choice.error}${listsHint}"] : []) + choice.warnings.collect { warning -> "WARNING: ${warning}" }
    if( messages ) {
      outDir.resolve("readLengthWarnings.txt").text = messages.join("\n") + "\n"
    }
  }
}
