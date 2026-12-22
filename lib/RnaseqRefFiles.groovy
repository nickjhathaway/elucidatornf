import java.nio.file.Files
import java.nio.file.Path
import java.util.zip.GZIPInputStream

class RnaseqRefFiles {
/**
* Reference inputs of rnaseq_process_pf.nf, resolved from --rnaseq_ref_files_dir and/or
* their individual flags, then sanity checked before anything runs.
*
* Each input comes from its own flag when that is set, otherwise from the expected name
* under --rnaseq_ref_files_dir, so one file can be swapped without changing the directory.
*/

  // param name -> expected name under --rnaseq_ref_files_dir
  static final Map<String, String> EXPECTED = [
    rnaseq_host1_filter_genome_fasta_fnp : 'host1_genome.fasta',
    rnaseq_host1_filter_contigs_fnp      : 'host1_remove_contigs.txt',
    rnaseq_host2_filter_genome_fasta_fnp : 'host2_genome.fasta',
    rnaseq_host2_filter_contigs_fnp      : 'host2_remove_contigs.txt',
    rnaseq_salmon_index                  : 'salmon_index',
    single_cell_seurat_r_object_fnp      : 'single_cell_seurat.rds',
    rnaseq_kmer_filter_table_fnp         : 'kmer_filter_table.tsv.gz',
    rnaseq_kmer_sort_table_fnp           : 'kmer_sort_table.tsv.gz',
  ]

  static final List<String> BWA_INDEX_EXTENSIONS = ['amb', 'ann', 'bwt', 'pac', 'sa']

  // what the salmon index is rebuilt from when the salmon here cannot read the one that was given:
  // param -> expected name under --rnaseq_ref_files_dir. Optional, like the joint quant inputs.
  static final Map<String, String> SALMON_BUILD_EXPECTED = [
    rnaseq_salmon_gentrome_fnp : 'salmon_build/gentrome_dual.fa.gz',
    rnaseq_salmon_decoys_fnp   : 'salmon_build/decoys_dual.txt',
  ]

  // joint quant inputs: param -> expected name under --rnaseq_ref_files_dir (plain or .gz).
  // Only needed when the joint quant runs; pf_transcripts falls back to the host2 FASTA.
  static final Map<String, String> JOINT_QUANT_EXPECTED = [
    rnaseq_pf_genome_fnp      : 'pf_genome.fasta',
    rnaseq_pf_transcripts_fnp : 'pf_transcripts.fasta',
  ]

  // contaminant filter inputs: param -> expected name under --rnaseq_ref_files_dir. Only needed when that
  // filter runs. The WGS resource package's contam_filter/ holds a genome that serves here unchanged, so
  // these flags are usually pointed straight at it rather than the file being copied into the RNA-seq package.
  static final Map<String, String> CONTAM_EXPECTED = [
    rnaseq_contam_filter_genome_fasta_fnp : 'contam_filter_genome.fasta',
    rnaseq_contam_filter_contigs_fnp      : 'contam_filter_contigs.txt',
  ]

  /**
  * param -> path from the directory's manifest.tsv (param<TAB>path, relative to the directory), the way the WGS
  * resource package does it: the files keep whatever descriptive names they were built with and the manifest says
  * which is which, instead of each having to be renamed to a fixed name like host1_genome.fasta. A directory
  * without a manifest falls back to the expected names above, so packages built before this still resolve.
  * Returns [paths: param -> relative path, errors: [...]].
  */
  static Map readManifest(Path refDir) {
    if( refDir == null || !Files.isDirectory(refDir) ) return [paths: [:], errors: []]
    def manifest = refDir.resolve('manifest.tsv')
    if( !Files.isRegularFile(manifest) ) return [paths: [:], errors: []]
    def known = (EXPECTED.keySet() + SALMON_BUILD_EXPECTED.keySet() + JOINT_QUANT_EXPECTED.keySet() +
                 CONTAM_EXPECTED.keySet()) as Set
    def paths = [:]
    def errors = []
    manifest.readLines().each { line ->
      if( !line.trim() || line.startsWith('#') || line.startsWith('param\t') ) return
      def cols = line.split('\t')
      if( cols.size() != 2 ) errors << "${manifest}: expected param<TAB>path, got '${line}'".toString()
      else if( !known.contains(cols[0]) ) errors << "${manifest}: unknown param ${cols[0]}".toString()
      else paths[cols[0]] = cols[1].trim()
    }
    return [paths: paths, errors: errors]
  }

  /**
  * elucidator extractByCountingUniqKmersFromSets uses nonUniqueKmers_<table name> from the
  * table's directory when it exists; returns that file, or null when there is none.
  */
  static Path nonUniqueKmerTable(Path kmerTable) {
    if( kmerTable == null ) return null
    def candidate = kmerTable.resolveSibling("nonUniqueKmers_${kmerTable.fileName}")
    return Files.isRegularFile(candidate) ? candidate : null
  }

  /**
  * Resolve every reference input. Returns [files: param -> Path, sources: param -> description,
  * errors: [...]]; `toPath` turns a string into a Path (the workflow passes Nextflow's file()).
  */
  static Map resolve(Map params, Closure toPath) {
    def files = [:]
    def sources = [:]
    def errors = []
    def refDir = params.rnaseq_ref_files_dir ? toPath(params.rnaseq_ref_files_dir.toString()) : null
    if( refDir != null && !Files.isDirectory(refDir) )
      errors << "--rnaseq_ref_files_dir is not a directory: ${refDir}"
    def manifest = readManifest(refDir as Path)
    errors.addAll(manifest.errors)

    EXPECTED.each { param, expectedName ->
      def flagValue = params[param]
      if( flagValue ) {
        files[param] = toPath(flagValue.toString())
        sources[param] = "--${param}"
      }
      else if( refDir != null ) {
        def named = manifest.paths[param] ?: expectedName
        files[param] = refDir.resolve(named)
        sources[param] = "--rnaseq_ref_files_dir (${named})"
      }
      else {
        errors << "no ${expectedName} given: set --rnaseq_ref_files_dir or --${param}"
      }
    }
    return [files: files, sources: sources, errors: errors]
  }

  /**
  * What the salmon index can be rebuilt from, when it can. salmon refuses an index built by another version of
  * itself, so the index that ships with a reference package pins the pipeline to one salmon; given the gentrome
  * and the decoy list, the workflow builds its own instead of failing. Returns [enabled, files, sources, errors];
  * enabled means --rnaseq_salmon_index_rebuild is on and both files are there.
  */
  static Map resolveSalmonBuild(Map params, Closure toPath) {
    def files = [:]
    def sources = [:]
    def errors = []
    def wanted = params.rnaseq_salmon_index_rebuild.toString().toBoolean()
    def refDir = params.rnaseq_ref_files_dir ? toPath(params.rnaseq_ref_files_dir.toString()) as Path : null

    def manifest = readManifest(refDir)
    SALMON_BUILD_EXPECTED.each { param, expectedName ->
      if( params[param] ) {
        files[param] = toPath(params[param].toString())
        sources[param] = "--${param}"
      }
      else if( refDir != null ) {
        def candidate = refDir.resolve(manifest.paths[param] ?: expectedName)
        if( Files.isRegularFile(candidate) ) {
          files[param] = candidate
          sources[param] = "--rnaseq_ref_files_dir (${expectedName})"
        }
      }
    }

    def missing = SALMON_BUILD_EXPECTED.keySet().findAll { param -> !files[param] }
    if( wanted && !missing.isEmpty() && missing.size() < SALMON_BUILD_EXPECTED.size() )
      errors << ("the salmon index can only be rebuilt from both of " + SALMON_BUILD_EXPECTED.values().join(' and ') +
                 "; missing: " + missing.collect { param -> SALMON_BUILD_EXPECTED[param] }.join(', ')).toString()
    files.each { param, f ->
      if( !Files.isRegularFile(f) ) errors << "${param} does not exist: ${f}".toString()
      else if( Files.size(f) == 0 ) errors << "${param} is empty: ${f}".toString()
    }

    def enabled = wanted && missing.isEmpty() && errors.isEmpty()
    return [enabled: enabled, files: files, sources: sources, errors: errors]
  }

  static String describeSalmonBuild(Map build, Map params) {
    if( !params.rnaseq_salmon_index_rebuild.toString().toBoolean() )
      return '  salmon index rebuild: off (--rnaseq_salmon_index_rebuild false)'
    if( !build.enabled )
      return '  salmon index rebuild: not possible, no salmon_build/gentrome_dual.fa.gz and decoys_dual.txt'
    def lines = SALMON_BUILD_EXPECTED.keySet().collect { param ->
      "  ${param}: ${build.files[param]}  [${build.sources[param]}]".toString()
    }
    lines.add(0, '  salmon index rebuild: on, if this salmon cannot read the index given')
    return lines.join('\n')
  }

  /**
  * Inputs of the joint quant of the PathWeaver contigs, which runs when --rnaseq_joint_quant is on and
  * there are PathWeaver sets. Returns [enabled, files: param -> Path, sources, hmms: set -> Path, errors].
  * HMMs come from --rnaseq_joint_quant_hmms ('<set>:<file>,...'), otherwise hmm_<set>.txt[.gz] in the
  * reference directory for each set that has one; sets without an HMM get no domains. The gene sets come
  * from their flag, else vsa_gene_sets.tsv[.gz] in the reference directory, else the pipeline default.
  */
  static Map resolveJointQuant(Map params, List<String> sets, String defaultGeneSets, Closure toPath) {
    def files = [:]
    def sources = [:]
    def hmms = [:]
    def errors = []
    def enabled = params.rnaseq_joint_quant.toString().toBoolean() && !sets.isEmpty()
    if( !enabled ) return [enabled: false, files: files, sources: sources, hmms: hmms, errors: errors]

    def refDir = params.rnaseq_ref_files_dir ? toPath(params.rnaseq_ref_files_dir.toString()) as Path : null
    def manifest = readManifest(refDir)
    def inRefDir = { String name ->
      if( refDir == null || !Files.isDirectory(refDir) ) return null
      return [name, "${name}.gz"].collect { n -> refDir.resolve(n) }.find { f -> Files.isRegularFile(f) }
    }
    JOINT_QUANT_EXPECTED.each { param, expectedName ->
      if( params[param] ) {
        files[param] = toPath(params[param].toString())
        sources[param] = "--${param}"
      }
      else {
        def found = inRefDir(manifest.paths[param] ?: expectedName)
        if( found ) {
          files[param] = found
          sources[param] = "--rnaseq_ref_files_dir (${found.fileName})"
        }
      }
    }
    if( !files.rnaseq_pf_genome_fnp )
      errors << "the joint quant needs the Pf genome (salmon decoys): put pf_genome.fasta[.gz] in --rnaseq_ref_files_dir, set --rnaseq_pf_genome_fnp, or turn it off with --rnaseq_joint_quant false"
    if( !files.rnaseq_pf_transcripts_fnp )
      sources.rnaseq_pf_transcripts_fnp = 'the host2 FASTA sequences not listed in the host2 contigs file'

    def refGeneSets = params.rnaseq_joint_quant_gene_sets_fnp ? null : inRefDir('vsa_gene_sets.tsv')
    if( params.rnaseq_joint_quant_gene_sets_fnp ) {
      files.rnaseq_joint_quant_gene_sets_fnp = toPath(params.rnaseq_joint_quant_gene_sets_fnp.toString())
      sources.rnaseq_joint_quant_gene_sets_fnp = '--rnaseq_joint_quant_gene_sets_fnp'
    }
    else if( refGeneSets ) {
      files.rnaseq_joint_quant_gene_sets_fnp = refGeneSets
      sources.rnaseq_joint_quant_gene_sets_fnp = "--rnaseq_ref_files_dir (${refGeneSets.fileName})".toString()
    }
    else {
      files.rnaseq_joint_quant_gene_sets_fnp = toPath(defaultGeneSets)
      sources.rnaseq_joint_quant_gene_sets_fnp = 'pipeline default'
    }

    if( params.rnaseq_joint_quant_hmms ) {
      params.rnaseq_joint_quant_hmms.toString().tokenize(',')*.trim().findAll { e -> e }.each { entry ->
        def parts = entry.split(':', 2)
        if( parts.size() != 2 || !parts[0] || !parts[1] )
          errors << "--rnaseq_joint_quant_hmms entry '${entry}' is not <set>:<hmm file>".toString()
        else if( !(parts[0] in sets) )
          errors << "--rnaseq_joint_quant_hmms names set '${parts[0]}', which is not in --rnaseq_pathweaver_gene_sets (${sets.join(',')})".toString()
        else
          hmms[parts[0]] = toPath(parts[1])
      }
    }
    else {
      sets.each { set ->
        def found = inRefDir("hmm_${set}.txt")
        if( found ) hmms[set] = found
      }
    }

    def check = { String label, Path f, Closure test ->
      try { test(f).each { problem -> errors << "${label} ${problem}\n      file: ${f}".toString() } }
      catch( Exception e ) { errors << "could not read ${label} ${f}: ${e.message}".toString() }
    }
    ['rnaseq_pf_genome_fnp', 'rnaseq_pf_transcripts_fnp'].each { param ->
      if( files[param] ) check(param, files[param] as Path) { Path f -> checkFasta(f) }
    }
    check('rnaseq_joint_quant_gene_sets_fnp', files.rnaseq_joint_quant_gene_sets_fnp as Path) { Path f -> checkGeneSets(f, sets) }
    hmms.each { set, f -> check("${set} HMM", f as Path) { Path p -> checkHmm(p) } }
    return [enabled: true, files: files, sources: sources, hmms: hmms, errors: errors]
  }

  static String describeJointQuant(Map jq) {
    if( !jq.enabled ) return '  joint quant: off'
    def lines = ['rnaseq_pf_genome_fnp', 'rnaseq_pf_transcripts_fnp', 'rnaseq_joint_quant_gene_sets_fnp'].collect { param ->
      "  ${param}: ${jq.files[param] ?: ''}  [${jq.sources[param]}]".toString()
    }
    lines << "  joint quant domain HMMs: ${jq.hmms ? jq.hmms.collect { set, f -> "${set}=${f}" }.join(', ') : 'none'}".toString()
    return lines.join('\n')
  }

  /**
  * The reagent contaminant + mycoplasma filter's inputs, when it runs. Returns [enabled, files, sources,
  * errors]; enabled means --rnaseq_contam_filter is on, in which case both inputs are required.
  */
  static Map resolveContam(Map params, Closure toPath) {
    def files = [:]
    def sources = [:]
    def errors = []
    if( !params.rnaseq_contam_filter.toString().toBoolean() )
      return [enabled: false, files: files, sources: sources, errors: errors]

    def refDir = params.rnaseq_ref_files_dir ? toPath(params.rnaseq_ref_files_dir.toString()) as Path : null
    def manifest = readManifest(refDir)
    CONTAM_EXPECTED.each { param, expectedName ->
      if( params[param] ) {
        files[param] = toPath(params[param].toString())
        sources[param] = "--${param}"
      }
      else if( refDir != null && Files.isDirectory(refDir) ) {
        def named = manifest.paths[param] ?: expectedName
        if( Files.isRegularFile(refDir.resolve(named)) ) {
          files[param] = refDir.resolve(named)
          sources[param] = "--rnaseq_ref_files_dir (${named})"
        }
      }
    }
    def missing = CONTAM_EXPECTED.keySet().findAll { param -> !files[param] }
    if( !missing.isEmpty() )
      errors << ("the contaminant filter needs " + missing.collect { param -> "--${param}" }.join(' and ') +
                 "; the WGS resource package's contam_filter/ holds a genome and contig list that serve here" +
                 " unchanged, or turn it off with --rnaseq_contam_filter false").toString()
    return [enabled: true, files: files, sources: sources, errors: errors]
  }

  /** The same genome and contig-list checks the host filters get, for the contaminant filter. */
  static List<String> validateContam(Map contam) {
    if( !contam.enabled ) return []
    def genome = contam.files.rnaseq_contam_filter_genome_fasta_fnp as Path
    def contigs = contam.files.rnaseq_contam_filter_contigs_fnp as Path
    if( genome == null || contigs == null ) return []   // already reported by resolveContam
    return checkGenomeFasta(genome, 'contaminant filter') +
           checkContigsInGenome(contigs, genome, 'contaminant filter')
  }

  static String describeContam(Map contam) {
    if( !contam.enabled ) return '  contaminant filter: off'
    return CONTAM_EXPECTED.keySet().collect { param ->
      "  ${param}: ${contam.files[param] ?: ''}  [${contam.sources[param]}]".toString()
    }.join('\n')
  }

  static List<String> checkFasta(Path f) {
    if( !Files.isRegularFile(f) ) return ['does not exist']
    if( Files.size(f) == 0 ) return ['is empty']
    if( firstNonSpaceChar(openMaybeGz(f)) != '>' ) return ['is not a FASTA file (does not start with \'>\')']
    return []
  }

  /** gene -> set table with a "gene<TAB>set" header; at least one gene must be in one of the sets. */
  static List<String> checkGeneSets(Path f, List<String> sets) {
    if( !Files.isRegularFile(f) ) return ['does not exist']
    def lines = f.readLines().findAll { l -> l.trim() }
    if( !lines || lines[0].split('\t').toList().take(2) != ['gene', 'set'] )
      return ["does not start with a 'gene<TAB>set' header"]
    def inSets = lines.drop(1).count { l -> l.split('\t').size() >= 2 && l.split('\t')[1] in sets }
    if( inSets == 0 ) return ["lists no genes of the PathWeaver sets (${sets.join(',')})".toString()]
    return []
  }

  static List<String> checkHmm(Path f) {
    if( !Files.isRegularFile(f) ) return ['does not exist']
    def first = null
    new BufferedReader(new InputStreamReader(openMaybeGz(f))).withCloseable { r -> first = r.readLine() }
    if( !first?.startsWith('HMMER3') ) return ['is not a HMMER3 model file (first line does not start with HMMER3)']
    return []
  }

  /** One line per input with where it came from, plus the non-unique k-mer tables picked up. */
  static String describe(Map files, Map sources) {
    def lines = EXPECTED.keySet().collect { param -> "  ${param}: ${files[param]}  [${sources[param]}]".toString() }
    ['rnaseq_kmer_filter_table_fnp', 'rnaseq_kmer_sort_table_fnp'].each { param ->
      def nonUnique = nonUniqueKmerTable(files[param] as Path)
      lines << "  non-unique k-mers for ${param}: ${nonUnique ?: 'none found'}".toString()
    }
    return lines.join('\n')
  }

  /** Check every resolved file exists and looks like what it should be; returns problems found.
  *
  * canRebuildSalmonIndex skips the salmon index checks: the workflow asks the salmon that is going to quantify
  * instead, which is the only version that matters, and builds a new index when they do not match. Here we can
  * only read what the index says about itself.
  */
  static List<String> validate(Map files, Map sources, boolean canRebuildSalmonIndex = false) {
    def errors = []
    def check = { String param, Closure test ->
      def f = files[param] as Path
      if( f == null ) return
      try {
        test(f).each { problem -> errors << "${problem}\n      file: ${f}\n      from: ${sources[param]}".toString() }
      }
      catch( Exception e ) {
        errors << "could not read ${f} (from ${sources[param]}): ${e.message}".toString()
      }
    }

    ['host1', 'host2'].each { host ->
      check("rnaseq_${host}_filter_genome_fasta_fnp") { Path f -> checkGenomeFasta(f, host) }
      check("rnaseq_${host}_filter_contigs_fnp") { Path f ->
        def genome = files["rnaseq_${host}_filter_genome_fasta_fnp"] as Path
        checkContigsInGenome(f, genome, host)
      }
    }
    if( !canRebuildSalmonIndex ) check('rnaseq_salmon_index') { Path f -> checkSalmonIndex(f) }
    check('rnaseq_kmer_filter_table_fnp') { Path f ->
      def nonUnique = nonUniqueKmerTable(f)
      checkKmerTable(f, 'k-mer filter table') + (nonUnique ? checkKmerTable(nonUnique, "its non-unique k-mer table ${nonUnique.fileName}") : [])
    }
    check('rnaseq_kmer_sort_table_fnp') { Path f ->
      def nonUnique = nonUniqueKmerTable(f)
      checkKmerTable(f, 'k-mer sort table') + (nonUnique ? checkKmerTable(nonUnique, "its non-unique k-mer table ${nonUnique.fileName}") : [])
    }
    check('single_cell_seurat_r_object_fnp') { Path f -> checkRds(f) }
    return errors
  }

  static List<String> checkGenomeFasta(Path f, String host) {
    if( !Files.isRegularFile(f) ) return ["${host} genome FASTA does not exist"]
    def problems = []
    if( Files.size(f) == 0 ) problems << "${host} genome FASTA is empty"
    else if( firstNonSpaceChar(openMaybeGz(f)) != '>' ) problems << "${host} genome is not a FASTA file (does not start with '>')"
    def missingBwa = BWA_INDEX_EXTENSIONS.findAll { ext ->
      def idx = f.resolveSibling("${f.fileName}.${ext}")
      !Files.isRegularFile(idx) || Files.size(idx) == 0
    }
    if( missingBwa ) problems << "${host} genome is missing its bwa index: ${missingBwa.collect { ext -> "${f.fileName}.${ext}" }.join(', ')} (make with: bwa index ${f.fileName})"
    def mmi = mmiPath(f)
    if( !Files.isRegularFile(mmi) ) problems << "${host} genome is missing its minimap2 index ${mmi.fileName} (make with: minimap2 -d ${mmi.fileName} ${f.fileName})"
    else if( !startsWith(mmi, [0x4d, 0x4d, 0x49, 0x02] as byte[]) ) problems << "${mmi.fileName} is not a minimap2 index (no MMI header)"
    return problems
  }

  // matches how the subworkflow derives the .mmi path from the genome FASTA
  static Path mmiPath(Path fasta) {
    return fasta.resolveSibling(fasta.fileName.toString().replaceFirst(/\.(fa|fasta|fna)(\.gz)?$/, '.mmi'))
  }

  /** Every contig to remove must be a contig of that host's genome, read from the bwa .ann. */
  static List<String> checkContigsInGenome(Path f, Path genome, String host) {
    if( !Files.isRegularFile(f) ) return ["${host} contigs-to-remove file does not exist"]
    def wanted = new LinkedHashSet<String>()
    f.eachLine { line ->
      def name = line.trim()
      if( name && !name.startsWith('#') ) wanted << name.split(/\s+/)[0]
    }
    if( wanted.isEmpty() ) return ["${host} contigs-to-remove file lists no contigs"]
    def ann = genome?.resolveSibling("${genome.fileName}.ann")
    if( ann == null || !Files.isRegularFile(ann) ) return []  // reported with the genome
    // .ann: a header line, then two lines per contig: "<gi> <name> <description>" and "<offset> <len> <n_ambs>"
    def contigs = new HashSet<String>()
    int lineNo = 0
    ann.eachLine { line ->
      lineNo++
      if( lineNo > 1 && lineNo % 2 == 0 ) {
        def parts = line.split(' ', 3)
        if( parts.size() >= 2 ) contigs << parts[1]
      }
    }
    def missing = wanted.findAll { name -> !contigs.contains(name) }
    if( missing ) {
      def shown = missing.take(5).join(', ') + (missing.size() > 5 ? ", ... (${missing.size()} in all)" : '')
      return ["${missing.size()} of ${wanted.size()} ${host} contigs to remove are not in the ${host} genome (${genome.fileName}): ${shown}".toString()]
    }
    return []
  }

  static List<String> checkSalmonIndex(Path d) {
    if( !Files.isDirectory(d) ) return ['salmon index directory does not exist']
    def info = d.resolve('info.json')
    if( Files.isRegularFile(info) ) {
      def version = (info.text =~ /"salmon_version"\s*:\s*"([^"]+)"/)
      if( version.find() && !version.group(1).startsWith('2') )
        return ["salmon index was built with salmon ${version.group(1)}; the pipeline image runs salmon 2.x".toString()]
      return []
    }
    def oldInfo = d.resolve('versionInfo.json')
    if( Files.isRegularFile(oldInfo) ) {
      def version = (oldInfo.text =~ /"salmonVersion"\s*:\s*"([^"]+)"/)
      def built = version.find() ? version.group(1) : '1.x'
      return ["salmon index was built with salmon ${built}, which salmon 2.x cannot read; rebuild it with salmon 2.x (salmon index -t <transcripts> -i <index>)".toString()]
    }
    return ['not a salmon index (no info.json)']
  }

  /** k-mer set table: gzipped, lines "<set><TAB><kmer>". */
  static List<String> checkKmerTable(Path f, String label) {
    if( !Files.isRegularFile(f) ) return ["${label} does not exist"]
    if( !startsWith(f, [0x1f, 0x8b] as byte[]) ) return ["${label} is not gzip compressed (expected <name>.tsv.gz)"]
    def first = null
    new BufferedReader(new InputStreamReader(new GZIPInputStream(Files.newInputStream(f)))).withCloseable { r -> first = r.readLine() }
    def parts = first?.split('\t')
    if( parts == null || parts.size() != 2 || !(parts[1] ==~ /[ACGTacgt]+/) )
      return ["${label} does not look like a k-mer set table (expected '<set><TAB><kmer>' lines, first line: '${first?.take(80)}')".toString()]
    return []
  }

  /** R serialization: gzip/bzip2/xz compressed or plain, starting with an X/A/B format byte and a newline. */
  static List<String> checkRds(Path f) {
    if( !Files.isRegularFile(f) ) return ['single-cell RDS file does not exist']
    byte[] head = new byte[6]
    def n = 0
    Files.newInputStream(f).withCloseable { s -> n = s.read(head) }
    def isGzip = n >= 2 && (head[0] & 0xff) == 0x1f && (head[1] & 0xff) == 0x8b
    def isBzip2 = n >= 3 && new String(head, 0, 3) == 'BZh'
    def isXz = n >= 6 && (head[0] & 0xff) == 0xfd && new String(head, 1, 4) == '7zXZ'
    if( isBzip2 || isXz ) return []
    byte[] start = head
    if( isGzip ) {
      start = new byte[2]
      new GZIPInputStream(Files.newInputStream(f)).withCloseable { s -> s.read(start) }
    }
    // compare as Strings: a Groovy Character never equals the String 'X'
    def format = new String(start, 0, 2, 'ISO-8859-1')
    if( format in ['X\n', 'A\n', 'B\n'] ) return []
    return ['single-cell file is not an R .rds file (no R serialization header)']
  }

  static boolean startsWith(Path f, byte[] magic) {
    byte[] head = new byte[magic.length]
    def n = 0
    Files.newInputStream(f).withCloseable { s -> n = s.read(head) }
    return n == magic.length && Arrays.equals(head, magic)
  }

  static InputStream openMaybeGz(Path f) {
    return startsWith(f, [0x1f, 0x8b] as byte[]) ? new GZIPInputStream(Files.newInputStream(f)) : Files.newInputStream(f)
  }

  static String firstNonSpaceChar(InputStream s) {
    return s.withCloseable { stream ->
      int c
      while( (c = stream.read()) != -1 ) {
        if( !Character.isWhitespace(c) ) return String.valueOf((char) c)
      }
      return null
    }
  }
}
