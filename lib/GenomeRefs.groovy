/**
* The reference genomes of the amplicon and PathWeaver workflows, from one packaged directory (--genome_ref_dir with
* --species) and/or their individual flags. An individual flag always wins over the directory.
*
* The directory's genomes.tsv (genome, species, organism, primary, fasta, gff, drug_resistance_positions; paths relative
* to the directory) says which genomes a species has, which one is its primary genome and its drug resistance table.
* Built by assets/plasmodium_genome_refs/build_genome_refs.sh.
*
* resolve() and resolveSingleGenome() return a map of
*   genome_dir, gff_dir       directories of <genome>.fasta and <genome>.gff
*   selected_genomes          comma separated genomes of genome_dir to use, blank for all of them
*   primary_genome            the genome variants are called against first, blank when there's none
*   other_genomes             list of genomes to call targets not in primary_genome against, in order
*   known_aa_changes_fnp      table of known amino acid changes (drug resistance positions), null for none
*   known_aa_changes_genome   the genome that table is for
*   read_qc_primary_genome, read_qc_host_genome_fnp   for the Illumina read QC, blank/null when there's none
*   genome_fnp, gff_fnp       the one genome of PathWeaver, resolveSingleGenome() only
*   sources                   field -> where it came from
*   errors                    problems found
*/
class GenomeRefs {

  static final String TABLE = "genomes.tsv"
  static final List<String> COLUMNS = ["genome", "species", "primary", "fasta", "gff", "drug_resistance_positions"]
  // Pf-specific, and several species now share these directories, so the shipped name is prefixed.
  // Genome directories built before that carry the unprefixed name, so both are looked for, new first.
  static final List<String> DRUG_TABLES = ["pf_drug_resistant_aaPositions.tsv", "drug_resistant_aaPositions.tsv"]
  static final String NONE = "none" // given for a file flag to go without the one of the directory

/** A flag's value, null when it's unset, blank or false (the default of --vc_primary_genome) */
  static String flag(def params, String name) {
    def value = params[name]?.toString()?.trim()
    return value && value.toLowerCase() != "false" ? value : null
  }

  static List<String> commaList(def value) {
    return value ? value.toString().split(",").collect { entry -> entry.trim() }.findAll { entry -> entry }.unique() : []
  }

/** Rows of the directory's genomes.tsv, only those in genomes/ (the host genomes are kept apart, in host/) */
  static List<Map<String, String>> loadTable(File refDir, List<String> errors) {
    if( !refDir.isDirectory() ) {
      errors << "--genome_ref_dir is not a directory: '${refDir}'".toString()
      return []
    }
    def table = new File(refDir, TABLE)
    if( !table.isFile() ) {
      errors << "--genome_ref_dir has no ${TABLE}: '${refDir}'. For the reference tree, ${ResourceManifest.unpackHint('core')}; for a directory laid out another way give --genome_dir and --gff_dir, or --genome_fnp".toString()
      return []
    }
    def lines = table.readLines().findAll { line -> line.trim() }
    def header = lines ? lines[0].split("\t", -1).collect { col -> col.trim() } : []
    def missing = COLUMNS.findAll { col -> !header.contains(col) }
    if( missing ) {
      errors << "${table} has no column ${missing.join(", ")}".toString()
      return []
    }
    return lines.drop(1).collect { line ->
      def cols = line.split("\t", -1)
      header.withIndex().collectEntries { col, idx -> [(col): idx < cols.size() ? cols[idx].trim() : ""] } as Map<String, String>
    }
  }

  private static boolean isHost(Map<String, String> row) { !row.fasta.startsWith("genomes/") }

/** The genomes of --species from the directory: [dir, rows, species (in the order given)], null without --genome_ref_dir */
  private static Map fromRefDir(def params, boolean speciesNeeded, List<String> errors) {
    def refDirFlag = flag(params, "genome_ref_dir")
    def speciesFlag = flag(params, "species")
    if( !refDirFlag ) {
      if( speciesFlag ) errors << "--species needs --genome_ref_dir, whose ${TABLE} has the genomes of each species".toString()
      return null
    }
    if( PlasmodiumGenomes.enabled(params) )
      errors << "give one of --genome_ref_dir and --download_plasmodium_genomes, not both"

    def dir = new File(refDirFlag).absoluteFile
    def table = loadTable(dir, errors)
    def available = table.findAll { row -> !isHost(row) }.collect { row -> row.species }.unique()
    def species = commaList(speciesFlag).collect { name -> name.toLowerCase() }.unique()
    if( table ) {
      if( !species && speciesNeeded )
        errors << "--genome_ref_dir needs --species, one or more of ${available.join(", ")} (comma separated, the main one first)".toString()
      def unknown = species.findAll { name -> !available.contains(name) }
      if( unknown )
        errors << "no genomes in ${dir}/${TABLE} for --species ${unknown.join(",")}, it has ${available.join(", ")}".toString()
    }
    return [dir: dir, table: table, species: species]
  }

  private static List<Map<String, String>> rowsOf(Map ref, String species) {
    return ref.table.findAll { row -> row.species == species && !isHost(row) }
  }

  private static String primaryOf(Map ref, String species) {
    def rows = rowsOf(ref, species)
    return (rows.find { row -> row.primary == "yes" } ?: (rows ? rows[0] : null))?.genome
  }

/** The genomes used from the directory have their files and indexes */
  private static List<String> setupProblems(Map ref, List<String> genomes) {
    def rows = ref.table.findAll { row -> genomes.contains(row.genome) }
    def missing = rows.collectMany { row -> [row.fasta, row.gff] }.findAll { name -> !new File(ref.dir, name).isFile() }
    if( missing ) return ["${ref.dir} is missing ${missing.size()} files listed in its ${TABLE}: ${missing.take(3).join(", ")}${missing.size() > 3 ? ", ..." : ""}. To add them, ${ResourceManifest.unpackHint('core')}".toString()]
    def unindexed = rows.findAll { row ->
      PlasmodiumGenomes.INDEX_SUFFIXES.any { suffix -> !new File(ref.dir, "genomes/${row.genome}${suffix}").exists() }
    }
    if( unindexed ) return ["${ref.dir} has genomes without all their indexes (${unindexed.collect { row -> row.genome }.join(", ")}), build them with ${ref.dir}/setup_reference_tree.sh".toString()]
    return []
  }

/**
* Known amino acid changes for variant calling: --known_amino_acid_changes_fnp, else the directory's table of the first
* genome called against that has one, else info/pf_drug_resistant_aaPositions.tsv next to the genome directory
*/
  private static void addKnownAaChanges(def params, Map refs, Map ref, boolean genomesFromRefDir) {
    refs.known_aa_changes_fnp = null
    refs.known_aa_changes_genome = refs.primary_genome
    refs.sources.known_aa_changes_fnp = ""
    def given = flag(params, "known_amino_acid_changes_fnp")
    if( given ) {
      refs.sources.known_aa_changes_fnp = "--known_amino_acid_changes_fnp"
      if( given.toLowerCase() == NONE ) return
      if( !new File(given).isFile() ) refs.errors << "File does not exist for --known_amino_acid_changes_fnp: '${given}'".toString()
      refs.known_aa_changes_fnp = given
      return
    }
    if( ref != null ) {
      def row = ([refs.primary_genome] + refs.other_genomes)
        .collect { genome -> ref.table.find { entry -> entry.genome == genome } }
        .find { entry -> entry?.drug_resistance_positions }
      if( row != null ) {
        refs.known_aa_changes_fnp = new File(ref.dir, row.drug_resistance_positions).path
        refs.known_aa_changes_genome = row.genome
        refs.sources.known_aa_changes_fnp = "--genome_ref_dir"
        if( !new File(refs.known_aa_changes_fnp as String).isFile() )
          refs.errors << "${ref.dir}/${TABLE} lists a file that doesn't exist: ${row.drug_resistance_positions}. To add it, ${ResourceManifest.unpackHint('core')}, or give --known_amino_acid_changes_fnp".toString()
        return
      }
    }
    if( !refs.genome_dir || genomesFromRefDir ) return
    def info = new File(new File(refs.genome_dir as String).absoluteFile.toPath().normalize().toFile().parentFile, "info")
    def beside = DRUG_TABLES.collect { name -> new File(info, name) }.find { table -> table.isFile() }
    if( beside ) {
      refs.known_aa_changes_fnp = beside.path
      refs.sources.known_aa_changes_fnp = "found next to the genome directory"
    }
  }

/**
* For the amplicon workflows. With --download_plasmodium_genomes call it after the download, so the files are there.
*/
  static Map resolve(def params) {
    def errors = []
    def sources = [:]
    def refs = [errors: errors, sources: sources]
    def ref = fromRefDir(params, true, errors)
    def downloaded = PlasmodiumGenomes.enabled(params) && ref == null

    // the directories
    def genomesFromRefDir = ref != null && !flag(params, "genome_dir")
    if( downloaded ) {
      def root = PlasmodiumGenomes.rootDir(params)
      refs.genome_dir = PlasmodiumGenomes.genomeDir(root).toString()
      refs.gff_dir = PlasmodiumGenomes.gffDir(root).toString()
      sources.genome_dir = sources.gff_dir = "--download_plasmodium_genomes"
    }
    else {
      refs.genome_dir = flag(params, "genome_dir") ?: (ref ? "${ref.dir}/genomes".toString() : null)
      refs.gff_dir = flag(params, "gff_dir") ?: (ref ? "${ref.dir}/info/gff".toString() : null)
      sources.genome_dir = flag(params, "genome_dir") ? "--genome_dir" : "--genome_ref_dir"
      sources.gff_dir = flag(params, "gff_dir") ? "--gff_dir" : "--genome_ref_dir"
    }

    // the genomes of the species, every genome of a directory given with --genome_dir
    def selected = genomesFromRefDir ? ref.species.collectMany { species -> rowsOf(ref, species).collect { row -> row.genome } } : []
    refs.selected_genomes = selected.join(",")
    sources.selected_genomes = selected ? "--species ${ref.species.join(",")}".toString() : "every genome in the directory"
    if( selected && !errors ) errors.addAll(setupProblems(ref, selected))

    // variant calling genomes
    def speciesPrimaries = ref ? ref.species.collect { species -> primaryOf(ref, species) }.findAll { genome -> genome } : []
    refs.primary_genome = flag(params, "vc_primary_genome") ?: (speciesPrimaries ? speciesPrimaries[0] : "")
    sources.primary_genome = flag(params, "vc_primary_genome") ? "--vc_primary_genome" : (refs.primary_genome ? "--species" : "")
    def othersGiven = commaList(flag(params, "vc_other_genomes"))
    refs.other_genomes = (othersGiven ?: speciesPrimaries).findAll { genome -> genome != refs.primary_genome }
    // a different primary genome of the first species replaces that species' own one
    if( !othersGiven && speciesPrimaries ) refs.other_genomes = refs.other_genomes.findAll { genome -> genome != speciesPrimaries[0] }
    sources.other_genomes = othersGiven ? "--vc_other_genomes" : (refs.other_genomes ? "--species" : "")
    addKnownAaChanges(params, refs, ref, genomesFromRefDir)

    // read QC
    refs.read_qc_primary_genome = flag(params, "illumina_read_qc_primary_genome") ?: (ref ? refs.primary_genome : "")
    sources.read_qc_primary_genome = flag(params, "illumina_read_qc_primary_genome") ? "--illumina_read_qc_primary_genome" : (refs.read_qc_primary_genome ? "the variant calling genome" : "")
    def host = flag(params, "illumina_read_qc_host_genome_fnp")
    sources.read_qc_host_genome_fnp = host ? "--illumina_read_qc_host_genome_fnp" : ""
    if( !host && ref ) {
      def row = ref.table.find { entry -> isHost(entry) && entry.primary == "yes" }
      // the human genomes are a separate download, so they can be missing
      if( row && new File(ref.dir, row.fasta).isFile() && new File(ref.dir, row.fasta.replaceAll(/\.fasta$/, "_blastdb.ndb")).isFile() ) {
        host = new File(ref.dir, row.fasta).path
        sources.read_qc_host_genome_fnp = "--genome_ref_dir"
      }
    }
    refs.read_qc_host_genome_fnp = host?.toLowerCase() == NONE ? null : host

    if( selected ) {
      ["--vc_primary_genome": [refs.primary_genome], "--vc_other_genomes": refs.other_genomes, "--illumina_read_qc_primary_genome": [refs.read_qc_primary_genome]].each { name, genomes ->
        def outside = genomes.findAll { genome -> genome && !selected.contains(genome) }
        if( outside ) errors << "${name} ${outside.join(",")} isn't a genome of --species ${ref.species.join(",")}: ${selected.join(", ")}".toString()
      }
    }
    return refs
  }

/**
* For PathWeaver, which works on one genome: --genome_fnp as a path, as the name of a genome in --genome_ref_dir or the
* downloaded genomes, or else the primary genome of --species. Its gff is <genome>.gff in --gff_dir, otherwise in the
* info/gff/ next to the genome's directory
*/
  static Map resolveSingleGenome(def params) {
    def errors = []
    def sources = [:]
    def refs = [errors: errors, sources: sources, other_genomes: [], selected_genomes: "", primary_genome: "", read_qc_primary_genome: "", read_qc_host_genome_fnp: null]
    def given = flag(params, "genome_fnp")
    def givenName = given ? new File(given).name.replaceAll(/\.fasta$/, "") : null
    def ref = fromRefDir(params, given == null, errors)
    def downloaded = PlasmodiumGenomes.enabled(params) && ref == null
    def named = ref && givenName && !given.contains("/") ? ref.table.find { row -> row.genome == givenName && !isHost(row) } : null
    def genomesFromRefDir = ref != null && (given == null || named != null)

    if( downloaded ) {
      def root = PlasmodiumGenomes.rootDir(params)
      def name = givenName ?: PlasmodiumGenomes.DEFAULT_GENOME
      def names = PlasmodiumGenomes.genomeNames(root)
      if( !names.contains(name) )
        errors << "--genome_fnp '${name}' isn't one of the downloaded genomes in ${PlasmodiumGenomes.genomeDir(root)}: ${names.join(", ")}".toString()
      refs.genome_fnp = PlasmodiumGenomes.genomeDir(root).resolve("${name}.fasta".toString()).toString()
      sources.genome_fnp = "--download_plasmodium_genomes"
    }
    else if( genomesFromRefDir ) {
      if( ref.species.size() > 1 )
        errors << "PathWeaver works on one genome, give one --species rather than ${ref.species.join(",")}".toString()
      def species = named ? named.species : (ref.species ? ref.species[0] : null)
      if( named && ref.species && !ref.species.contains(named.species) )
        errors << "--genome_fnp ${named.genome} isn't a genome of --species ${ref.species.join(",")}".toString()
      def name = named ? named.genome : (species ? primaryOf(ref, species) : null)
      if( name ) {
        def selected = rowsOf(ref, species).collect { row -> row.genome }
        refs.genome_fnp = "${ref.dir}/genomes/${name}.fasta".toString()
        refs.selected_genomes = selected.join(",")
        if( !errors ) errors.addAll(setupProblems(ref, selected))
      }
      sources.genome_fnp = named ? "--genome_fnp, in --genome_ref_dir" : "--species"
    }
    else {
      refs.genome_fnp = given
      sources.genome_fnp = "--genome_fnp"
      if( given && !new File(given).isFile() )
        errors << "File does not exist for --genome_fnp: '${given}'${ref ? ", and it isn't a genome of ${ref.dir}/${TABLE}" : ""}".toString()
    }
    sources.selected_genomes = refs.selected_genomes ? "the genomes of the same species" : "every genome in the directory"

    if( refs.genome_fnp ) {
      def fasta = new File(refs.genome_fnp as String).absoluteFile.toPath().normalize().toFile()
      refs.genome_dir = fasta.parent
      refs.primary_genome = fasta.name.replaceAll(/\.[^.]+$/, "")
      refs.gff_dir = flag(params, "gff_dir") ?: new File(fasta.parentFile.parentFile, "info/gff").path
      refs.gff_fnp = "${refs.gff_dir}/${refs.primary_genome}.gff".toString()
      sources.gff_fnp = flag(params, "gff_dir") ? "--gff_dir" : "info/gff/ of the genome's directory"
      if( !errors && !new File(refs.gff_fnp as String).isFile() )
        errors << "no gff for the genome ${refs.primary_genome}: '${refs.gff_fnp}' (from ${sources.gff_fnp}), give its directory with --gff_dir".toString()
    }
    else if( !errors ) {
      errors << "no genome given: set --genome_ref_dir and --species, or --genome_fnp"
    }
    addKnownAaChanges(params, refs, ref, genomesFromRefDir)
    return refs
  }

/** The genomes targets are variant called against in order, a target goes to the first it's in */
  static List<String> variantCallGenomes(Map refs) {
    return ((refs.primary_genome ? [refs.primary_genome] : []) + refs.other_genomes) as List<String>
  }

/** What's missing for --do_variant_calling in the amplicon workflows */
  static List<String> variantCallingErrors(Map refs) {
    if( !refs.primary_genome ) return ["--vc_primary_genome (or --genome_ref_dir and --species) must be supplied when --do_variant_calling is set"]
    return variantCallGenomes(refs).collectMany { genome ->
      ["${refs.genome_dir}/${genome}.fasta", "${refs.gff_dir}/${genome}.gff"].findAll { fnp -> !new File(fnp.toString()).exists() }
        .collect { fnp -> "Variant calling genome file not found for '${genome}': '${fnp}' (the genomes called against need a fasta in --genome_dir and a gff in --gff_dir)".toString() }
    }
  }

/** One line per reference with where it came from, for the log */
  static String describe(Map refs, List<String> fields) {
    return fields.collect { field ->
      def value = refs[field] instanceof List ? refs[field].join(",") : refs[field]
      def source = refs.sources[field]
      def genome = field == "known_aa_changes_fnp" && value ? " for ${refs.known_aa_changes_genome}" : ""
      "  ${field}: ${value ?: (field == "selected_genomes" ? "all" : "none")}${genome}${source ? "  [${source}]" : ""}".toString()
    }.join("\n")
  }
}
