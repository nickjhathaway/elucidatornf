/**
 * The optional passes of the WGS filter chain -- the second host genome, the reagent
 * contaminant/mycoplasma filter and residual-host removal -- resolved to either a reference file or
 * the sentinel name the subworkflows check for.
 *
 * Each pass is on unless its --wgs_*_filter flag is off, and then its reference files are required.
 * A CLI --flag arrives as a string, so every flag is compared on its rendered value, never on
 * truthiness ("false" is a non-empty string and would otherwise read as true.)
 *
 * Used by wgs_preprocess_one_species.nf and wgs_host_depletion.nf.
 * wgs_preprocess_plasmodium.nf still carries its own copy of this; it is the one being run right
 * now and is left to a later pass.
 */
class WgsFilterRefs {

    static final String NO_HOST2 = 'NO_HOST2_FILTER'
    static final String NO_HOST2_CONTIGS = 'NO_HOST2_FILTER_CONTIGS'
    static final String NO_CONTAM = 'NO_CONTAM_FILTER'
    static final String NO_CONTAM_CONTIGS = 'NO_CONTAM_FILTER_CONTIGS'
    static final String NO_RESIDUAL = 'NO_HOST_RESIDUAL_FILTER'
    static final String NO_RESIDUAL_LABELS = 'NO_HOST_RESIDUAL_FILTER_LABELS'

    private static final List<String> BWA_EXTS = ['amb', 'ann', 'bwt', 'pac', 'sa']

    /**
     * @param params    the pipeline params
     * @param refFiles  PlasmodiumResources.resolve(...).files
     * @param fileFn    a closure wrapping nextflow's file(), so this class stays testable
     * @return [host2_fasta:, host2_contigs:, contam_fasta:, contam_contigs:, residual_fasta:,
     *          residual_labels:, errors:] -- paths when the pass is on, sentinels when it is off.
     *          `errors` is empty when everything a switched-on pass needs is present.
     */
    static Map resolve(Map params, Map refFiles, Closure fileFn) {
        def errors = []
        def out = [
            host2_fasta: fileFn(NO_HOST2),
            host2_contigs: fileFn(NO_HOST2_CONTIGS),
            contam_fasta: fileFn(NO_CONTAM),
            contam_contigs: fileFn(NO_CONTAM_CONTIGS),
            residual_fasta: fileFn(NO_RESIDUAL),
            residual_labels: fileFn(NO_RESIDUAL_LABELS),
        ]

        if ("${params.wgs_host2_filter}".toBoolean()) {
            def missing = ['wgs_host2_filter_genome_fasta_fnp', 'wgs_host2_filter_contigs_fnp']
                .findAll { name -> refFiles[name] == null }
            if (missing) {
                errors << ("flags ${missing.collect { name -> '--' + name }.join(', ')} must be specified when " +
                    '--wgs_host2_filter is on; --plasmodium_resource_dir gives them, or pass --wgs_host2_filter false ' +
                    'to run the host1 pass alone')
            }
            else {
                out.host2_fasta = fileFn(refFiles.wgs_host2_filter_genome_fasta_fnp)
                out.host2_contigs = fileFn(refFiles.wgs_host2_filter_contigs_fnp)
                errors += absent([out.host2_fasta, out.host2_contigs], '--wgs_host2_filter')
                errors += missingBwaIndex(out.host2_fasta, '--wgs_host2_filter_genome_fasta_fnp', fileFn)
                errors += missingMmi(out.host2_fasta, '--wgs_host2_filter_genome_fasta_fnp', fileFn)
            }
        }

        // mycoplasma is no longer carried in the host filter genomes, so this is the only pass that removes it
        if ("${params.wgs_contam_filter}".toBoolean()) {
            def missing = ['wgs_contam_filter_genome_fasta_fnp', 'wgs_contam_filter_contigs_fnp']
                .findAll { name -> refFiles[name] == null }
            if (missing) {
                errors << ("flags ${missing.collect { name -> '--' + name }.join(', ')} must be specified when " +
                    '--wgs_contam_filter is on; --plasmodium_resource_dir gives them, or pass --wgs_contam_filter false')
            }
            else {
                out.contam_fasta = fileFn(refFiles.wgs_contam_filter_genome_fasta_fnp)
                out.contam_contigs = fileFn(refFiles.wgs_contam_filter_contigs_fnp)
                errors += absent([out.contam_fasta, out.contam_contigs], '--wgs_contam_filter')
                errors += missingBwaIndex(out.contam_fasta, '--wgs_contam_filter_genome_fasta_fnp', fileFn)
                errors += missingMmi(out.contam_fasta, '--wgs_contam_filter_genome_fasta_fnp', fileFn)
            }
        }

        if ("${params.wgs_host_residual_filter}".toBoolean()) {
            def missing = ['wgs_host_residual_filter_genome_fasta_fnp', 'wgs_host_residual_filter_contig_labels_fnp']
                .findAll { name -> refFiles[name] == null }
            if (missing) {
                errors << ("flags ${missing.collect { name -> '--' + name }.join(', ')} must be specified when " +
                    '--wgs_host_residual_filter is on; --plasmodium_resource_dir gives them, or pass ' +
                    '--wgs_host_residual_filter false')
            }
            else {
                out.residual_fasta = fileFn(refFiles.wgs_host_residual_filter_genome_fasta_fnp)
                out.residual_labels = fileFn(refFiles.wgs_host_residual_filter_contig_labels_fnp)
                // a packaged tree names these but does not ship them: both halves are shipped separately, so
                // make_host_residual_genome.sh joins them after download rather than shipping a third copy
                def gone = [out.residual_fasta, out.residual_labels].findAll { f -> !f.exists() }
                if (gone) {
                    errors << ("the residual-host filter genome is not built yet (${gone.join(', ')}). Build it with " +
                        'make_host_residual_genome.sh --separation <wgs_resources/separation_genome/*.fasta> ' +
                        '--separation-labels <its labels> --host <unmasked host genome, e.g. the reference tree\'s ' +
                        'host/T2T-CHM13v2.0.fasta from the human archive>, or pass --wgs_host_residual_filter false')
                }
                else {
                    errors += missingBwaIndex(out.residual_fasta, '--wgs_host_residual_filter_genome_fasta_fnp', fileFn)
                }
            }
        }

        out.errors = errors
        return out
    }

    private static List absent(List files, String flag) {
        def gone = files.findAll { f -> !f.exists() }
        return gone ? ["${gone.join(', ')} does not exist (${flag} is on)".toString()] : []
    }

    private static List missingBwaIndex(def fasta, String flag, Closure fileFn) {
        return BWA_EXTS
            .findAll { ext -> !fileFn("${fasta}.${ext}").exists() }
            .collect { ext -> "${flag} needs its bwa index (${fasta}.${ext})".toString() }
    }

    private static List missingMmi(def fasta, String flag, Closure fileFn) {
        def mmi = fasta.toString().replaceFirst(/\.(fa|fasta|fna)(\.gz)?$/, '.mmi')
        return fileFn(mmi).exists() ? [] : ["${flag} needs its minimap2 index ${mmi}".toString()]
    }
}
