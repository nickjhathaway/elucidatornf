/**
 * The optional passes of the WGS filter chain -- the second host genome, the reagent
 * contaminant/mycoplasma filter and residual-host removal -- resolved to either a reference file or
 * the sentinel name the subworkflows check for.
 *
 * Each pass is on unless its --wgs_*_filter flag is off, and then its reference files are required.
 * A CLI --flag arrives as a string, so every flag is compared on its rendered value, never on
 * truthiness ("false" is a non-empty string and would otherwise read as true.)
 *
 * Used by all three WGS entries -- wgs_preprocess_plasmodium.nf, wgs_preprocess_one_species.nf and
 * wgs_host_depletion.nf -- so the three run the same passes on the same flags. Their defaults are in
 * conf/params/wgs_common.config; host2 is off by default and the reference tree no longer ships one.
 */
class WgsFilterRefs {

    static final String NO_HOST2 = 'NO_HOST2_FILTER'
    static final String NO_HOST2_CONTIGS = 'NO_HOST2_FILTER_CONTIGS'
    static final String NO_CONTAM = 'NO_CONTAM_FILTER'
    static final String NO_CONTAM_CONTIGS = 'NO_CONTAM_FILTER_CONTIGS'
    static final String NO_RESIDUAL = 'NO_HOST_RESIDUAL_FILTER'
    static final String NO_RESIDUAL_LABELS = 'NO_HOST_RESIDUAL_FILTER_LABELS'

    /** The reference params of the host filter and of the passes that are on */
    static List<String> wanted(Map params) {
        def names = ['wgs_host1_filter_genome_fasta_fnp', 'wgs_host1_filter_contigs_fnp']
        if (isOn(params.wgs_host2_filter)) {
            names += ['wgs_host2_filter_genome_fasta_fnp', 'wgs_host2_filter_contigs_fnp']
        }
        // mycoplasma is not in the host filter genomes, so this is the only pass that removes it
        if (isOn(params.wgs_contam_filter)) {
            names += ['wgs_contam_filter_genome_fasta_fnp', 'wgs_contam_filter_contigs_fnp']
        }
        if (isOn(params.wgs_host_residual_filter)) {
            names += ['wgs_host_residual_filter_genome_fasta_fnp', 'wgs_host_residual_filter_contig_labels_fnp']
        }
        return names
    }

    /**
     * @param refFiles  PlasmodiumResources.resolve(params, wanted(params) + ..., fileFn).files, whose errors
     *                  the workflow has already reported: a file here exists and has its indexes
     * @param fileFn    a closure wrapping nextflow's file(), so this class stays testable
     * @return [host2_fasta:, host2_contigs:, contam_fasta:, contam_contigs:, residual_fasta:,
     *          residual_labels:] -- paths when the pass is on, sentinels when it is off
     */
    static Map resolve(Map params, Map refFiles, Closure fileFn) {
        def pick = { flag, String param, String sentinel -> fileFn(isOn(flag) ? refFiles[param] : sentinel) }
        return [
            host2_fasta: pick(params.wgs_host2_filter, 'wgs_host2_filter_genome_fasta_fnp', NO_HOST2),
            host2_contigs: pick(params.wgs_host2_filter, 'wgs_host2_filter_contigs_fnp', NO_HOST2_CONTIGS),
            contam_fasta: pick(params.wgs_contam_filter, 'wgs_contam_filter_genome_fasta_fnp', NO_CONTAM),
            contam_contigs: pick(params.wgs_contam_filter, 'wgs_contam_filter_contigs_fnp', NO_CONTAM_CONTIGS),
            residual_fasta: pick(params.wgs_host_residual_filter, 'wgs_host_residual_filter_genome_fasta_fnp', NO_RESIDUAL),
            residual_labels: pick(params.wgs_host_residual_filter, 'wgs_host_residual_filter_contig_labels_fnp', NO_RESIDUAL_LABELS),
        ]
    }

    private static boolean isOn(def flag) {
        return "${flag}".toBoolean()
    }
}
