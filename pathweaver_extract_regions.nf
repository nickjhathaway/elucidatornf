#!/usr/bin/env nextflow
nextflow.enable.dsl = 2


include { SETUP_PLASMODIUM_GENOMES } from './subworkflows/local/plasmodium_genomes.nf'
include { PATHWEAVER_EXTRACT_REGIONS_FULL } from './subworkflows/local/PathWeaver/PathWeaver_Extract_Regions_Pop_Cluster.nf'
include { PATHWEAVER_EXTRACT_REGIONS_WITH_PRIMERS_FULL } from './subworkflows/local/PathWeaver/PathWeaver_Extract_Regions_Pop_Cluster.nf'
include { PATHWEAVER_EXTRACT_REGIONS_WITH_SEQS_TABLE_FULL } from './subworkflows/local/PathWeaver/PathWeaver_Extract_Regions_Pop_Cluster.nf'
include { PATHWEAVER_EXTRACT_REGIONS_WITH_GENE_IDS_FULL } from './subworkflows/local/PathWeaver/PathWeaver_Extract_Regions_Pop_Cluster.nf'



workflow {

main:
    // Validate inputs
    def download_genomes = PlasmodiumGenomes.enabled(params)
    if (params.bams_dir == null  || (params.genome_fnp == null && !params.genome_ref_dir && !download_genomes) || params.outdir == null) {
        error "flags '--bams_dir', '--genome_ref_dir' with '--species' (or '--genome_fnp', or '--download_plasmodium_genomes'), and '--outdir' must be specified!"
    }
    if (download_genomes && params.genome_ref_dir) {
        error "give one of --genome_ref_dir and --download_plasmodium_genomes, not both"
    }
    // checked before --pw_overwrite_dir clears anything, the downloaded genomes are checked once they're there
    if (!download_genomes) {
        def ref_errors = GenomeRefs.resolveSingleGenome(params).errors
        if (ref_errors) {
            error "Problems with the reference genome:\n  - " + ref_errors.join("\n  - ")
        }
    }

    sample_file = params.pw_samples_file
    if (params.pw_samples_file == null){
        sample_file = file(params.empty_file_fnp)
    }

    // Create output directory if not exists and overwrite if it does
    def results_dir_obj = file(params.outdir)
    if (params.pw_overwrite_dir && results_dir_obj.exists()){
        // keep genomes downloaded into the output directory
        OutputDir.clear(results_dir_obj, download_genomes ? PlasmodiumGenomes.rootDir(params) : null, params.trace_timestamp, [workflow.launchDir, workflow.workDir])
    } else if (file("${results_dir_obj}/pipeline_info").exists()){
        //if the output does exist and are not overwirte, do remove the pipeline run info so the new run time info is logged
        // only the earlier runs' files, nextflow already has this run's trace open in it (on NFS deleting it leaves a
        // .nfs placeholder that stops pipeline_info from being removed)
        OutputDir.clear(file("${results_dir_obj}/pipeline_info"), null, params.trace_timestamp)
        //since the sub regions can change based on the input, have to delete the sub region 
        sub_region_info_dir = file("${results_dir_obj}/PathWeaverResults/subVarRegions")
        if(sub_region_info_dir.exists()){
            sub_region_info_dir.deleteDir()
        }
    }

    results_dir_obj.mkdirs()

    if(params.primers_fnp == null && params.pw_bed_fnp == null && params.pw_seqs_table == null && params.pw_gene_ids == null){
        error "at least one of the following flags '--primers_fnp' , '--pw_seqs_table', '--pw_gene_ids' or '--pw_bed_fnp' must be specified!"
    }

    def genomes_ready = channel.value(true)
    if (download_genomes) {
        SETUP_PLASMODIUM_GENOMES(PlasmodiumGenomes.rootDir(params), params.plasmodium_genomes_version)
        genomes_ready = SETUP_PLASMODIUM_GENOMES.out.ready
    }
    // the genome, its gff and drug resistance positions, after the download so its files are there (see lib/GenomeRefs.groovy)
    def genome_refs = GenomeRefs.resolveSingleGenome(params)
    if (genome_refs.errors) {
        error "Problems with the reference genome:\n  - " + genome_refs.errors.join("\n  - ")
    }
    log.info "References:\n${GenomeRefs.describe(genome_refs, ["genome_fnp", "gff_fnp", "selected_genomes"] + (params.do_variant_calling ? ["known_aa_changes_fnp"] : []))}"

    if( params.primers_fnp != null){
        PATHWEAVER_EXTRACT_REGIONS_WITH_PRIMERS_FULL(sample_file, params.bams_dir, params.primers_fnp, genome_refs, params.outdir, params.meta_fnp, genomes_ready)
    } else if (params.pw_bed_fnp != null){
        PATHWEAVER_EXTRACT_REGIONS_FULL(sample_file, params.bams_dir, params.pw_bed_fnp, genome_refs, params.outdir, params.meta_fnp, genomes_ready)
    } else if (params.pw_gene_ids != null){
        PATHWEAVER_EXTRACT_REGIONS_WITH_GENE_IDS_FULL(sample_file, params.bams_dir, params.pw_gene_ids, genome_refs, params.outdir, params.meta_fnp, genomes_ready)
    } else if (params.pw_seqs_table != null){
        if (params.pw_seqs_table_seqs_col == null  || params.pw_seqs_table_name_col == null || params.pw_seqs_table_target_col == null) {
            error "flags '--pw_seqs_table_seqs_col', '--pw_seqs_table_name_col', and '--pw_seqs_table_target_col' must be specified if supplying '--pw_seqs_table'!"
        }
        PATHWEAVER_EXTRACT_REGIONS_WITH_SEQS_TABLE_FULL(
            sample_file,
            params.bams_dir,
            params.pw_seqs_table,
            params.pw_seqs_table_seqs_col,
            params.pw_seqs_table_name_col,
            params.pw_seqs_table_target_col,
            genome_refs,
            params.outdir,
            params.meta_fnp,
            genomes_ready)
    }
}

