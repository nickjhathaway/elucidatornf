#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include { MIPWRANGLER } from './subworkflows/local/MIPWrangler/MIPWrangler.nf'

workflow {

main:

    //
    // Required params (for presence / non-blank checks only)
    //
    def required_params = [
        input_fastq_dir          : '--input_fastq_dir',
        mipwrangler_mip_arms_fnp : '--mipwrangler_mip_arms_fnp',
        outdir                   : '--outdir',
    ]
    def missing = required_params.findAll { key, _flag ->
        if (params[key] == null) return true
        def s = params[key].toString().trim()
        return s == ""
    }
    if (!missing.isEmpty()) {
        def missing_list = missing.collect { it -> it.value }.join('\n  ')
        error """
Input validation failed:

  Missing required parameters or blank values:
  ${missing_list}

Please provide non-empty values and re-run.
"""
    }

    MIPWRANGLER(
        params.input_fastq_dir,
        params.mipwrangler_mip_arms_fnp,
        params.meta_fnp ?: params.empty_file_fnp,
        params.outdir
    )
}
