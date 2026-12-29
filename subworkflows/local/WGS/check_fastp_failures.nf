#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

/*
    FASTP_TRIM drops a sample fastp fails on, so that one bad file doesn't stop the others. This lists those samples in
    <pub_dir>/<date>_failed_fastp_samples.txt, and is an error when no sample is left, otherwise a warning. The list is
    dated because batches can share an output directory.
*/

workflow CHECK_FASTP_FAILURES {
    take:
    samples     // sample names given to FASTP_TRIM
    trimmed     // sample names it trimmed
    pub_dir     // a string

    main:
    samples
        .map { sid -> tuple(sid, true) }
        .join(trimmed.map { sid -> tuple(sid, true) }, remainder: true)
        .toList()
        .map { rows -> [total: rows.size(), failed: rows.findAll { row -> row[2] == null }.collect { row -> row[0] as String }.sort()] }
        .filter { res -> res.failed }
        .subscribe { res ->
            def list = file("${pub_dir}/${new Date().format('yyyy-MM-dd_HH-mm')}_failed_fastp_samples.txt")
            // appended to, for two batches that get here in the same minute
            list.append(res.failed.collect { sid -> "${sid}\n" }.join(''))
            def names = res.failed.take(10).join(', ') + (res.failed.size() > 10 ? ', ...' : '')
            if (res.failed.size() == res.total) {
                error "fastp failed for ${res.total == 1 ? 'the only sample' : "all ${res.total} samples"}, so there are no results: ${names}\n" +
                    "They are listed in ${list}. fastp's own message is in .command.err in the work directory of each FASTP_TRIM task. " +
                    "-resume tries them again."
            }
            log.warn "fastp failed for ${res.failed.size()} of ${res.total} samples, which have no results (listed in ${list}): " +
                "${names}. -resume tries them again."
        }
}
