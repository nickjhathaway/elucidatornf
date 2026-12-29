# Tests

Two runners, split by what they test:

- **nf-test** for anything Nextflow: processes, subworkflows and whole entry workflows. Every test
  lives in this directory — `nf-test.config` sets `testsDir "tests"`, and widening that makes
  nf-test run any copy of this repo that happens to sit inside the tree.
- **pytest** for the parts that are not Nextflow: `assets/reference_setup/` (the index builder and
  `make_salmon_gentrome.sh`).

`tests/nextflow.config` is loaded for every nf-test test and caps each one at 4 cpus / 8 GB / 1 h,
since `conf/modules.config` asks for 16-24 GB for mapping and indexing that a test of a few thousand
reads never needs.

The nf-core utility subworkflows under `subworkflows/nf-core/` carry their own vendored tests. Those
are not run from here: they test nf-core's code, they are replaced wholesale when those subworkflows
are updated, and they live beside the subworkflow rather than in this directory.

## Fixtures

`tests/fixtures/` holds the smallest inputs a `-stub` run will accept: two fastq pairs and a
resource directory with two host filter genomes, a contaminant and a residual-host filter genome,
placeholder bwa and minimap2 indexes, a species
table and the `manifest.tsv` and `md5sum.txt` the resolver reads. None of it is real sequence or a
real index - a stub never reads its inputs, so the files only have to exist, be non-empty and be
named the way the resolvers and the fastq pairing expect. About 55 files, a few KB in all.

`fastq_unreadable/` is the exception: `samp_bad`'s files are cut short, and FASTP_TRIM's stub does read its inputs, so that a test can
see what happens to a sample fastp fails on.

`resource_dir_wgs_archive_only/` is a reference tree where only the `wgs` archive was unpacked, for the errors that name a missing
archive. `resource_dir_files_gone/` is only a manifest, for files that are listed but not there.

`tests/fixtures/make_fixture.sh` rebuilds the whole directory from nothing, so what each file is for
is readable rather than being bytes nobody can account for. It is `fixtures/` and not `data/`
because the repo's `.gitignore` excludes every directory named `data/`.

The species table spells the species `Pf` while the workflows are given `pf`: the lookup ignores
case, and a fixture that always agreed with the flag would not show that.

## Stub runs

Every process the WGS and RNA-seq paths use has a `stub:` block, so each of those pipelines can be
dry-run end to end without a container or a real reference:

```bash
nextflow run wgs_host_depletion.nf -stub --input_fastq_dir fq/ --outdir out --plasmodium_resource_dir refs/
```

A stub writes its declared outputs and nothing else - `touch` for plain files, `echo | gzip >` for
gzipped ones. Two stubs write real content because a *workflow body* parses the file rather than a
process: `SYNC_PAIRED_FASTQS` (its pairing table) and the species screen's calls tables (`sample`,
`primary`, `present`, read with `splitCsv`). The species screen stub calls the species `pf`; any
spelling of it matches a resource directory's `final_refs.tsv`, since the species lookup ignores
case.

Still missing stubs: the amplicon, PathWeaver and genome-indexing modules, about 40 module files.
