# nickjhathaway/elucidatornf: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [date]

Initial release of nickjhathaway/elucidatornf, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- `--illumina_extractor_extra_args` for `illumina_clustering.nf`: extra arguments for the extraction (`SeekDeep extractorPairedEnd`, or `extractor` with `--illumina_single_end`), e.g. `--overLapErrorAllowed`
- `--genome_ref_dir` and `--species` for `illumina_clustering.nf`, `illumina_read_qc.nf`, `nanopore_clustering.nf` and `pathweaver_extract_regions.nf`: the genomes, gffs, variant calling genomes, drug resistance positions and read QC host genome from one directory, in place of `--genome_dir`, `--gff_dir`, `--vc_primary_genome`, `--genome_fnp` and the rest, each of which still overrides it. Several species (`--species pf,pv`) for multi-species amplicon panels. `multigene_kmer_extraction.nf` takes its k-mer sets from it too. `assets/plasmodium_genome_refs/build_genome_refs.sh` builds the directory
- `--known_amino_acid_changes_fnp` is now used, it was ignored and only the drug resistance table next to the genome directory was looked for (still the default without `--genome_ref_dir`): now `info/pf_drug_resistant_aaPositions.tsv`, falling back to the unprefixed `info/drug_resistant_aaPositions.tsv` of older genome directories. `none` turns it off
- `--gff_dir` is used by `pathweaver_extract_regions.nf`, which otherwise looks in `info/gff/` next to the genome's directory, and it stops at the start when there's no gff
- `--plasmodium_resource_dir` for `wgs_preprocess_plasmodium.nf`, `plasmodium_species_screen.nf` and `wgs_bam_species_screen.nf`: one directory with every reference file, instead of 10 flags. `assets/plasmodium_wgs_resources/build_resource_dir.sh` builds it (and three zips to share), `setup_resource_dir.sh` in it builds the indexes a download lacks, with `genome_sources.tsv` and `references.bib` crediting each genome's source. Relative paths in `--plasmodium_species_table` are now relative to the table
- `mipwrangler.nf`: molecular inversion probe (MIP) analysis with MIPWrangler's slim pipeline (`mipProcessSample` per sample, `mipPopulationClusteringBatch` per batch of mip families, `mipMergeBatches`), writing a PMO with reads and UMIs per haplotype and read counts by stage; needs a MIPWrangler with these commands
- `mipwrangler.nf`: each sample's task asks for memory by its fastq size (`--mipwrangler_memory_per_fastq_gb`) and passes `mipProcessSample --maxHeldMemoryGb` from it (`--mipwrangler_held_memory_fraction`), so an unexpectedly deep sample drops whole barcode families of its deepest targets instead of running out of memory
- `rnaseq_process_pf.nf` joint quant (`joint_quants/`, on by default with `--rnaseq_joint_quant`): salmon on each sample's host-removed reads with the Pf transcripts plus its PathWeaver contigs (Pf genome as decoys), so contig counts are in the units of `filtered_quants/`. Per sample and run-wide: set totals (with the k-mer sort reads), PathWeaver group and contig counts with nhmmscan domains, and 3D7 gene counts that include the contigs matching a 3D7 gene. Needs `--rnaseq_pf_genome_fnp` (or `pf_genome.fasta[.gz]` in `--rnaseq_ref_files_dir`); the Pf transcripts default to the host2 sequences not in the host2 contigs file, the gene sets to `vsa_gene_sets.tsv` in the reference directory, else `assets/rnaseq_pf3d7_vsa_gene_sets.tsv`, and the HMMs to `hmm_<set>.txt[.gz]` in the reference directory (`--rnaseq_joint_quant_hmms`)
- `--amplicon_samples_keep_file` for `illumina_clustering.nf`, `nanopore_clustering.nf` and `illumina_read_qc.nf`: only process the samples listed (input names or sample key sample/replicate names), like `--wgs_samples_keep_file` and `--pw_samples_file`
- `--download_plasmodium_genomes` for `illumina_clustering.nf`, `nanopore_clustering.nf` and `pathweaver_extract_regions.nf`: download, gunzip and index [plasmodium_genomes](https://github.com/nickjhathaway/plasmodium_genomes) into `--plasmodium_genomes_dir` (default `<outdir>/plasmodium_genomes`) and use it for `--genome_dir`/`--gff_dir` (pathweaver: `--genome_fnp` names the genome, default Pf3D7); an already extracted and indexed directory is reused
- `download_plasmodium_genomes.nf`: just the download/gunzip/index of plasmodium_genomes into `--plasmodium_genomes_dir`, to set up a shared directory once
- `--illumina_single_end` for `illumina_clustering.nf`: one fastq per sample rather than pairs (e.g. SRA runs merged before upload), extracted with `SeekDeep extractor`, whose reports now match `extractorPairedEnd`'s (needs a SeekDeep with that change); `--illumina_clustering_paired_end_length` isn't needed with it
- `--illumina_clustering_paired_end_length` is optional for `illumina_clustering.nf` and `illumina_read_qc.nf`: the read length is guessed from the fastqs (longest read in the first 1000 of each mate). Samples with an outlier read length are excluded, and a mix of read lengths (e.g. 2x150 and 2x200) stops the run with a list of the samples of each length to run as separate projects, as a target's overlap status can differ between them (`--illumina_read_length_outlier_frac`, `--illumina_read_length_tolerance`). Per sample lengths go to `meta/readLengths.tsv` and warnings to `readLengthWarnings.txt`
- `illumina_clustering.nf` and `nanopore_clustering.nf` stop before extraction when a sample isn't in `--meta_fnp` (or the file has no `sample` column or repeats a sample), rather than failing in population clustering

- `--nanopore_merge_same_sample_inputs` for `nanopore_clustering.nf`: input files that get the same sample name are merged into one before extraction (`MERGE_NANOPORE_SAMPLE_INPUTS`, `samtools merge` for bams) rather than stopping the run, e.g. a dorado demux of a flow cell whose MinKNOW run was restarted, which has a folder and file per run for each barcode
- `--nanopore_trim_primers_fnp` for `nanopore_clustering.nf`: trim the reads of the amplified targets (`--primers_fnp`) to one or more regions per target, each marked off by its own primers
- `nanopore_clustering.nf` no longer guesses `--primerWithinStart` from the input (`AMPLICON_CLUSTER_AUTO_SEEKDEEP_FLAG_GENERATOR`, still used for Illumina), reads are cut to their target before the primers are looked for so it isn't needed; `--nanopore_extractor_primer_within_start` still sets it. There's no `extractionReports/outSeekDeepExtractorFlags.txt` for nanopore runs anymore
- `pathweaver_extract_regions.nf` runs PathWeaver `BamExtractPathwaysFromRegion` with `--ignoreFailedTrim`: a region whose contigs don't all span it keeps the spanning ones in `final/` and writes the rest to `partial/`, instead of sending the whole region to `partial/`. With a PathWeaver whose coverage re-estimate uses all contigs by default (`--doNotReEstimateCoverageWithAllContigs` turns that off), this matches the settings that scored best on the 8 targeted panels

- `illumina_clustering.nf` and `illumina_read_qc.nf` search `--input_fastq_dir` recursively by default, like `nanopore_clustering.nf` (`--illumina_input_recursive false` for only the top level)

### `Fixed`

- the drug resistance tables ship as `info/pf_drug_resistant_aaPositions.*`: they are *P. falciparum* only, and the genome reference directory now carries every species
- the packaged host filter genomes no longer carry `_mycoplasma` in their names, because mycoplasma was moved out of them into the contaminant filter, which is the only pass that removes it now

- `illumina_clustering.nf` and `illumina_read_qc.nf` say when no fastqs were found in `--input_fastq_dir` and why (none there, not named as pairs, only in subdirectories that weren't searched, or none in `--amplicon_samples_keep_file`), rather than that the read length couldn't be guessed
- The extractor flag guessing (`AMPLICON_CLUSTER_AUTO_SEEKDEEP_FLAG_GENERATOR`) only looks at the input files the run processes (kept samples, properly paired/named files), so other files in `--input_fastq_dir`, e.g. single end fastqs, no longer make it fail
- Resetting `--outdir` no longer fails with `DirectoryNotEmptyException` when it's on NFS, and leaves the execution trace of the run in progress in `pipeline_info` instead of deleting it

### `Dependencies`

### `Deprecated`
