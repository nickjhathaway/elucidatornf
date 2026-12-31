# nickjhathaway/elucidatornf: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [date]

### MIPWrangler: a run in which nothing passed is an error

- **`mipwrangler.nf` stops with an error when no read pair of any sample passed**, with the reasons pairs were dropped. MIPWrangler
  finishes normally in that case, so an arms file for another panel, or one with reversed ligation arms, gave a successful run with
  empty results. Samples with no passing pairs in an otherwise good run are listed in a warning.

### Reference tree: ready to publish

- **`LICENSES.md` lists the terms of every outside source in the tree**, and is in the `core` archive. CC BY 4.0 covers our own work only;
  data from other groups stays under the terms of its sources.
- **`multigene_kmer_extraction.nf` takes the k-mer sets from the directory `manifest.tsv` names** in `--genome_ref_dir`, and names the
  archive to unpack when there are none. The directory needs a `manifest.tsv`, which `setup_reference_tree.sh` writes.
- **Ten params that no workflow read are gone from the tree's manifests**: `plasmodium_genomes_table`, `pf_drug_resistant_positions_fnp`,
  `pf_vqsr_resources_dir`, `host_gap_regions_fnp`, `host_unmasked_grch38_fasta_fnp`, `host_unmasked_t2t_fasta_fnp`, `hmm_vars_intron1`,
  `hmm_vars_protein`, `hmm_vars_subdomains` and `hmm_vars_subdomains_protein`. The files are still there, listed in its README. A tree
  that still has those rows is refused, so update its `manifests/` and run `setup_reference_tree.sh` again.
- **`build_reference_indexes.py` builds the salmon index in `rnaseq_resources/`**, where the workflow looks. It failed, on a path from
  before the RNA-seq files moved there.
- `setup_reference_tree.sh` no longer stops on a salmon index that was built after downloading, and no message points to index
  archives, which aren't published.
- **The RNA-seq second host filter's minimap2 index (`rnaseq_resources/host2_genome.mmi`) uses the short read preset**, like every other
  index of the tree. It had minimap2's default k-mer size, so `setup_reference_tree.sh` stopped on the one it built itself. In two test
  samples the pairs kept changed by 0.05% and not at all.

### RNA-seq: reads the contaminant filter removed

- **`rnaseq_summary.tsv.gz` has `contam_filtered_reads` and `contam_filtered_pct`**, `NA` with `--rnaseq_contam_filter false`. These reads
  were counted in `non_host_reads`, which now leaves them out, so it is lower than in earlier runs with the filter on. No other column changes.
  Samples kept from an earlier run in the same `--outdir` still have the old `non_host_reads` and no value in the new columns.
- **`<sample>_totalReadCounts.tsv.gz` and `<sample>_filteredByChrom.tsv.gz` have the host passes again.** The contaminant filter's tables
  were published under the same names and replaced them.

### Contaminant filter: a library sequence of PRJNA679547

- **The contaminant filter genome has four more contigs, `Synthetic_construct_PRJNA679547_1` to `_4`**, a 132-base sequence of unknown
  origin that is up to 6% of the read pairs in 50 of that project's 56 RNA-seq runs and assembled into false `etramps` and
  `acylCoAsynthetase` contigs. Runs without it are unchanged.

### WGS host depletion: dated run files

- **`wgs_host_depletion.nf`'s run summary and sample name key start with the run's date**, `<date>_host_depletion_summary.tsv.gz` and
  `<date>_sample_name_key.tsv`. A later batch in the same `--outdir` used to replace them, and its summary only has the samples it ran.

### Reference files: only what a run needs, and errors that say what to do

- **The WGS and species screen workflows check only the reference files their run uses.** `--plasmodium_resource_dir` used to have
  to be complete: a missing RNA-seq file or a deleted human genome stopped a WGS run, a flag could not stand in for a missing file,
  and turning a filter off did not excuse its files. The species screens now need only the `wgs` archive.
- **A missing file is reported with the archive to unpack**, the flags that replace it and, for an optional filter, how to turn it
  off, in the WGS, species screen, RNA-seq, amplicon and PathWeaver workflows.
- **A path given by flag has to exist, and a genome has to have its indexes**, before anything runs.
  `wgs_preprocess_one_species.nf` and `wgs_host_depletion.nf` did not check the host1 or final genome, so the run failed in a
  mapping task instead. A genome given without its contig list, or the reverse, is refused.
- **`--rnaseq_salmon_index` naming a path that is not there is an error** rather than a reason to build a new index.
- **An `--input_fastq_dir` that does not exist or has no fastq pairs is an error** in the WGS, species screen and RNA-seq workflows,
  and so is a `--bam_screen_input` without BAMs. Those runs used to do nothing and exit 0.

### WGS: samples fastp fails on, and the host depletion summary

- **A run in which fastp fails on every sample is an error**, in `wgs_preprocess_plasmodium.nf`, `wgs_preprocess_one_species.nf` and
  `plasmodium_species_screen.nf`. It used to exit 0 with no results. All three now list the failed
  samples in the dated `<date>_failed_fastp_samples.txt`, which only the one-species entry wrote before.
- **`-resume` tries those samples again.** The failed task used to exit 0 on its last attempt, so it was cached as done.
- **`wgs_host_depletion.nf`'s `host_depletion_summary.tsv.gz` has the reads removed by the contaminant and residual-host filters**, which
  were missing, and `input_reads` is counted before the contaminant filter rather than after it, so the filtered and
  kept reads add up to the input.

### WGS: libraries split over lanes, and one filter chain for all three entries

- **`--wgs_merge_same_sample_inputs`** (default `false`) concatenates the read pairs that get the same
  sample name into one pair before the filter chain, for a library sequenced over several lanes.
  `channel.fromFilePairs` keys a pair on its file name up to the `R1`/`R2` token, which carries the lane
  and the sample index too (`TC5-1k_S14_L001`, `TC5-1k_S12_L002`), so until now each lane ran as its own
  sample at half the depth -- quietly, since a key without exactly two files is dropped and nothing ever
  collided. **`--wgs_sample_name_strip_regex`** (default `_S\d+_L\d{3}$`, the bcl-convert suffix) comes
  off that key before the keep file and the rename key are applied, so both are written in sample names
  rather than file names. gzip members concatenate as they are, so the merge is a copy.
  `--wgs_rename_tsv` could not have done this: `SampleRename` rejects duplicate new names, and nothing
  regrouped after the rename, so two lanes would have raced on one sample's outputs.
- **`wgs_preprocess_one_species.nf` and `wgs_host_depletion.nf` now run the same filter chain as
  `wgs_preprocess_plasmodium.nf`**: the reagent contaminant/mycoplasma filter (minimap2 before the host
  passes, bwa after them) and residual-host removal, with `--wgs_host2_filter`, `--wgs_contam_filter` and
  `--wgs_host_residual_filter` all honoured. They had been left on host1 + host2 only. Their per-pass
  count tables are now the variable-length `COMBINE_FILTER_COUNT_TABLES`, so every pass that ran appears
  with its own `filter` value rather than a fixed four.
- **Two `conf/base.config` selectors were qualified to the plasmodium entry and are now general.**
  `CONTAM_FILT_MAP_MINIMAP2`'s carried `ext.args = '-s 140'`, which is not a resource but the score
  threshold that keeps human reads out of the contaminant bin (at minimap2's default `-s 40` about 90% of
  what it took from two field samples was human), so the other entries' contaminant pass would have run
  wide open. `HOST2_FILT_MAP_MINIMAP2`'s 16 GB is the size of the combined GRCh38 index every entry now
  loads, so the general block carries it and the override is gone.
- `lib/WgsFilterRefs.groovy` resolves the three optional passes to a reference file or the sentinel the
  subworkflows check for, in place of a copy of that validation per entry script.
  `wgs_preprocess_plasmodium.nf` still has its own copy, left alone while it is mid-run.
- **Correction:** `wgs_host_depletion.nf`'s surviving reads were documented as byte identical to the
  input including the name. Sequence and quality are identical, but the **header comment is dropped** --
  every pass goes through a bam and SAM's QNAME stops at the first whitespace, so
  `@ERR1008803.1 MS2_16765:1:1103:18321:6500#1/1` comes back as `@ERR1008803.1`. Measured over 4000
  pairs; the absolute host passes already did this, so the residual pass adds nothing new.
- `WRITE_SAMPLE_NAME_KEY`'s stub now writes the real table rather than a bare header -- it is built in
  groovy, not by a tool -- so a stub run can be checked against it. With merging on the key has one row
  per input pair, recording which lanes went into which sample.

### Reference files: one tree instead of three packages

- The three reference packages now fill **one directory**, which both `--genome_ref_dir` and
  `--plasmodium_resource_dir` point at: the parasite genomes, HMMs and k-mer sets at the root, the host
  and reagent-contaminant filters beside them, and `wgs_resources/` and `rnaseq_resources/` for what is
  only one workflow's. Its `manifest.tsv` is the master list -- `param<TAB>path<TAB>archive`, **every
  path relative to the root** -- generated from one `manifests/<archive>.tsv` per archive.
- **20.4 GB of the 88 was duplication**, every byte verified identical: host1 with its bwa and minimap2
  indexes and the contaminant filter shipped in two packages (20 GB), the six `final_refs/` FASTAs were
  the core package's `genomes/` (173 MB), and the RNA-seq package re-shipped the core HMMs and k-mer
  tables (252 MB). The tree is 66 GB, and a parasite-only download is **about 1 GB against 11**.
- Five archives fill the tree -- `core`, `host_filter`, `human`, `wgs`, `rnaseq` -- each a zip whose top
  directory is the root's own name, so unzipping any subset in one parent assembles it, with no two zips
  holding the same path. Each also has an `<archive>_indexes.zip` of its bwa, minimap2 and salmon
  indexes, which `setup_reference_tree.sh` can build instead. The master manifest is not shipped: the
  setup script builds it from whichever `manifests/*.tsv` were unpacked, so it describes exactly what is
  there. A param whose file is not there is reported with the archive that carries it.
- **The RNA-seq workflows no longer look for files by expected name.** `host1_genome.fasta`,
  `hmm_<set>.txt` and `vsa_gene_sets.tsv` are gone as lookups: every input comes from a manifest row, so
  files keep the descriptive names they were built with and swapping one is a manifest edit.
- `final_refs/` is gone -- the six references were `genomes/`, byte for byte, so `final_refs.tsv` is now
  a selection and their bwa indexes sit beside the FASTAs. `pf_genome.fasta.gz` is gone too: the joint
  quant reads contig names only up to the first space, so `genomes/Pf3D7.fasta` serves.
- `setup_genome_refs.sh` and `setup_resource_dir.sh` are one `setup_reference_tree.sh`;
  `build_resource_dir.sh` is `build_wgs_resources.sh`; the three builders share
  `assets/reference_setup/build_common.sh`.
- The curated genomes, filter genomes and separation genome are built from a frozen snapshot of the
  bytes v1 ships rather than re-derived, so a rebuild reproduces v1 or fails loudly. Fixed in passing:
  `build_genome_refs.sh` redirected only the masked FASTA and always took the GFF from the unmasked
  source, so seven annotations did not match their genomes (the re-oriented organelles worst of all),
  and `reference_artifacts.tsv` matched the RNA-seq hosts with a glob that caught only host2, silently
  skipping host1's bwa and minimap2 indexes.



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
