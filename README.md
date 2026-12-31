# nickjhathaway/elucidatornf

## Introduction

**nickjhathaway/elucidatornf** is a collection of Nextflow workflows that stream
together tools from [SeekDeep](https://github.com/bailey-lab/SeekDeep),
[PathWeaver](https://github.com/bailey-lab/PathWeaver), and
[elucidator](https://github.com/nickjhathaway/elucidator) for amplicon
clustering, targeted assembly, and *P. falciparum* WGS/RNA-seq preprocessing.

This is a **multi-workflow project**: there is no single default pipeline.
Each analysis is its own entry script in the repository root — run the one you
need directly. `main.nf` is only a helper that lists the available workflows
(`nextflow run main.nf` prints the list below; it does not run an analysis).

| Entry script | What it does |
| --- | --- |
| `illumina_clustering.nf` | Illumina amplicon clustering (SeekDeep) |
| `illumina_read_qc.nf` | Illumina amplicon read QC only, what every read pair is and where unexpected products came from |
| `nanopore_clustering.nf` | Nanopore amplicon clustering (SeekDeep) |
| `mipwrangler.nf` | Molecular inversion probe (MIP) analysis (MIPWrangler), writes a PMO |
| `pathweaver_extract_regions.nf` | PathWeaver targeted region extraction + population clustering |
| `multigene_kmer_extraction.nf` | Sort reads into gene/gene-family sets by unique k-mers, optionally PathWeaver-assemble chosen sets (cached by input md5) |
| `wgs_preprocess_one_species.nf` | WGS read preprocessing / host filtering, mapped to the one species `--species` names |
| `wgs_preprocess_plasmodium.nf` | The same, but each sample is screened and each species it holds is mapped to its own reference, co-infections included |
| `wgs_host_depletion.nf` | Host read removal only, for submitting otherwise-raw reads (any species) |
| `plasmodium_species_screen.nf` | Which *Plasmodium* species a sample holds, from fastqs, without mapping anything |
| `wgs_bam_species_screen.nf` | The same screen over bams you already have (`--bam_screen_input`) |
| `rnaseq_process_pf.nf` | RNA-seq processing + deconvolution (*P. falciparum*) |
| `index_genomes.nf` | Build indexes for a directory of genomes |
| `download_plasmodium_genomes.nf` | Download and index the [plasmodium_genomes](https://github.com/nickjhathaway/plasmodium_genomes) references |

## Usage

> [!NOTE]
> If you are new to Nextflow, see [this page](https://nf-co.re/docs/usage/installation)
> on how to set up Nextflow.

> [!WARNING]
> On Nextflow 26.04+ (strict syntax / parser v2), parameters given on the CLI are
> always strings. In practice the only thing to watch is **booleans**: to turn a
> flag *on*, pass it bare (e.g. `--do_variant_calling`); to turn it *off*, simply
> **omit it** — do not pass `--do_variant_calling false` (the string `"false"` is
> truthy and would still enable it). For fully typed inputs, use a
> [`-params-file`](https://www.nextflow.io/docs/latest/cli.html#run) (YAML/JSON).

### Common options

These apply to every workflow:

- `--outdir <dir>` — output directory (**required** by all but `index_genomes.nf` and
  `download_plasmodium_genomes.nf`).
- `-profile <docker/singularity/apptainer/...>` — container engine / institutional profile.
- Resources (see [`conf/params/global.config`](conf/params/global.config)):
  `--max_task_cpus` / `--max_task_memory` / `--max_task_time` cap a single task;
  `--max_executor_cpus` / `--max_executor_memory` cap the whole-run pool;
  both are clamped to the detected machine. `--max_retry` sets automatic retries.

The amplicon workflows (`illumina`, `nanopore`) and `pathweaver` share an optional
**variant-calling** stage (see [`conf/params/variant_calling.config`](conf/params/variant_calling.config)):

- `--do_variant_calling` — enable variant calling (off by default).
- `--vc_primary_genome <name>` (from `--species` with [`--genome_ref_dir`](#reference-genomes-from-one-directory)),
  `--known_amino_acid_changes_fnp <tsv>` (drug resistance positions), `--meta_fnp <tsv>`, `--variant_calling_ncpus <n>`,
  `--vc_variant_frequency_cut_off`, `--vc_variant_occurrence_cut_off`,
  `--meta_fields_to_calc_pop_diffs`, `--vc_extra_args "..."`.
- Variants are called per target inside population clustering (`processClusters`,
  PathWeaver `runProcessClustersOnRecon`), so the population clustering PMO has each
  haplotype's variant calls, and `COMBINE_VARIANT_CALLS` makes the reports across targets
  (`variantCalls/reports`) from those calls. `--vc_extra_args` goes to that reports step,
  `--variant_calling_ncpus` is its threads.

#### Reference genomes from one directory

`--genome_ref_dir <dir> --species <species>` gives the amplicon workflows (`illumina`, `illumina_read_qc`, `nanopore`)
and `pathweaver` everything they need from the genomes, instead of a flag for each piece. The directory is laid out like
[`assets/plasmodium_genome_refs`](assets/plasmodium_genome_refs/README.md): its `genomes.tsv` lists the genomes of each species,
which one is its primary genome, and its drug resistance table. Run its `setup_reference_tree.sh` once to build the indexes,
or [`assets/reference_setup`](assets/reference_setup/README.md) to plan and build the missing indexes of every reference
package in one go, which is what a download of the published, index-free packages needs.

`--species` is `pf`, `pv`, `pm`, `poc`, `pow` or `pk`, or several for a multi-species amplicon panel with the main one first
(`--species pf,pv`). Only the genomes of those species are used. Any of these flags still overrides what the directory gives:

| Flag | With `--genome_ref_dir` and `--species` |
| --- | --- |
| `--genome_dir`, `--gff_dir` | `genomes/` and `info/gff/`, only the genomes of the species. A `--genome_dir` of your own uses every genome in it |
| `--vc_primary_genome` | the primary genome of the first species (`Pf3D7`, `PvP01`, `PmUG01`, `Poc221`, `Pow222`, `PkH`) |
| `--vc_other_genomes` | the primary genomes of the other species |
| `--known_amino_acid_changes_fnp` | the drug resistance positions of the first of those genomes that has a table (only Pf does). `none` goes without |
| `--illumina_read_qc_primary_genome` | the variant calling genome |
| `--illumina_read_qc_host_genome_fnp` | `host/GRCh38.p14.fasta`, if the human genome was downloaded and indexed. `none` goes without |
| `--genome_fnp` (`pathweaver`) | the primary genome of the species, which has to be a single one. Also takes the name of another genome in the directory, e.g. `PfDd2`. It has to be the genome the BAMs are aligned to |
| `--mke_kmer_set_dir` (`multigene_kmer_extraction`) | `kmer_sets/multigene` (*P. falciparum*), `--species` isn't needed |

What was picked, and which flag it came from, is written to the log at the start of the run. Without `--genome_ref_dir`,
`info/pf_drug_resistant_aaPositions.tsv` next to the genome directory is still used when there is one.

```bash
nextflow run elucidatornf/nanopore_clustering.nf \
      --input_fastq_dir fastq/ \
      --primers_fnp primers.tsv \
      --genome_ref_dir /tank/data/plasmodium/plasmodium_refs/v1 \
      --species pf \
      --do_variant_calling \
      --outdir analysis_nanopore \
      -profile docker
```

#### Downloading the Plasmodium genomes

The amplicon workflows (`illumina`, `nanopore`) and `pathweaver` can fetch their reference
genomes from [plasmodium_genomes](https://github.com/nickjhathaway/plasmodium_genomes) with
`--download_plasmodium_genomes`: the repo is downloaded, gunzipped and indexed
(`elucidator bioIndexGenomes`), and `--genome_dir` / `--gff_dir` point at its `genomes/` and
`info/gff/` (its `info/pf_drug_resistant_aaPositions.tsv` is picked up for variant calling). For
`pathweaver`, `--genome_fnp` is then just the name of the genome to use (e.g. `--genome_fnp PvP01`),
default `Pf3D7`.

- `--plasmodium_genomes_dir <dir>` — where to put them, default `<outdir>/plasmodium_genomes`
  (kept when the workflows reset `--outdir`).
- `--plasmodium_genomes_version <tag>` — tag or branch to download, default `v2.0.0`.

If the directory is already extracted and indexed (every `genomes/<name>.fasta` has its gff,
`.2bit`, bowtie2, bwa, `.fai` and blast index), it's reused without downloading or indexing, so
point `--plasmodium_genomes_dir` at a shared location to set it up once. A partial download picks
up where it stopped. The download runs on the machine running Nextflow, so that needs internet
access.

```bash
nextflow run elucidatornf/illumina_clustering.nf \
      --input_fastq_dir fastq/ \
      --primers_fnp primers.tsv \
      --download_plasmodium_genomes true \
      --plasmodium_genomes_dir /data/plasmodium_genomes \
      --outdir analysis_illumina \
      --illumina_clustering_paired_end_length 250 \
      -profile docker
```

### Illumina amplicon clustering — `illumina_clustering.nf`

**Required:** `--input_fastq_dir`, `--primers_fnp`, `--outdir` and the genomes:
[`--genome_ref_dir` and `--species`](#reference-genomes-from-one-directory), or `--genome_dir` and `--gff_dir`, or
`--download_plasmodium_genomes`.

`--input_fastq_dir` is searched recursively for the paired fastqs, e.g. a BaseSpace download with a
folder per sample (`--illumina_input_recursive false` to only look at the top level, also applies to
`illumina_read_qc.nf`), so it shouldn't hold the Nextflow work directory. Samples are named
by the file name minus the Illumina suffix, like SeekDeep (`9_S390_R1_001.fastq.gz` is sample `9`,
`--illumina_strip_sample_suffix false` keeps `9_S390`). Two fastq pairs getting the same name (the
same file name in two subdirectories, or several lanes of a sample) is an error.

`--illumina_single_end` takes one fastq per sample instead of pairs, e.g. SRA runs whose pairs were merged
before upload (they come down as one `<run>.fastq.gz` even when the SRA says PAIRED). Samples are named by
the file name minus `.fastq(.gz)` (and the Illumina suffix, as above), the reads are extracted with
`SeekDeep extractor` instead of `extractorPairedEnd`, the read length isn't used, and there's no `allProcessPairsCounts`/`allPrimerDimerCounts` report. `--illumina_clustering_read_qc`
and `illumina_read_qc.nf` don't support it.

**Key options** (see [`conf/params/illumina.config`](conf/params/illumina.config) /
[`conf/params/amplicon.config`](conf/params/amplicon.config)):
`--illumina_clustering_min_sample_read_count`, `--illumina_clustering_trim_front`,
`--illumina_clustering_trim_back`, `--illumina_clustering_population_ncpus`,
`--illumina_clustering_pop_clustering_extra_args`, `--amplicon_sample_key_fnp`,
`--amplicon_samples_keep_file` (see [Processing only some samples](#processing-only-some-samples)),
`--illumina_clustering_filter_extracted_reads`, `--illumina_clustering_ref_seqs_dir`,
`--illumina_extractor_extra_args`.

`--illumina_extractor_extra_args` is passed to `SeekDeep extractorPairedEnd` (`SeekDeep extractor` with
`--illumina_single_end`), written with an `=` since the value starts with dashes. For example
`--illumina_extractor_extra_args="--overLapErrorAllowed 0.05"` allows a high quality mismatch in overlaps
of 20 bases or more, by default (0.02) overlaps under 50 bases are allowed none. Give the read QC the same
stitching arguments with `--illumina_read_qc_extra_args`.

```bash
nextflow run elucidatornf/illumina_clustering.nf \
      --input_fastq_dir fastq/ \
      --primers_fnp primers.tsv \
      --genome_dir /tank/data/plasmodium/genomes/pf/genomes/ \
      --gff_dir /tank/data/plasmodium/genomes/pf/info/gff/ \
      --illumina_clustering_paired_end_length 250 \
      --outdir analysis_illumina \
      -profile <docker/singularity/apptainer/.../institute>
```

#### Read length

`--illumina_clustering_paired_end_length` is optional. Without it the read length is guessed from the
fastqs: a sample's length is the longest read in the first 1000 reads of each mate (the shorter of the
two mates). Lengths within `--illumina_read_length_tolerance` bases (default 5) count as the same, so
2x150 and 2x151 are one length, analyzed as the shorter (reads are never trimmed). A length shared by no
more than `--illumina_read_length_outlier_frac` of the samples (default 0.1) is an outlier:

- outlier samples are excluded, e.g. one 2x130 sample in a 2x150 run
- more than one length that isn't an outlier, e.g. a run mixing 2x150 and 2x200, stops the run before
  anything is done. A target can have a different overlap status at each read length (stitched at 2x200,
  separate R1/R2 at 2x150), so analyze each length as its own project.
  `meta/readLengthSamples_2x<length>.txt` lists the samples of each length for
  `--amplicon_samples_keep_file`

`meta/readLengths.tsv` has each sample's lengths and whether it was used or excluded, and
`readLengthWarnings.txt` at the top of `--outdir` explains any exclusion or mix of lengths. Giving
`--illumina_clustering_paired_end_length` skips the guess and uses every sample. If the reads were
adapter trimmed and every amplicon is shorter than the reads, the longest read is the longest amplicon
rather than the read length, so give the length.

#### Filtering extracted reads against reference sequences

`--illumina_clustering_filter_extracted_reads` (off by default) removes extracted reads that don't
share enough kmers with the reference sequences of their target, which takes out host reads and
primer dimers that carry the right primers. The removed reads are counted under
`possibleContamination` in `extractionReports/`. For targets that don't overlap, both mates have to
match. By default the references are the `refSeqs` generated from `--genome_dir`.

`--illumina_clustering_ref_seqs_dir` replaces those `refSeqs` with your own directory of
`<target>.fasta` files. It's used for this filter when the filter is on and is always used by
population clustering, which renames population haplotypes that match a reference to that reference's
name. A target with no file isn't filtered or renamed (a warning lists them).

Targets that don't overlap are clustered as `<target>-R1` and `<target>-R2`, so population clustering
looks for `<target>-R1.fasta` and `<target>-R2.fasta` to rename those. The generated `refSeqs` include
these, with R2 in the direction it's sequenced, and a custom directory can too. The filter only reads
`<target>.fasta`.

#### Primer dimer report

`extractionReports/allPrimerDimerCounts.tsv.gz` counts the primer dimers found per sample and which
primers they're made of. It includes dimers with a correctly matched primer pair, which
`allFailedPrimerCounts.tsv.gz` doesn't cover. Read pairs short enough to read through each other are
called a `dimer` when a primer is found at both ends, or an `unresolvedDimer` when only one end has a
primer long enough to trust and the other has shorter matches, listed under `candidatePartners`. It
only reports, it doesn't change which reads are kept.

`dimerScoreStandard`, `dimerScoreProofreading` (for polymerases that can remove unpaired 3' bases) and
`dimerScoreWorst` (the lower of the two) are the predicted strength of the two primers annealing, more
negative being stronger, from the same scores as `elucidator computeDimerizationScore`. An
`unresolvedDimer` gets the lowest score of its trusted primer against each of its candidates, which
leans lower with more candidates. The scores are blank for primers with degenerate bases, and only the
primer sequences are scored, not any adapters on the oligos. A pair with many reads and an unremarkable
score is worth a look, it may not be simple primer annealing.

#### Read QC

`SeekDeep ampliconReadQC` puts every read pair into one category and works out where the products
that weren't expected came from. It only reports. Run it on its own with `illumina_read_qc.nf`, or add
`--illumina_clustering_read_qc` (off by default) to `illumina_clustering.nf`.

**Required:** `--input_fastq_dir`, `--primers_fnp`, `--outdir`, and
[`--genome_ref_dir` and `--species`](#reference-genomes-from-one-directory) or `--genome_dir` and
`--illumina_read_qc_primary_genome`. Without `--genome_ref_dir`, `illumina_read_qc.nf` also needs `--gff_dir` to generate the
target info (the read length is guessed as above, outliers are still QCed), unless
`--illumina_read_qc_target_info_dir` points at the output of an earlier `genTargetInfoFromGenomes`
(for example `primerInfo/genome_extraction` from a clustering run).

**Options:** `--illumina_read_qc_host_genome_fnp`, a host fasta to place products against, with its
`<name>_blastdb` next to it or a writable directory to make it in. `--illumina_read_qc_extra_args`
passes anything else to `ampliconReadQC`. `--illumina_clustering_ref_seqs_dir` replaces the generated
`refSeqs` here as well.

```bash
nextflow run elucidatornf/illumina_read_qc.nf \
      --input_fastq_dir fastq/ \
      --primers_fnp primers.tsv \
      --genome_dir genomes/ \
      --gff_dir gff/ \
      --illumina_clustering_paired_end_length 250 \
      --illumina_read_qc_primary_genome Pf3D7 \
      --illumina_read_qc_host_genome_fnp GRCh38.fasta \
      --outdir results \
      -profile docker
```

`illumina_read_qc.nf` doesn't delete anything already in `--outdir`, so it can be pointed at a
clustering run. `readQC/` has, per input:

| File | What it has |
|---|---|
| `readCategoryCounts.tsv.gz` | Start here: pairs in each category, see below |
| `placementCounts.tsv.gz` | Reads per category per placement |
| `targetCounts.tsv.gz` | Each target by how it stitched and its category |
| `primerDimerCounts.tsv.gz` | Dimers, the primers they're made of and those primers' dimer scores, see [Primer dimer report](#primer-dimer-report) |
| `otherPrimerPairCounts.tsv.gz` | Pairs where the primers aren't from the same target |
| `shortProducts.tsv.gz`, `kmerMismatchProducts.tsv.gz`, `mismatchedPrimerProducts.tsv.gz` | The sequences behind those categories with where each was placed |
| `parametersUsed.txt` | The settings used |
| `outSeekDeepExtractorFlags.txt` | The flags found for the extraction, also used here (`illumina_read_qc.nf` only, a clustering run has it in `extractionReports/`) |

The categories are `onTarget`, `unexpectedStitch` (right primers, not stitched the way the target is
expected to), `kmerMismatch` (right primers, doesn't match the target's `refSeqs`), `primerDimer`,
`unresolvedDimer`, `shortProduct`, `shortOnePrimer`, `shortNoPrimer`, `mismatchedPrimers` and
`failedPrimers`. Placements are `inPrimerTarget`, `inOtherPanelTarget`, `targetGenomeOffTarget`,
`host`, `adapter`, `tooShort`, `unplaced` and `notBlasted`.

Things to know:

- Samples are named by input, the same as `extractionReports/`, not by the sample key.
- MIDs aren't handled yet, so inputs with barcodes in the sample key stop the run with an error.
- All samples run in one task so each unique sequence is only BLASTed once, which means adding a
  sample reruns the whole task on `-resume`.
- Pairs that don't stitch are placed by the first mate only.
- A `kmerMismatch` isn't always foreign sequence: on targets that don't overlap, R2 garbled after a
  long homopolymer can fail while R1 matches. The placement of those reads shows `inPrimerTarget`.

#### Sample key: renaming, replicates and MIDs

`--amplicon_sample_key_fnp` (Illumina and nanopore) takes a tab delimited file with a header, one
row per input and, for pooled inputs, per barcode:

| input | sample | replicate | fbarcode | rbarcode |
|---|---|---|---|---|
| Run1_LibA | P001 | | ACGTACGTAC | TTGACCATGC |
| Run1_LibA | P002 | | TGCATGCATG | CCAGTTGACA |
| Run2_LibA | P001 | | ACGTACGTAC | TTGACCATGC |
| Sample9 | P009 | | | |

- `input` (required) is the input name: for Illumina the fastq pair prefix minus the Illumina suffix
  (index barcodes, `_S`, `_L`), so `Run1_LibA` for `Run1_LibA_S1_L001_R1_001.fastq.gz`, the same name
  SeekDeep gives it (`--illumina_strip_sample_suffix false` keeps `Run1_LibA_S1_L001`; the full prefix
  in the key also matches). For nanopore it's the name in `meta/rawInputSampleNames.tsv`.
- `SeekDeep getPossibleSampleNamesFromRawInput --inputDir fastq/ --sampleKeyOut sampleKey.tsv` writes
  a key for the inputs in a directory, add `--replicatePattern "(.*)(-R[0-9]+)"` to make inputs that
  differ only by the replicate part (`Ctrl1-R1`, `Ctrl1-R2`) replicates of one sample (`Ctrl1`).
- `sample` (required) is the final sample name. **A sample on more than one row has replicates**,
  which are clustered separately and combined during population clustering (by default a haplotype
  has to be found in every replicate that passes `--*_clustering_min_sample_read_count`, give
  `--runsRequired` in `--illumina_clustering_pop_clustering_extra_args` /
  `--nanopore_clustering_pop_clustering_extra_args` to change that).
- `replicate` (optional) names the replicate. Left blank it's the sample name when the sample has
  one row, otherwise the input name plus the barcodes, which can't collide.
- `fbarcode`/`rbarcode` (optional) are the MIDs of each sample pooled in the input (`rbarcode` only
  for dual barcoding). Each barcoded input is demultiplexed with only its own MIDs, and the barcode
  lengths are taken into account when deciding which targets can be stitched.
- Inputs that aren't in the key are processed as their own sample. The 2 column headerless
  `--nanopore_rename_key_fnp` format (old name, new name) still works.

`meta/sample_name_key.tsv` records the input, sample, replicate and barcodes of every sample that
had extracted reads.

More detail, including how replicates are combined and the validation rules, in
[docs/sample_key.md](docs/sample_key.md).

#### Processing only some samples

`--amplicon_samples_keep_file` (Illumina and nanopore clustering, `illumina_read_qc.nf`) takes a file
with one sample name per line (blank lines and lines starting with `#` are ignored); only those
samples are processed. A name can be the input name (see `input` above, for nanopore the name in
`meta/rawInputSampleNames.tsv`) or a `sample`/`replicate` name from the sample key, so naming a
sample keeps all of its replicates, and naming one MID sample of a pooled input only clusters that
sample. Names that don't match any input are warned about, and the run stops if none match.
Nanopore inputs that would get the same name are still an error even if they aren't kept.

#### Sample meta

`--meta_fnp` (Illumina and nanopore clustering) is a tab delimited file with a header, a `sample` column
and at least one other column, one row per sample. When it's given, every sample being processed has to be
in it (population clustering fails otherwise), by its final name if there's a sample key. This is checked
before extraction, for Illumina before `--outdir` is reset. Samples that shouldn't be processed, e.g. unused
barcodes, can be left out with `--amplicon_samples_keep_file`.

### Nanopore amplicon clustering — `nanopore_clustering.nf`

**Required:** `--input_fastq_dir`, `--primers_fnp`, `--outdir` and the genomes:
[`--genome_ref_dir` and `--species`](#reference-genomes-from-one-directory), or `--genome_dir` and `--gff_dir`, or
`--download_plasmodium_genomes`.

`--input_fastq_dir` can hold `.fastq(.gz)` files and/or unaligned `.bam` files straight from
`dorado demux`, and is searched recursively (`--nanopore_input_recursive false` to only look at the
top level). A bam's sample is named by
the `SM` of its read group (e.g. `barcode01`) unless `--nanopore_bam_sample_name_from_sm false` is
given, in which case the file name is used; `unclassified` files are skipped. To combine several
demux runs, point `--input_fastq_dir` at a directory holding each run's demux output and add
`--nanopore_sample_name_prefix_top_dir`, so
`sup_Pool_1_Victoria_demux/.../barcode01/*.bam` becomes `sup_Pool_1_Victoria_demux_barcode01`.

When the same library was sequenced in several MinKNOW runs on one flow cell (the run was stopped and
restarted, or the flow cell flushed and reloaded), dorado demux of the combined reads writes a folder per
run (`<experiment>/<sample>/<date>_<time>_<position>_<flowcell>_<run id>/bam_pass/barcode01/`), so each
barcode has a file per run. `--nanopore_merge_same_sample_inputs` merges a sample's files into one before
extraction (`samtools merge` for bams, concatenated for fastqs; a sample's files have to be all bam or
all fastq).

The names are worked out before extraction (only bam headers are read) and written to
`meta/rawInputSampleNames.tsv`; if two input files would get the same name the run stops there, unless
`--nanopore_merge_same_sample_inputs` is on, in which case they're `duplicate` in the table and merged.
To check a directory ahead of time:

```bash
SeekDeep getPossibleSampleNamesFromRawInput --inputDir demux_dir --technology nanopore --recursive --prefixWithTopDir
```

#### Trimming to regions

For amplicons that reads often don't cover end to end (rapid barcoding, long targets), or with low complexity sequence to
leave out, give the primers that were amplified with as `--primers_fnp` and primers marking off regions within them as
`--nanopore_trim_primers_fnp` (same 3 column format). The amplified primers are only used to work out which target a read is,
to split reads of joined amplicons and to drop foldbacks; a read doesn't need to have them. Each read is cut to every region
it covers, and only the trimming primers, the region's length and the quality are checked. A target can have several regions,
results (`p_name`, PMO targets) are by region, and the regions' primers can be in the other direction to the amplified ones.
The regions are matched to the amplified targets by k-mers, see `trimRegions.tab.txt` in a sample's extraction directory, and
reads that don't cover a region are counted as `trimRegionNotCovered` in `allExtractionProfile.tsv.gz`. A read can pass for
several regions, so `passed` can be more than the reads; `readsPassingAnyTrimRegion` in `allExtractionStats.tsv.gz` counts reads.

`--nanopore_extractor_use_inner_primers` trims the same way, to inner primers made from the first and last 25 bases of each
target's sequences (just inside the amplified primers, one region per target), and keeps those bases upper case for clustering.
It can't be used with `--nanopore_trim_primers_fnp`.

**Key options** (see [`conf/params/nanopore.config`](conf/params/nanopore.config) /
[`conf/params/amplicon.config`](conf/params/amplicon.config)):
`--nanopore_clustering_min_len`, `--nanopore_clustering_min_sample_read_count`,
`--nanopore_clustering_max_reads_use`, `--nanopore_extractor_use_inner_primers`,
`--nanopore_trim_primers_fnp` (see [Trimming to regions](#trimming-to-regions)),
`--nanopore_primers_errors_allowed`, `--amplicon_sample_key_fnp` (see
[Sample key](#sample-key-renaming-replicates-and-mids)), `--amplicon_samples_keep_file` (see
[Processing only some samples](#processing-only-some-samples)),
`--nanopore_bam_sample_name_from_sm`, `--nanopore_input_recursive`,
`--nanopore_sample_name_prefix_top_dir`, `--nanopore_merge_same_sample_inputs`, `--nanopore_render_clustering_report`.

```bash
nextflow run elucidatornf/nanopore_clustering.nf \
      --input_fastq_dir fastq/ \
      --primers_fnp primers.tsv \
      --genome_dir /tank/data/plasmodium/genomes/pf/genomes/ \
      --gff_dir /tank/data/plasmodium/genomes/pf/info/gff/ \
      --outdir analysis_nanopore \
      --do_variant_calling \
      --vc_primary_genome Pf3D7 \
      -profile <docker/singularity/apptainer/.../institute>
```

### MIP analysis — `mipwrangler.nf`

**Required:** `--input_fastq_dir`, `--mipwrangler_mip_arms_fnp` (several tables can be separated by commas for combined panels; each table's `mipset` becomes a reaction in the PMO), `--outdir`.

Analyses molecular inversion probe (MIP) captures with MIPWrangler's slim pipeline:
1. `mipProcessSample` runs once per sample. It extracts, stitches, quality filters and barcode (UMI) corrects that sample's reads in memory. With `--mipwrangler_no_contam_correction` it also clusters the sample.
2. `mipPopulationClusteringBatch` runs once per batch of `--mipwrangler_families_per_batch` mip families, in memory. It removes barcodes shared with other samples at low coverage, clusters each sample (unless step 1 did), and clusters the population.
3. `mipMergeBatches` writes `finalResults/`:
   - `PMO.json.gz`, with reads and UMIs for each haplotype and read counts at each stage for each sample and mip family;
   - `allInfo.tab.txt.gz`, the final haplotypes;
   - `sampleClusters.tab.txt.gz`, each sample's clusters before population filtering;
   - `targetStats.tsv.gz` and `sampleStats.tsv.gz`, read counts at each step for each sample and target.
   - `overlapStatusReport.tsv`, each mip's read pairs by stitch status against its allowed statuses;
   - with contamination correction on, `contaminationReport.tsv.gz` (UMIs and reads shared with other samples and removed, for each sample and target), `contaminationSampleSummary.tsv` and `contaminationTargetSummary.tsv`.

The run fails if no read pair of any sample passed, and says why pairs were dropped; `finalResults/` is still written. The usual causes are an arms file for another panel, or `ligation_arm` written the wrong way round: it has to be as it reads in R2, after the UMI. When only some samples have no passing pairs, they are listed in a warning.

Sample names are the text before the first `_` of the fastq names, which need `_R1_`/`_R2_`, e.g. `<sample>_S1_R1_001.fastq.gz`. Several pairs for a sample (lanes) are analysed together.

The arms file needs these columns: `mip_id`, `mip_family`, `extension_arm`, `ligation_arm`, `extension_barcode_length`, `ligation_barcode_length`, `gene_name` and `mipset`. An optional `pairOverlapStatusesAllowed` column takes comma separated statuses (`r1endsinr2`, `r1beginsinr2`, `perfectoverlap`); these replace the default of `r1endsinr2`. Mips set to `NoOverlap` are analysed as R1/R2 halves; optional `split_r1_length`/`split_r2_length` columns fix the read bases (barcode and arm included) each half is cut to.

**Key options** (see [`conf/params/mipwrangler.config`](conf/params/mipwrangler.config)):
`--mipwrangler_allowable_errors`, `--mipwrangler_wiggle_room`, `--mipwrangler_min_capture_length`,
`--mipwrangler_split_read_length` (for mips that can't be stitched, the longest their R1/R2 halves are cut to; measured from the reads by default),
`--mipwrangler_auto_split_cuts` (on by default: each half is cut where at least 75% of its reads pass quality and before any homopolymer of 15+ bases most of its reads show, one cut per half for all samples, from `mipSplitCutLengths`; written to `splitCuts/`), `--mipwrangler_split_cut_args`,
`--mipwrangler_overlap_error_allowed` (the fraction of high quality mismatches allowed in the R1/R2 overlap when stitching, 0.02),
`--mipwrangler_min_barcode_cutoff` (the barcodes, or UMIs, a sample's haplotype needs to be kept, 3),
`--mipwrangler_families_per_batch`, `--mipwrangler_no_contam_correction`, `--mipwrangler_process_sample_args`,
`--mipwrangler_memory_per_fastq_gb` and `--mipwrangler_held_memory_fraction` (each sample's task asks for memory by its fastq size, and its held reads are kept to a share of it: a deeper sample drops whole barcode families of its deepest targets instead of running out of memory, shown in `thinnedReads` of `sampleStats`),
`--mipwrangler_clustering_args`, `--mipwrangler_pop_clustering_args`, `--mipwrangler_pmo_panel_name`,
`--meta_fnp` (added to the PMO's specimens, sample column `--mipwrangler_meta_sample_col`),
`--mipwrangler_exe` (the MIPWrangler executable, e.g. a full path when not using a container).

The same analysis without nextflow:

```bash
MIPWrangler mipSetup --pipeline slim --masterDir analysis --dir fastq/ --mipArmsFilename mipArms.txt --mipSampleFile allMipsSamplesNames.tab.txt --mipServerNumber 1 --numThreads 16
analysis/scripts/runAnalysis.sh
```

```bash
nextflow run elucidatornf/mipwrangler.nf \
      --input_fastq_dir fastq/ \
      --mipwrangler_mip_arms_fnp mipArms.txt \
      --outdir analysis_mips \
      -profile <docker/singularity/apptainer/.../institute>
```

### PathWeaver targeted region extraction — `pathweaver_extract_regions.nf`

**Required:** `--bams_dir`, `--outdir`, the genome
([`--genome_ref_dir` and `--species`](#reference-genomes-from-one-directory), or `--genome_fnp`, or
`--download_plasmodium_genomes`), **and exactly one** way to specify the target regions:

- `--pw_bed_fnp <bed>` — regions from a BED file, **or**
- `--primers_fnp <tsv>` — regions from a primers file, **or**
- `--pw_gene_ids <ids>` — regions from gene IDs, **or**
- `--pw_seqs_table <tsv>` (with `--pw_seqs_table_seqs_col`, `--pw_seqs_table_name_col`,
  `--pw_seqs_table_target_col`) — regions from a sequences table.

**Key options** (see [`conf/params/pathweaver.config`](conf/params/pathweaver.config)):
`--pw_samples_file`, `--bams_file_ending` (default `.sorted.bam`),
`--pw_overwrite_dir`, `--render_pw_report`, `--pw_ncpus`, `--pw_pop_clustering_ncpus`,
`--run_sub_segments_determination`, `--pw_pop_clustering_extra_args`.

```bash
nextflow run elucidatornf/pathweaver_extract_regions.nf \
      --bams_dir /data/pf/bams \
      --bams_file_ending .sorted.bam \
      --pw_bed_fnp regions.bed \
      --genome_fnp plasmodium_refs_v1/genomes/Pf3D7.fasta \
      --outdir pathweaver_results \
      --do_variant_calling \
      --meta_fnp /data/pf/metadata/meta.tab.txt \
      --render_pw_report \
      -profile <docker/singularity/apptainer/.../institute>
```

### Multigene k-mer extraction — `multigene_kmer_extraction.nf`

Sorts each sample's reads into the sets of a k-mer table (`elucidator extractByCountingUniqKmersFromSets`),
then optionally assembles chosen sets with PathWeaver (`SeqsExtractPathways`). Both steps are cached in
`--outdir` by content, so the same output dir can be reused across runs: a first run can extract only, and a
later run with `--mke_pathweaver_gene_sets` assembles whatever is missing.

**Required:** `--outdir`, the k-mer sets, and one input. The k-mer sets are either:

- `--genome_ref_dir`, for the *P. falciparum* sets of the [reference directory](#reference-genomes-from-one-directory), **or**
- `--mke_kmer_set_dir`, a directory made by `elucidator findUniqKmersFromGenomeSubRegionsMultiple --dout`
  (`kmerSets.tsv.gz`, `nonUniqueKmers_kmerSets.tsv.gz`, `regions.tsv`, `beds/<set>.bed`, `refs/<set>.fasta`,
  `setInfo.tsv`), **or**
- `--mke_kmer_table`, a table built some other way, with `--mke_kmer_refs_dir` if you have `<set>.fasta`
  references for it.

The input is:

- `--bams_dir` (with `--bams_file_ending`, default `.sorted.bam`; every BAM needs a `<bam>.bai`), **or**
- `--input_fastq_dir` — paired `*_R1/_R2` or `*_1/_2` `.fastq.gz`.

**Key options** (see [`conf/params/multigene_kmer_extraction.config`](conf/params/multigene_kmer_extraction.config)):

| Option | Default | |
| --- | --- | --- |
| `--mke_samples_file` | all inputs | only these samples (one per line) |
| `--mke_extraction_small_len_cut_off` | `50` | reads shorter than this aren't sorted |
| `--mke_extraction_write_undetermined` | `false` | keep the reads matching no set; otherwise they are deleted once the extraction is done |
| `--mke_extraction_extra_args` | | more extraction arguments |
| `--mke_pathweaver_gene_sets` | `''` (extract only) | sets to assemble, comma separated, e.g. `pfmsp1,pfmsp2,rifinsExon2` |
| `--mke_pathweaver_args` | `--headlessTailessLenCutOff 100 --trimAllShortTips --autoDetermineKCuts --autoDetermineKCutsOnNodeCount --trimEnds` | PathWeaver arguments for every set |
| `--mke_pathweaver_ref_trim` | `true` | trim single-copy sets to their reference (below) |
| `--mke_pathweaver_ref_args` | `--headlessTailessLenCutOff 100 --trimAllShortTips --autoDetermineKCuts --autoDetermineKCutsOnNodeCount --trimEachIteration` | PathWeaver arguments for those sets |
| `--mke_pathweaver_gene_overrides` | | per-set overrides (below) |

`nonUniqueKmers_<table name>` beside the k-mer table is used when present. A sample with no reads for a set
is skipped for that set.

**Reference trimming.** A set whose `refs/<set>.fasta` holds one sequence (a single-copy gene such as
`pfmsp1`) is assembled with `--ref <that fasta>` and `--mke_pathweaver_ref_args`, which trims the contigs to the
reference's ends; their headers carry `trimStatus=true` when both ends were found. Sets with several sequences
there (families such as `rifinsExon2`) and sets with no reference keep `--mke_pathweaver_args`. So a bare
`--mke_kmer_table` without `--mke_kmer_refs_dir` trims nothing to a reference.

**Per-set overrides** replace that choice for a set. They are a tab-separated file with a header holding `gene` and any of `args` (replaces
`--mke_pathweaver_args` for that set; empty keeps the default), `ref` (fasta passed as `--ref`, e.g. the 3D7
gene to trim single-copy genes to) and `hmm` (HMMER3 models passed as `--hmmModelFnp`):

```
gene	args	ref	hmm
pfmsp1		/refs/msp1_3D7.fasta
```

**Caching.** A sample is extracted again only when its cache key changes: the md5 of the k-mer table, of its
non-unique table, of the input (the `.bai` of a BAM, both fastqs otherwise) and the extraction arguments
(threads aside). Fastq md5s are computed once and reused while a fastq keeps its size and modification
time. A set is assembled again when the sample's extraction key, the PathWeaver arguments or the override's
ref/hmm file changes. Each result dir holds `cache_key.json` (the key and what went into it) and
`cache_outputs.tsv` (its files and sizes); a dir with a missing or wrong-sized file is redone.

Outputs, under `--outdir`:

| Path | Contents |
| --- | --- |
| `kmer_extraction/<sample>/finalExtraction/<set>{_R1,_R2,}.fastq.gz` | the sorted reads of each set (paired and unpaired) |
| `kmer_extraction/<sample>/{extractionCounts,multihitCounts,inversePairsCounts}.tab.txt` | the sample's counts |
| `kmer_extraction_counts/*.tsv` | the count tables of every sample in the run |
| `pathweaver/<set>/<sample>/` | `output.fasta`, `output_aboveCutOff.fasta`, `outputInfo_aboveCutOff.tab.txt`, `optimizationInfoBest.json`, `extractionLog.json`, run log |
| `pathweaver/<set>_output{,_aboveCutOff}.fasta` | the contigs of every sample in the run |

```bash
# the k-mer sets, from a table of set<TAB>bed (about 1.5 min and 1.3 GB for P. falciparum)
elucidator findUniqKmersFromGenomeSubRegionsMultiple \
      --bedFnp bedRegions.tsv --genomeFnp Pf3D7.fasta --dout kmerSets/multicopyGenesAndRestGenome

# extraction only
nextflow run elucidatornf/multigene_kmer_extraction.nf \
      --bams_dir /data/pf/bams \
      --mke_kmer_set_dir kmerSets/multicopyGenesAndRestGenome \
      --outdir multigene_extraction \
      -profile <docker/singularity/apptainer/.../institute>

# later, same outdir: assemble chosen sets (extraction is reused)
nextflow run elucidatornf/multigene_kmer_extraction.nf \
      --bams_dir /data/pf/bams \
      --mke_kmer_set_dir kmerSets/multicopyGenesAndRestGenome \
      --mke_pathweaver_gene_sets pfmsp1,pfmsp2,pfmsp3,rifinsExon2 \
      --outdir multigene_extraction \
      -profile <docker/singularity/apptainer/.../institute>
```

### WGS preprocessing, one named species — `wgs_preprocess_one_species.nf`

Trimming, the reagent contaminant/mycoplasma filter around the host passes, residual-host removal,
then mapping to a single reference — the same filter chain as
[`wgs_preprocess_plasmodium.nf`](#species-aware-wgs-preprocessing--wgs_preprocess_plasmodiumnf).
The filter genomes of the reference tree hold all six *Plasmodium* species, so nothing before the
final mapping is species specific and `--species` only picks the reference the reads end up on. For
samples whose species is unknown, or that may hold more than one, use
[`wgs_preprocess_plasmodium.nf`](#species-aware-wgs-preprocessing--wgs_preprocess_plasmodiumnf)
instead. (Named `wgs_preprocess_pf.nf` until December 2026.)

**Required:** `--input_fastq_dir`, `--outdir`, and the reference files, either as one
`--plasmodium_resource_dir` ([setup, contents, sources and
citations](assets/plasmodium_wgs_resources/README.md)) or as
`--wgs_host1_filter_genome_fasta_fnp`, `--wgs_host1_filter_contigs_fnp`,
`--wgs_host2_filter_genome_fasta_fnp`, `--wgs_host2_filter_contigs_fnp` and
`--wgs_final_genome_fasta_fnp`, each of which wins over the directory. The contaminant filter and
residual-host removal are on by default and take their references from the same directory; turn
either off with `--wgs_contam_filter false` / `--wgs_host_residual_filter false`, and the second
host genome off with `--wgs_host2_filter false`. The directory covers six
species and nothing in it says which one a run is about, so with the directory `--species` has to
name the reference the reads are mapped to; it has no default. A species the directory does not
cover is an error listing the ones it does.

**Key options** (see [`conf/params/wgs.config`](conf/params/wgs.config) /
[`conf/params/wgs_common.config`](conf/params/wgs_common.config)):
`--wgs_samples_keep_file`, `--wgs_rename_tsv`, `--wgs_skip_existing`,
`--wgs_host_filter_min_mapq`, `--wgs_host_filter_any_mate`,
`--wgs_host_filter_filter_with_unmapped_mate`, `--wgs_merge_same_sample_inputs`,
`--wgs_sample_name_strip_regex`.

A library sequenced over several lanes arrives as one read pair per lane, and `fromFilePairs` keys a
pair on its file name, lane and sample index included. `--wgs_merge_same_sample_inputs true`
strips `--wgs_sample_name_strip_regex` (default `_S\d+_L\d{3}$`, the bcl-convert suffix) off that
key and concatenates each sample's pairs into one before trimming; the keep file and the rename key
are then written in sample names rather than file names. Left off, each lane is processed as its own
sample.

```bash
nextflow run elucidatornf/wgs_preprocess_one_species.nf \
      --input_fastq_dir fastq/ \
      --plasmodium_resource_dir /path/to/plasmodium_refs_v1 \
      --species pf \
      --outdir wgs_preprocessed \
      -profile <docker/singularity/apptainer/.../institute>
```

### Species-aware WGS preprocessing — `wgs_preprocess_plasmodium.nf`

Like `wgs_preprocess_one_species.nf`, for any of *P. falciparum*, *P. vivax*, *P. malariae*, *P. ovale curtisi*,
*P. ovale wallikeri* and *P. knowlesi*, including co-infections: each sample is screened for the species in it, and each
species' reads are mapped to that species' reference under `<outdir>/<species>/`.

**Required:** `--input_fastq_dir`, `--outdir` and `--plasmodium_resource_dir`, one directory with every reference file
([setup, contents, sources and citations](assets/plasmodium_wgs_resources/README.md)). `plasmodium_species_screen.nf` (screen only) and
`wgs_bam_species_screen.nf` (screen existing Pf BAMs, `--bam_screen_input`) take the same directory.

The individual reference flags in [`conf/params/wgs_plasmodium.config`](conf/params/wgs_plasmodium.config),
[`conf/params/species_screen.config`](conf/params/species_screen.config) and
[`conf/params/wgs.config`](conf/params/wgs.config) override the directory. A genome and its contig list have to be given together.

By default there is one host genome. `--wgs_host2_filter true` adds a second pass against one of your own, given with
`--wgs_host2_filter_genome_fasta_fnp` and `--wgs_host2_filter_contigs_fnp`; the reference tree has none. A second host genome
earns its keep when the sample really carries two hosts — a mosquito midgut alongside human, or *P. vivax* from a
monkey-passaged lab strain — or when one assembly's alternate haplotypes are not enough. For human-only samples the
residual-host pass below covers what a second human genome would.
`wgs_preprocess_one_species.nf` and `wgs_host_depletion.nf` honour the same switch, and run the same
contaminant and residual-host passes.

Outputs, under `--outdir`:

| Path | Contents |
| --- | --- |
| `<species>/<sample>.sorted.bam{,.bai}` | that species' reads mapped to its own reference |
| `species_screen/counts/<sample>.species_screen.tab.txt` | per species: reads assigned and k-mer breadth, from the screen of the cleaned reads |
| `fastp_and_filter_info/<sample>.fastp.json.gz` | fastp QC |
| `fastp_and_filter_info/<date>_failed_fastp_samples.txt` | only when fastp failed on some samples: their names, one per line. A new file for each run, so batches can share an output directory |
| `fastp_and_filter_info/<sample>_totalReadCounts.tsv.gz` | reads kept and filtered by every pass -- host, contaminant and residual host; the `filter` column names the pass |
| `fastp_and_filter_info/<sample>_filteredByChrom.tsv.gz` | which contigs the filtered reads went to, same `filter` column |
| `fastp_and_filter_info/<species>/<sample>_final_summary.tsv.gz` | one row per sample and species: fastp, host, contaminant and residual-host losses, and the final BAM's mapped percentages |
| `host_residual_filter/<sample>_hostfilt_speciesAssignment.tsv` | pairs called parasite vs host by the residual-host pass |

A sample fastp fails on, such as one with a truncated fastq, is retried once, then dropped, warned about and listed in
`<date>_failed_fastp_samples.txt`; `-resume` tries it again. When that is every sample the run stops with an error.
`wgs_preprocess_one_species.nf` and `plasmodium_species_screen.nf` (list in `fastp_info/`) do the same.

The contaminant columns of `_final_summary.tsv.gz` are `NA` when no contaminant filter ran, and its
`residual_host_*` columns are `NA` with `--wgs_host_residual_filter false`. The final-BAM percentages are over the
last pass that ran, so residual-host-kept, else contaminant-kept, else host-kept. Counts in these files are
reads, not pairs, despite the `*Pairs` condition names.

The contaminant filter runs in two parts. minimap2 goes before the host passes, because a host genome without
mycoplasma in it still aligns some mycoplasma reads weakly and would count them as host. bwa goes after them, on the
reads the last host pass left unplaced. So `contam_filtered_reads` is the sum of both parts, and `contam_kept_reads`
is what is left after the host passes and both parts.

The residual-host pass runs on every sample, co-infected or not: the host passes map to a *cross-masked* host
genome, so host reads from the regions that cross-map to Plasmodium cannot be removed there and end up on the
parasite reference's AT-repeat tracts. This pass scores parasite against the *unmasked* host in one alignment and
drops only the pairs that score better as host — 22 human pairs per million leak through it while held-out Pf keeps
99.997%. Its genome for human samples is the `host_residual_filter` archive. For another host,
`assets/plasmodium_wgs_resources/make_host_residual_genome.sh` joins the tree's `wgs_resources/separation_genome/` with that
host's unmasked genome.

A library sequenced over several lanes arrives as one read pair per lane.
`--wgs_merge_same_sample_inputs true` strips `--wgs_sample_name_strip_regex` (default
`_S\d+_L\d{3}$`, the bcl-convert suffix) off each pair's file-name key and concatenates a sample's
pairs into one before trimming, so `TC5-1k_S14_L001` and `TC5-1k_S12_L002` are the one sample
`TC5-1k`. The keep file and the rename key are then written in sample names rather than file names.
Left off, each lane is processed as its own sample at half the depth.

```bash
nextflow run elucidatornf/wgs_preprocess_plasmodium.nf \
      --input_fastq_dir fastq/ \
      --plasmodium_resource_dir plasmodium_refs_v1 \
      --outdir wgs_preprocessed \
      -profile <docker/singularity/apptainer/.../institute>
```

### Host read removal only — `wgs_host_depletion.nf`

The filter chain of `wgs_preprocess_one_species.nf` — contaminants around the host passes, then
residual-host removal — with **no fastp trimming and no final mapping** (named
`wgs_host_depletion_pf.nf` until December 2026; it maps to no parasite reference, so it never needed
a species). It is mainly for uploading to the SRA, which requires human reads to be removed from non-human projects such as
pathogen sequencing, so everything else about the reads is left as raw as possible.
Reads that survive come back off the bams in their original orientation, with their sequence and
quality unchanged. Their **header comment is dropped**, though: every pass routes reads through a
bam and SAM's QNAME stops at the first whitespace, so
`@ERR1008803.1 MS2_16765:1:1103:18321:6500#1/1` comes back as `@ERR1008803.1`. (Measured over 4000
pairs on 2026-12-24: sequence and quality identical for every kept read, header comment gone, the
same for the absolute host passes as for the residual one.) Any read whose mate was
filtered off is discarded so the output stays strictly paired end.

**Required:** `--input_fastq_dir`, `--outdir`, and the filter genomes, either as one
`--plasmodium_resource_dir` ([setup, contents, sources and
citations](assets/plasmodium_wgs_resources/README.md)) or as
`--wgs_host1_filter_genome_fasta_fnp`, `--wgs_host1_filter_contigs_fnp`,
`--wgs_host2_filter_genome_fasta_fnp` and `--wgs_host2_filter_contigs_fnp`, each of which wins over
the directory. Nothing is mapped to a parasite *reference* here, so no final genome is needed — but
the contaminant and residual-host genomes do carry parasite contigs, so that parasite reads win
those comparisons rather than being stripped. Both passes are on by default; turn them off with
`--wgs_contam_filter false` / `--wgs_host_residual_filter false`, and the second host genome off
with `--wgs_host2_filter false`.

**Key options:** shares `--wgs_samples_keep_file`, `--wgs_rename_tsv`,
`--wgs_skip_existing`, `--wgs_merge_same_sample_inputs`, `--wgs_sample_name_strip_regex`
and the host-filter options in
[`conf/params/wgs_common.config`](conf/params/wgs_common.config), plus
`--wgs_depletion_save_unpaired` (default `false`) to keep the discarded singletons.

Outputs, under `--outdir`:

| Path | Contents |
| --- | --- |
| `host_depleted_fastqs/<sample>_R{1,2}.fastq.gz` | the reads to submit |
| `host_filter_info/<date>_host_depletion_summary.tsv.gz` | per sample this run depleted (not those skipped as already done): input reads, reads filtered off as contaminant, per host and as residual host (`NA` for the contaminant and residual-host columns when that filter is off), singletons discarded, reads remaining |
| `host_filter_info/<sample>_filteredByChrom.tsv.gz` | which host contigs the filtered reads went to |
| `host_filter_info/<sample>_totalReadCounts.tsv.gz` | raw counts per filter pass |
| `host_filter_info/<date>_sample_name_key.tsv` | old → new sample name key from `--wgs_rename_tsv`; with merging on, one row per input file pair, so it also records which lanes went into which sample |
| `host_residual_filter/<sample>_hostfilt_speciesAssignment.tsv` | parasite/host/ambiguous pair counts from the residual pass |
| `discarded_singletons/<sample>_unpaired.fastq.gz` | only with `--wgs_depletion_save_unpaired` |

`<date>` is the run's start time, the same as on its files in `pipeline_info`, so batches written to one `--outdir` each keep their own.

```bash
nextflow run elucidatornf/wgs_host_depletion.nf \
      --input_fastq_dir fastq/ \
      --plasmodium_resource_dir /path/to/plasmodium_refs_v1 \
      --wgs_rename_tsv rename_key.tsv \
      --outdir wgs_host_depleted \
      -profile <docker/singularity/apptainer/.../institute>
```

### RNA-seq processing — `rnaseq_process_pf.nf`

**Required:** `--input_fastq_dir`, `--outdir`, and the reference files, most easily as the
reference tree with `--rnaseq_ref_files_dir` (the same directory the other workflows take as
`--genome_ref_dir` and `--plasmodium_resource_dir`).

Nothing is found by filename: every input is a row in the tree's `manifest.tsv`
(`param<TAB>path<TAB>archive`, the path relative to the tree root), so reference files keep the
descriptive names they were built with and swapping one is a manifest edit. A row whose file is not
there names the archive that carries it. Each flag below overrides its row.

| Manifest param | Individual flag (overrides the row) |
| --- | --- |
| `rnaseq_host1_filter_genome_fasta_fnp` (its bwa index `.{amb,ann,bwt,pac,sa}` and `.mmi` sit beside it) | `--rnaseq_host1_filter_genome_fasta_fnp` |
| `rnaseq_host1_filter_contigs_fnp` | `--rnaseq_host1_filter_contigs_fnp` |
| `rnaseq_host2_filter_genome_fasta_fnp` (likewise) | `--rnaseq_host2_filter_genome_fasta_fnp` |
| `rnaseq_host2_filter_contigs_fnp` | `--rnaseq_host2_filter_contigs_fnp` |
| `rnaseq_contam_filter_genome_fasta_fnp`, `rnaseq_contam_filter_contigs_fnp` | `--rnaseq_contam_filter_genome_fasta_fnp`, `--rnaseq_contam_filter_contigs_fnp` |
| `rnaseq_salmon_index` (salmon 2.x) | `--rnaseq_salmon_index` |
| `rnaseq_kmer_filter_table_fnp` | `--rnaseq_kmer_filter_table_fnp` |
| `rnaseq_kmer_sort_table_fnp` | `--rnaseq_kmer_sort_table_fnp` |
| `single_cell_seurat_r_object_fnp` | `--single_cell_seurat_r_object_fnp` |

The host1 and contaminant filter genomes are the WGS workflows' own, named where they lie rather than
copied, so they come with the `host_filter` archive and not with `rnaseq`.

The joint quant of the PathWeaver contigs (`--rnaseq_joint_quant`, on by default) also uses:

| Manifest param | Individual flag | When absent |
| --- | --- | --- |
| `rnaseq_pf_genome_fnp` (salmon decoys; this is `genomes/Pf3D7.fasta`, the genome itself) | `--rnaseq_pf_genome_fnp` | required, or turn the joint quant off |
| `rnaseq_pf_transcripts_fnp` | `--rnaseq_pf_transcripts_fnp` | the host2 sequences not listed in the host2 contigs file |
| `hmm_<set>` (HMMER3, one per PathWeaver set) | `--rnaseq_joint_quant_hmms '<set>:<file>,...'` | no domains for that set |
| `rnaseq_joint_quant_gene_sets_fnp` (`gene<TAB>set`, with that header) | `--rnaseq_joint_quant_gene_sets_fnp` | [`assets/rnaseq_pf3d7_vsa_gene_sets.tsv`](assets/rnaseq_pf3d7_vsa_gene_sets.tsv) |

`--rnaseq_joint_quant_ats_bucket` (on by default; `false` turns it off) counts contigs whose ATS domain
hits cover at least `--rnaseq_joint_quant_ats_min_fraction` (0.5) of them in one `<set>:ATS` group
instead of their PathWeaver group. The conserved ATS links otherwise unrelated vars into one group; on
lab-strain RNA-seq (3D7, HB3, IT, 7G8) the bucket cut the vars sharing a group with another var from
90-99% to 44-79%. It needs the vars HMMs, whose ATS models mark the ATS; without them no contig is
bucketed. `--rnaseq_joint_quant_ats_regroup` (off) also regroups the other contigs
as the components of the assembly graph without the ATS contigs, rebuilt from the contigs' end overlaps:
37% of vars then share a group, but split vars are joined in one group half as often. Joint quant
tables already in `--outdir` are not rebuilt when either is toggled.

Without the directory, every flag must be set. A `nonUniqueKmers_<table name>` file next to a
k-mer table is used automatically. All reference files are checked before anything runs:
they must exist with their indexes, every contig to remove must be in its genome, the Salmon
index must be 2.x, and the k-mer tables and RDS must be in the right formats.

**Key options:** `--rnaseq_skip_existing` (default `true`) skips samples already processed
into `--outdir`; the k-mer, summary and `--salmon_max_forks` options are in
[`conf/params/rnaseq.config`](conf/params/rnaseq.config). Shares `--wgs_samples_keep_file`,
`--wgs_rename_tsv` and the host-filter options in
[`conf/params/wgs_common.config`](conf/params/wgs_common.config).

Each run writes a `README.md` into `--outdir` describing every results directory and the
summary columns (template: [`assets/rnaseq_results_README.md`](assets/rnaseq_results_README.md)).

```bash
nextflow run elucidatornf/rnaseq_process_pf.nf \
      --input_fastq_dir fastq/ \
      --rnaseq_ref_files_dir plasmodium_refs_v1/ \
      --outdir rnaseq_processed \
      -profile <docker/singularity/apptainer/.../institute>
```

### Index genomes — `index_genomes.nf`

**Required:** `--genome_dir` (a directory of genome FASTA files to index).

```bash
nextflow run elucidatornf/index_genomes.nf \
      --genome_dir /tank/data/plasmodium/genomes/pf/genomes/ \
      -profile <docker/singularity/apptainer/.../institute>
```

### Download Plasmodium genomes — `download_plasmodium_genomes.nf`

Downloads, gunzips and indexes [plasmodium_genomes](https://github.com/nickjhathaway/plasmodium_genomes)
on its own (the same setup as `--download_plasmodium_genomes`, see
[Downloading the Plasmodium genomes](#downloading-the-plasmodium-genomes)), skipping whatever is
already done. Use it to set up a shared directory once, then give the other workflows
`--download_plasmodium_genomes --plasmodium_genomes_dir <dir>` (reused as is), or
`--genome_dir <dir>/genomes --gff_dir <dir>/info/gff` / `--genome_fnp <dir>/genomes/Pf3D7.fasta`.

**Required:** `--plasmodium_genomes_dir` (or `--outdir`, giving `<outdir>/plasmodium_genomes`).
Optional: `--plasmodium_genomes_version` (default `v2.0.0`).

```bash
nextflow run elucidatornf/download_plasmodium_genomes.nf \
      --plasmodium_genomes_dir /data/plasmodium_genomes \
      -profile <docker/singularity/apptainer/.../institute>
```

## Shell completion (bash)

A bash completion is provided under [`completions/`](completions/). Once enabled,
it detects the workflow by the `.nf` basename (so full or partial paths both
work) and tab-completes only that workflow's `--flags`, with file/dir completion
for path-valued flags and `-profile` values. For any command that is **not** one
of these workflows (other pipelines, `nextflow log`/`pull`/…), it delegates to
nextflow's own completion if one is installed — so source this **after** nextflow's
completion (e.g. after the `bash-completion` package) for that hand-off to work.

Enable it with one of:

```bash
# source from your shell startup
echo 'source /path/to/elucidatornf/completions/elucidatornf.bash' >> ~/.bashrc

# or install into the user completion dir (auto-loaded)
cp completions/elucidatornf.bash ~/.local/share/bash-completion/completions/nextflow
```

Then open a new shell (or `source ~/.bashrc`). Example:

```bash
nextflow run /path/to/elucidatornf/pathweaver_extract_regions.nf --<TAB>
# -> --bams_dir --pw_bed_fnp --genome_fnp --do_variant_calling --outdir ...
```

The flag lists mirror `conf/params/*.config`; if you add params, refresh them
with `./completions/generate_completion.sh`.

## Credits

nickjhathaway/elucidatornf was originally written by Nicholas Hathaway.

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](.github/CONTRIBUTING.md).

## Citations

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
