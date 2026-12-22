# The three reference packages: layout, setup order, and what each workflow needs

Status: the packages exist and two of the three have build and setup scripts; `assets/reference_setup`
builds every missing index across all three from one manifest. This document is the plan they are
converging on, the order a user does things in, and an audit of what is shipped, what is built on
arrival and what is an optional download. Written 2026-12-21. Decisions attributed to Nick are from
that day unless dated otherwise. Open points are in [What is still missing](#what-is-still-missing).

## Why three packages and not one

The three serve different work and different people, and the sizes are too far apart to bundle:

| package | directory | about | who needs it |
|---|---|---|---|
| core genome references | `plasmodium_genome_refs/v1` | 4.5 GB built, 484 MB to download | everyone: amplicon (Illumina and nanopore), PathWeaver, primer design |
| WGS resources | `plasmodium_wgs_resources/v1` | 32 GB built, 2.6 GB without the indexes | whole-genome and species-screen work |
| RNA-seq references | `plasmodium_rnaseq_refs/v1` | 24 GB built | the *P. falciparum* RNA-seq workflow |

Nick's decision (2026-12-18) is **three Zenodo records**, with the core record holding links to the
other two. The core record replaces the Git LFS data of
<https://github.com/nickjhathaway/plasmodium_genomes>, which the pipeline still downloads through
`lib/PlasmodiumGenomes.groovy`; the tag `v2.0.0` and its LFS files stay until that is retired.

Each record unpacks into **its own directory**, with one exception: the two human genome archives
belong to the core package's layout but are published with the WGS record (below).

## The human genomes, and which record they come from

Nick, 2026-12-21: the plain, unmasked human genomes are **published with the WGS record** and still
unpack into `plasmodium_genome_refs_v1/host/`.

- A download of just the *Plasmodium* references then carries no human genome at all. That is the
  common case for amplicon work, and 2 GB of human genome is most of what made the core directory
  large.
- WGS work needs them anyway: the masked host filter genomes of the WGS package are built from them.
- Nothing in the pipeline changes. `genomes.tsv` still lists them under `host/`, which is what
  `GenomeRefs.loadTable` skips for `genomes/` and what read QC resolves through
  (`lib/GenomeRefs.groovy:192-202`), and primer design is still documented as
  `--unspecificAmplificationGenomes $R/host/GRCh38.p14.fasta`.

A human genome is needed for two things only: looking for host reads in read QC, and host off-target
amplification in primer design. Neither is required to call variants from amplicons, which is why
these are separate archives rather than part of the core zip.

The 7.8 GB that `host/` takes in the built core directory is almost all **index**: the `.2bit` and
blast database that `setup_genome_refs.sh` makes. Those were never in any archive — the human
archives hold `fasta`, `gff` and `md5`, about 1 GB each. Deleting `host/*.2bit` and
`host/*_blastdb.*`, or running the setup with `-p`, shrinks the directory without changing what
anyone downloads.

## The WGS package's filter genomes are not host genomes

The WGS package's `host_genomes/` is renamed **`host_filter_genomes/`** (Nick, 2026-12-21). What is
in it is the six species' pan-genomes combined with a masked human genome and the two mycoplasmas in
one FASTA — a filter, not a host genome — and the name collided with the core package's `host/`,
which really is plain human. The params already called them filter genomes
(`wgs_host1_filter_genome_fasta_fnp`).

Changed in `build_resource_dir.sh` (the destination only: the build tree it copies from is still
`$SRC/host_genomes`), `genome_sources.tsv`, both package documents and
`assets/reference_setup/reference_artifacts.tsv`. **The published package still has the old name**
and has to be rebuilt or moved: `manifest.tsv`, `md5sum.txt` and the two index archives all carry the
path.

## Order of operations

1. **Download** the core record. Add the two human archives, from the WGS record, if you want read QC
   host screening or primer design. Add the WGS record for whole-genome or species work, the RNA-seq
   record for RNA-seq.
2. **Unpack** each record into its own directory; the human archives into the core one. All archives
   of a record unpack into the same directory, so unzipping them in any order is safe.
3. **Check** what arrived: `md5sum -c md5sum.txt` from the package directory. The core package's
   human genomes and the RNA-seq package's indexes have their own lists (`host/<genome>.md5`, and
   `bwa_indexes.md5`, `minimap2_indexes.md5`, `salmon_index.md5`), so a `md5sum.txt` passes on a
   download that left the optional archives out. The WGS package's `md5sum.txt` covers its index
   archives too, so there it fails unless both were taken.
4. **Build the indexes that are not shipped**, in the workflows' container so the tools match:

   ```bash
   assets/reference_setup/build_reference_indexes.py --plan \
         plasmodium_genome_refs_v1 plasmodium_wgs_resources_v1 plasmodium_rnaseq_refs_v1
   ```

   `--plan` prints what it would build with per-artifact size, memory and time, says which artifacts
   this machine does not have the memory for and which archive to download instead, and exits. Drop
   `--plan` to build. Give the packages together and the six `final_refs/` genomes and their bwa
   indexes are linked into the core package instead of built twice. The per-package
   `setup_genome_refs.sh` and `setup_resource_dir.sh` do the same for one package each and also check
   the md5s.
5. **Point the workflows at the directories** — one flag per package, below.

Download speed is the slow part, not the building: Zenodo ran at 1.2 MB/s on one connection and
4.9 MB/s over four from njh, so the 484 MB core zip is 1.5 to 6 minutes and the 11.3 GB WGS minimap2
archive is between half an hour and two and a half hours. Several indexes are faster to build than to
fetch, which is why they are not shipped.

## How each workflow finds its references

Three resolvers, one per package, all with the same shape: a directory flag plus a per-file flag that
overrides it.

| resolver | flag | how the directory maps to params |
|---|---|---|
| `lib/GenomeRefs.groovy` | `--genome_ref_dir` with `--species` | `genomes.tsv`: genome, species, primary, fasta, gff, drug resistance table |
| `lib/PlasmodiumResources.groovy` | `--plasmodium_resource_dir` | `manifest.tsv`: `param<TAB>path`, written by the build script |
| `lib/RnaseqRefFiles.groovy` | `--rnaseq_ref_files_dir` | fixed names, listed in `EXPECTED` |

| workflow | package | how |
|---|---|---|
| `illumina_read_qc.nf` | core (+ a human genome) | `GenomeRefs.resolve` |
| `illumina_clustering.nf`, `nanopore_clustering.nf` | core | `GenomeRefs.resolve` |
| `pathweaver_extract_regions.nf` | core | `GenomeRefs.resolveSingleGenome` |
| `multigene_kmer_extraction.nf` | core | `--genome_ref_dir` + `--species pf` gives `kmer_sets/multigene` |
| `plasmodium_species_screen.nf` | WGS | `PlasmodiumResources.resolve` |
| `wgs_bam_species_screen.nf` | WGS | `PlasmodiumResources.resolve` |
| `wgs_preprocess_plasmodium.nf` | WGS (+ core, for `final_refs/`) | `PlasmodiumResources.resolve` |
| `wgs_preprocess_one_species.nf`, `wgs_host_depletion.nf` (named `*_pf.nf` until December 2026) | WGS | `PlasmodiumResources.resolve`, plus `finalGenome` for the one reference `wgs_preprocess_one_species.nf` maps to |
| `rnaseq_process_pf.nf` | RNA-seq | `RnaseqRefFiles.resolve` |

## The audit: shipped, built, or an optional download

`assets/reference_setup/reference_artifacts.tsv` is the machine-readable version of this table, one
row per artifact, with the command, size, memory and wall time of everything that is built. Figures
marked *measured* come from a recorded run; the rest are estimates that scale with the input.

### Core genome references

| artifact | state | notes |
|---|---|---|
| 20 *Plasmodium* genomes, GFFs, drug resistance tables | shipped | the files `genomes.tsv` names |
| `kmer_sets/multigene`, `kmer_sets/rnaseq`, `hmms/` | shipped | other groups' work or long analyses, not indexes |
| 2bit, blast database, bowtie2, bwa, faidx of each genome | **built** | about 3.5 minutes for all 20 on 48 cores |
| the two human genomes and annotations | optional download | published with the WGS record, into `host/` |
| 2bit and blast database of each human genome | **built** | about 6.5 GB each; read QC and primer design need no more than these two |

### WGS resources

| artifact | state | notes |
|---|---|---|
| the two host filter genomes, contaminant filter, separation genome, species k-mer database | shipped | 2.6 GB in all |
| `final_refs/` (Pf3D7, PvP01, PmUG01, Poc221, Pow222, PkH) | shipped, or **linked** | byte-identical by md5 to the same six in the core package; given both packages they are symlinked, not shipped twice |
| bwa indexes of the filter genomes | **built** or optional download | 66 min for the big ones, 4-6 GB of memory, single-threaded (*measured*); `..._human_bwa_indexes.zip`, 7.6 GB |
| minimap2 indexes of the filter genomes | **built** or optional download | 7 min 15 s each at 12 threads but **22.5 GB of memory** (*measured*); `..._human_minimap2_indexes.zip`, 11.3 GB |
| bwa indexes of everything else | **built** | minutes each |

The memory, not the time, is why the minimap2 archive exists: a 16 GB machine cannot build those two
indexes at all, and `build_reference_indexes.py` says so before it starts rather than failing twenty
minutes in.

### RNA-seq references

| artifact | state | notes |
|---|---|---|
| host1 and host2 filter genomes, contig lists | shipped | |
| k-mer tables, HMMs, single-cell reference, `pf_genome.fasta.gz` | shipped | |
| `salmon_build/gentrome_dual.fa.gz`, `decoys_dual.txt` | shipped | 1.1 GB; what the salmon index is built from |
| the salmon index | **built** or optional download | 11 min 17 s at 16 threads, 16.4 GB peak, 9.6 GB (*measured*, arwen 2026-12-18) |
| bwa and minimap2 indexes of host1 and host2 | **built** or optional download | host1's minimap2 index needs 21.5 GB, which is what its archive is for |

53.18 GB of the 68 GB the three packages take when built is index that can be rebuilt: 29.58 GB of
minimap2 indexes, 20.12 GB of bwa indexes, 3.48 GB of 2bit and blast databases. That is the argument
for shipping ingredients: the download is the expensive part.

## The salmon index, which is the one index with a version problem

salmon refuses an index built by another version of itself. Not only another major version: 2.11.0
rejects a 2.8.0 index because the index format went from v2 to v3, and 1.x and 2.x share nothing.
Shipping the finished index therefore pins the package to one salmon, and the mismatch used to
surface as a run that died at the first quant with an unhelpful error (seen 2026-11-15, when an
unpinned conda `salmon` in the elucidator image moved to 2.11.0).

Three things now cover it:

1. **The package ships the ingredients**, `salmon_build/gentrome_dual.fa.gz` and `decoys_dual.txt`,
   1.1 GB against the 9.6 GB index.
2. **`build_reference_indexes.py` builds it under the version that built it**, `salmon_index_<version>`,
   with `salmon_index` a relative symlink to it, so several versions sit side by side and an index
   downloaded under the plain name is moved aside rather than overwritten (the manifest's
   `version_cmd` column).
3. **The workflow checks and rebuilds it itself.** `RNASEQ_SALMON_INDEX_CHECK` asks the salmon in the
   container whether it can read the index given — the only version that matters, and the one no
   pre-flight check on the host can know — and `RNASEQ_SALMON_INDEX_BUILD` builds a new one when it
   cannot, publishing it as `salmon_index_<version>` beside the old one.
   `--rnaseq_salmon_index_rebuild false` turns that off and brings back the old behaviour, a hard
   error from `RnaseqRefFiles.checkSalmonIndex`.

**The gentrome's order matters.** salmon breaks ties between equally good transcripts by their order
in the gentrome, so the human transcripts come first; built the other way round, Pf counts on raw
reads moved by 0.15-1.7% (arwen, 2 samples, 2026-12-18). `host2_genome.fasta` holds them the other
way round, so `make_salmon_gentrome.sh` reorders rather than concatenating. That script also makes
the gentrome from the packages' own files when `salmon_build/` is missing: the human and Pf
transcripts are both inside `host2_genome.fasta` (`host2_remove_contigs.txt` names the human half),
the Pf decoys are `pf_genome.fasta.gz`, and the core package's NCBI `host/GRCh38.p14.fasta` stands in
for GENCODE's genome once its IUPAC ambiguity codes are written as N — 702 of its 706 decoy sequences
are then identical to GENCODE's (`KI270825.1`, `KI270721.1`, `KI270734.1`, `KI270752.1` differ,
481 kb), and two samples quantified against an index built that way gave the same Pf counts as the
shipped index.

The joint quant's salmon index is a different thing: it is built inside the workflow on every run,
per sample, from the Pf transcripts plus that sample's PathWeaver contigs
(`modules/local/rnaseq_joint_quant/main.nf`). It needs nothing human and no salmon version can stale
it.

## What is still missing

Code and packaging, in rough order of how much they matter:

1. **The published packages do not match this document.** `/tank/data/plasmodium/plasmodium_wgs_resources/v1`
   still has `host_genomes/`, and the RNA-seq `v1` has no `salmon_build/` — its gentrome and decoy
   list are on arwen beside the old index, at
   `/data/general/nhathaway/projects/rna_seq_var_2025_10_21/illumina/refs/dual_hs38_pf3d7/`. Both
   packages need rebuilding before the records are published.
2. ~~The RNA-seq package has no build script, no setup script, no `md5sum.txt` and no
   `genome_sources.tsv`.~~ **Done 2026-12-21:** `build_rnaseq_refs.sh` assembles the directory from
   arwen's sources the way the other two do — every copy checked against its source's md5 — and writes
   `genome_sources.tsv`, four archives and one checksum list per archive, so a download that skipped
   the indexes still passes `md5sum -c md5sum.txt`. It takes the k-mer tables and HMMs from the core
   package rather than from the old RNA-seq tree, which settles gap 6 for anything built from now on.
   **It has not been run:** the archive split and the salmon version parse were checked against
   synthetic file lists, but the rest needs njh or arwen, where the sources are. There is still no
   `setup_rnaseq_refs.sh`; `reference_setup/build_reference_indexes.py`, which the package now
   carries, does that job for all three packages.
3. ~~The build scripts do not copy `assets/reference_setup/` into the packages.~~ **Done 2026-12-21:**
   all three do, so the builder reaches anyone who downloads one.
4. ~~`wgs_preprocess_one_species.nf` and `wgs_host_depletion.nf` do not accept
   `--plasmodium_resource_dir`.~~ **Done 2026-12-21:** both resolve through
   `PlasmodiumResources.resolve` like their species-aware sibling, and `wgs_final_genome_fasta_fnp` is
   a group of its own. The one reference `wgs_preprocess_one_species.nf` maps to comes from
   `PlasmodiumResources.finalGenome`: its own flag or a manifest row if either names one, else the
   `--species` row of the packaged `final_refs.tsv`, matched case-insensitively. The package covers
   six species, so naming one of them in `manifest.tsv` would be wrong for a *P. vivax* run — deriving
   it from `--species` is what lets the published `v1` work unchanged, with no new manifest row.
   **`--species` has no default here** (Nick, 2026-12-21): nothing in the package says which species a
   run is about, so assuming *P. falciparum* in a workflow that can map to any of the six would be a
   silent wrong answer. With no `--species` and no `--wgs_final_genome_fasta_fnp` the run stops and
   lists the species the table has; a species the table does not have does the same.
   Checked with `-preview` runs against a synthetic resource directory: resolved from the directory
   alone, overridden by the flag, a missing species named, a missing index file reported, and the
   old all-flags form still working.
5. **Nothing resolves the core package's `hmms/`.** The models are shipped and documented, but a gene
   set's HMM only reaches PathWeaver through the `hmm` column of `--mke_pathweaver_gene_overrides`
   or, for RNA-seq, through `--rnaseq_joint_quant_hmms` and `hmm_<set>.txt[.gz]` in the RNA-seq
   directory.

   *Proposed, deferred 2026-12-21 (Nick: hold off).* Mirror the RNA-seq convention, which already
   does this (`RnaseqRefFiles` resolves `hmm_<set>.txt[.gz]` per PathWeaver set, and its default sets
   `vars,rifins,stevors,surfins` match the package's file names exactly): a `mke_kmer_hmms_dir` param
   defaulting to `hmms/` of `--genome_ref_dir`, the same shape as `mke_kmer_set_dir` defaulting to
   `kmer_sets/multigene`, with precedence override column → `--mke_kmer_hmms_dir` → `--genome_ref_dir`
   → none, so nothing that runs today changes. **Match set names exactly and never approximately:**
   the multigene sets are named from `setInfo.tsv` and include `rifinsExon2` and `pfmsp1`, which must
   not pick up `hmm_rifins.txt` — an exon-2 set is not the full rifin model. Sets whose names do not
   match keep the override. The eventual better answer is an `hmm` column in `setInfo.tsv` so each set
   declares its own model, but that file is written by
   `elucidator findUniqKmersFromGenomeSubRegionsMultiple`, so it needs a change there and rebuilt
   k-mer sets. The four alternate var models (`hmm_vars_subdomains`, `_intron1`, `_protein`,
   `_subdomains_protein`) are variants of the same `vars` set rather than sets of their own, so they
   stay override-only either way.
6. **Two sets of files are shipped twice**, and in the published package the RNA-seq copies are
   *older*: its `hmm_stevors.txt` is the March 2022 build against the core package's May 2024 one, and
   its two k-mer tables are the same files as `kmer_sets/rnaseq/`. `build_rnaseq_refs.sh` now takes
   both from the core package, so a directory built from today holds the same bytes — but they are
   still shipped twice, and the published `v1` still has the March 2022 HMM. Dropping them from the
   RNA-seq package and naming the core package as a dependency is the other way to settle it.
7. **The WGS index archives are still called `*_human_bwa_indexes.zip` and
   `*_human_minimap2_indexes.zip`**, which reads oddly now that the directory says filter. Renaming
   them was not decided; it costs a re-upload.
8. **`processing_sctransform.R`, which made `single_cell_seurat.rds`, is not in this repository.**
   `PROVENANCE.md` describes what it did in enough detail to repeat, but the script itself lives
   outside the package and outside the pipeline.

Provenance that is recorded and checked, for contrast: every genome in the core and WGS packages has
a row in `genome_sources.tsv` with its accession, where it was used and what was changed; both
packages' `PROVENANCE.md` record the commands and state which outputs were verified to rebuild
byte-identically; and the RNA-seq package's genomes, decoy list and gentrome were checked to rebuild
byte-identically in December 2026.
