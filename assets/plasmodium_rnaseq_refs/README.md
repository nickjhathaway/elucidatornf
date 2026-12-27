# Plasmodium RNA-seq reference files

> **These files are a subtree of one reference tree.** Since 2026-12-24 the three reference packages
> unpack into a single root, `plasmodium_refs_v1/`, which both `--genome_ref_dir` and
> `--plasmodium_resource_dir` point at. The root's `manifest.tsv` names every file any workflow needs,
> by a path relative to the root, so the host and contaminant filters are shared rather than copied and
> a parasite-only download is about 1 GB. Run `setup_reference_tree.sh` at the root once after
> unpacking. See [docs/design/reference_packages.md](../../docs/design/reference_packages.md) for the
> layout, the five archives and what changed.

The reference files that elucidatornf's *P. falciparum* RNA-seq workflow (`rnaseq_process_pf.nf`) needs, in one
directory, for `--rnaseq_ref_files_dir`. About 23 GB.

```bash
nextflow run elucidatornf/rnaseq_process_pf.nf \
      --input_fastq_dir fastq/ \
      --rnaseq_ref_files_dir /path/to/this/directory \
      --outdir rnaseq_out
```

Each file can also be given on its own with its own flag, which then wins over the directory, so one of them can be
swapped without rebuilding anything (`lib/RnaseqRefFiles.groovy` has the flag for each). Every input is checked before
the workflow starts.

## Contents

| path | param it fills | what |
|---|---|---|
| `allPfPvPmPocPowPk_maxcrossmasked-T2T-CHM13v2.0.fasta` (+ bwa `.amb .ann .bwt .pac .sa`, `.mmi`) | `--rnaseq_host1_filter_genome_fasta_fnp` | first host filter, the same genome the WGS package ships: the six-species pan-genome and the cross-masked human T2T-CHM13v2.0 |
| `T2T-CHM13v2.0_host_chroms.txt` | `--rnaseq_host1_filter_contigs_fnp` | the 25 human contigs whose reads are removed |
| `allPfPvPmPocPowPk_reagent_contaminants_mycoplasma.fasta` (+ bwa indexes, `.mmi`) | `--rnaseq_contam_filter_genome_fasta_fnp` | the reagent-contaminant and mycoplasma filter, shared with the WGS package; on by default |
| `contam_myco_chroms.txt` | `--rnaseq_contam_filter_contigs_fnp` | the contaminant and mycoplasma contigs whose reads are removed |
| `host2_genome.fasta` (+ bwa indexes, `.mmi`) | `--rnaseq_host2_filter_genome_fasta_fnp` | second host filter, at the transcript level: Pf3D7 cDNA + GENCODE v49 human transcripts |
| `host2_remove_contigs.txt` | `--rnaseq_host2_filter_contigs_fnp` | the 533,740 human transcript names to remove |
| `salmon_index/` | `--rnaseq_salmon_index` | salmon index of human + Pf transcripts with both genomes as decoys. Built from `salmon_build/` by the setup, or downloaded; a symlink to the `salmon_index_<version>` that is current |
| `salmon_build/gentrome_dual.fa.gz`, `decoys_dual.txt` | - | what that index is built from, 1.1 GB. See *salmon version*, below |
| `pf_genome.fasta.gz` | `--rnaseq_pf_genome_fnp` | Pf3D7 genome, the decoys for rebuilding a joint-quant salmon index |
| `kmer_filter_table.tsv.gz`, `nonUniqueKmers_...` | `--rnaseq_kmer_filter_table_fnp` | rRNA, mycoplasma and rest-of-genome k-mers, for dropping rRNA reads |
| `kmer_sort_table.tsv.gz`, `nonUniqueKmers_...` | `--rnaseq_kmer_sort_table_fnp` | 58 gene sets, mycoplasma and rest of genome, for sorting reads by gene family |
| `hmm_rifins.txt`, `hmm_stevors.txt`, `hmm_surfins.txt`, `hmm_vars.txt.gz` | `--rnaseq_joint_quant_hmms` | the multigene-family models the joint quantification uses |
| `single_cell_seurat.rds` | `--single_cell_seurat_r_object_fnp` | the NF54 single-cell reference the stage composition is estimated against |
| `md5sum.txt`, `bwa_indexes.md5`, `minimap2_indexes.md5`, `salmon_index.md5` | - | one checksum list per archive, so a download that left the optional parts out still checks out: `md5sum -c md5sum.txt` |
| `genome_sources.tsv` | - | where every genome, transcript set and data set came from: accession, what it is used in, what was changed |
| `reference_setup/` | - | `build_reference_indexes.py`, which builds whichever indexes a download does not have |

A `nonUniqueKmers_<table>` file is read together with its table, so the two have to stay in the same directory.

`PROVENANCE.md` records how each of these was made, and `references.bib` the publications to cite. The human and
*Plasmodium* genomes, the transcript sets, the Malaria Cell Atlas data and SILVA are other groups' work: please cite
them.

## Overlap with the core reference package

The k-mer tables and the HMMs are also in the core *Plasmodium* genome reference package, and `build_rnaseq_refs.sh`
copies them from it, so the two packages hold the same bytes: the k-mer tables are its `kmer_sets/rnaseq/`, and the
four HMMs are four of its `hmms/`. A package built before 2026-12-21 has older HMMs here instead -
`hmm_stevors.txt` was the March 2022 build against the core package's May 2024 one - so check them against
`hmms/` if you have both. The core package also holds var sub-domain, protein and intron models that are not here.

## How it is built, and what to download

`build_rnaseq_refs.sh <out dir> [archive dir]` makes the directory: it copies every file, checks each copy against
its source's md5, writes the checksum lists, and with an archive directory writes four zips that all unpack into the
same `plasmodium_rnaseq_refs_<name>/`:

| archive | about | what to do without it |
|---|---|---|
| `plasmodium_rnaseq_refs_<name>.zip` | the genomes, transcripts, tables, HMMs, single-cell reference and `salmon_build/` | nothing: this one is always needed |
| `..._host_bwa_indexes.zip` | the bwa indexes of the two host filter genomes | `reference_setup/build_reference_indexes.py` builds them, host1 in about 55 minutes |
| `..._host_minimap2_indexes.zip` | their minimap2 indexes | the same, 7 minutes each - but host1's needs 21.5 GB of memory, which is what this archive is for |
| `..._salmon_index.zip` | the salmon index, as `salmon_index_<version>` with `salmon_index` pointing at it | the setup builds it from `salmon_build/` in 11 minutes, and the workflow builds it for itself if it has to; see *salmon version* |

Check each with its own list from the package directory: `md5sum -c md5sum.txt`, and `bwa_indexes.md5`,
`minimap2_indexes.md5` or `salmon_index.md5` for whichever of the others were taken. `md5sum.txt` covers the first
archive only, so it passes on a download that skipped the indexes.

## Credit

The genomes, annotations and data this is built from are other groups' work. Please cite them: GENCODE
(`mudge2025_gencode`) and GRCh38.p14 (`schneider2017_grch38`) for the human transcripts and genome, T2T-CHM13v2.0
(`nurk2022_t2t_chm13`, `rhie2023_t2t_y`) for the masked host genome, Ensembl Genomes (`yates2022_ensembl_genomes`) and
Pf3D7 (`gardner2002_pf3d7`) for the *P. falciparum* transcripts and genome, Otto et al. (`otto2018_pf_longread`) for
the assemblies in the pan-genome, and the Malaria Cell Atlas (`howick2019_malaria_cell_atlas`,
`dogga2024_pf_sexual_atlas`) for the single-cell reference. If you use the var HMMs, also cite Rask et al.
(`rask2010_var_domains`). `references.bib` has the entries.

## salmon version

**salmon refuses an index built by any other version of salmon** — not just another major version. 2.11.0 rejects an
index built by 2.8.0, because the index format went from v2 to v3, and 1.x and 2.x cannot read each other's at all.
A shipped index therefore pins the package to one salmon.

So this package ships `salmon_build/` — the gentrome and the decoy list, 1.1 GB — and the setup builds the index from
them with whatever salmon is going to do the quantifying, which takes **about 11 minutes at 16 threads** (16.4 GB of
memory, 9.6 GB of index, measured on arwen in December 2026). The index goes to `salmon_index_<version>` with
`salmon_index` pointing at it, so several can sit side by side and a salmon change costs a rebuild rather than a
failed run:

```bash
elucidatornf/assets/reference_setup/build_reference_indexes.py --only rnaseq_refs/salmon_index .
```

Run it in the workflow's container, where salmon is pinned. `plasmodium_rnaseq_refs_v1_salmon_index.zip` is the
finished index as an optional download for anyone who would rather not spend the 11 minutes, or whose machine has
less than 16.4 GB free.

**The workflow does this for itself too.** `rnaseq_process_pf.nf` asks the salmon in its container whether it can read
the index it was given and, when it cannot, builds one from `salmon_build/` and publishes it here as
`salmon_index_<version>` before quantifying anything, so an image with a different salmon costs 11 minutes instead of a
failed run. `--rnaseq_salmon_index_rebuild false` turns that off and goes back to failing before the run starts.

The shipped index was built with **salmon 2.8.0** (19 October 2026), k=31, 523,292 references of which 722 are decoys.
`PROVENANCE.md` records how the gentrome was made and, if it ever has to be rebuilt, what to watch: the human
transcripts must come first in it, or Pf counts shift slightly.
