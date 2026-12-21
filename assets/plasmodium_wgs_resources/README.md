# Plasmodium WGS resource files

Every reference file that elucidatornf's *Plasmodium* species workflows need, in one directory. It covers *P. falciparum*
(pf), *P. vivax* (pv), *P. malariae* (pm), *P. ovale curtisi* (poc), *P. ovale wallikeri* (pow) and *P. knowlesi* (pk).

## Setup after downloading

There are three archives, which unpack into the same `plasmodium_wgs_resources_v1/`:

| archive | size | what |
|---|---|---|
| `plasmodium_wgs_resources_v1.zip` | 2.6 GB | everything but the bwa and minimap2 indexes; always needed |
| `plasmodium_wgs_resources_v1_human_bwa_indexes.zip` | 7.6 GB | the bwa indexes of the two human genomes; optional, saves over an hour of building |
| `plasmodium_wgs_resources_v1_human_minimap2_indexes.zip` | 11.3 GB | the minimap2 indexes of the two human genomes; optional, but building them needs 22 GB of memory |

```bash
unzip plasmodium_wgs_resources_v1.zip
unzip plasmodium_wgs_resources_v1_human_bwa_indexes.zip        # optional
unzip plasmodium_wgs_resources_v1_human_minimap2_indexes.zip   # optional
```

`setup_resource_dir.sh` then checks the files and builds the indexes that aren't there. Run it with the bwa and minimap2 that will
do the mapping, such as in the workflows' container:

```bash
apptainer exec oras://ghcr.io/nickjhathaway/elucidator-sif:develop bash plasmodium_wgs_resources_v1/setup_resource_dir.sh
```

```bash
docker run --rm -u $(id -u):$(id -g) -v "$PWD":"$PWD" -w "$PWD" nickjhathaway/elucidator:develop bash plasmodium_wgs_resources_v1/setup_resource_dir.sh
```

On a busy 48-core server (`-t 4 -j 2`, the defaults) this took about 9 minutes with both optional archives, 11 minutes with only the
bwa one and 1 h 26 min with neither. The finished directory takes 42 GB of disk.

**Memory:** building a human minimap2 index peaks at 20-22 GB, whether with 1 or 4 threads, while mapping with one takes about 12 GB.
A machine with less than 24 GB needs the minimap2 archive.

If the directory is on a network filesystem, add `-w /local/scratch/dir` to build the indexes on a local disk (20 GB free) and move
them into place when done; in a container, that directory has to be bound too (`-B` for apptainer, `-v` for docker).

## Using it

```bash
nextflow run elucidatornf/wgs_preprocess_plasmodium.nf \
      --input_fastq_dir fastq/ \
      --plasmodium_resource_dir /path/to/this/directory \
      --outdir wgs_preprocessed
```

`plasmodium_species_screen.nf` and `wgs_bam_species_screen.nf` take the same `--plasmodium_resource_dir`. The directory can be
moved or copied anywhere: no file in it refers to a path outside it.

## Contents

| path | what |
|---|---|
| `manifest.tsv` | which file each workflow param gets, relative to this directory |
| `host_genomes/*-T2T-CHM13v2.0_mycoplasma.*`, `T2T-CHM13v2.0_human_myco_chroms.txt` | first host filter: the six species' pan-genomes + masked T2T-CHM13v2.0 + mycoplasma, and the human and mycoplasma contigs to remove |
| `host_genomes/*-GRCh38.p14_mycoplasma.*`, `GRCh38.p14_human_myco_chroms.txt` | second host filter: the same with GRCh38.p14 |
| `host_genomes/masks/` | human regions masked because simulated *Plasmodium* reads map to them, and the Illumina adapter sequence masked in the pan-genomes |
| `contam_filter/` | reagent contaminant filter: the separation genome + 25 bacteria + mycoplasma, and the contigs to remove |
| `separation_genome/` | parasite-only genome that pairs of a co-infected sample are assigned to species with, and its contig → species table |
| `species_kmer_db/` | species k-mer screen database (canonical 31-mers unique to each species) |
| `final_refs/`, `final_refs.tsv` | the reference each species' reads are mapped to: Pf3D7, PvP01, PmUG01, Poc221, Pow222, PkH |
| `genome_sources.tsv` | every genome used: accession, where it was used, what was changed, and its keys in `references.bib` |
| `PROVENANCE.md` | how each genome in this package was built from those assemblies, with the commands |
| `references.bib` | the publications and data records to credit |
| `setup_resource_dir.sh` | checks the files and builds missing indexes |
| `md5sum.txt` | checksums of every other file; check with `md5sum -c md5sum.txt` |

The workflows need a bwa index beside every genome, and a minimap2 index (made with `-x sr`) beside the host and contaminant filter
genomes. bwa-mem2 indexes are a different format and don't work.

## How the genomes were made

- **Pan-genomes.** Each species starts from one reference (Pf3D7, PvP01, PmUG01, PocGH01, PowCR01, PkH). Blocks of at least
  250 bp made of 31-mers the genome doesn't have yet are added from the other assemblies. Contigs named
  `<contig>-<start>-<end>` are these blocks. Human-like sequence, human-like small contigs and Illumina adapter sequence were
  removed or replaced with N.
- **Human.** Low-complexity sequence is masked with BBMap's `bbmask.sh window=80 entropy=0.70 ke=5`, then every 1 kb bin where
  50x of simulated 150 bp pairs (BBMap's `randomreads.sh`) from any one *Plasmodium* assembly reaches 10x depth.
- **Separation genome.** The pan-genomes' nuclear contigs plus one mitochondrion and one apicoplast per species. These are
  rotated to the same start and padded with their own first 300 bp (`*_rotpad`).
- **k-mer database.** k-mers from placed chromosomes at least two edits from every other species, human and Illumina adapters,
  without multigene families and chromosome ends, sampled 1 in 10.

## Credit

This package only repackages other groups' genomes. If you use it, please cite the genomes' original publications:
`genome_sources.tsv` lists them per genome and `references.bib` has the entries. Some contaminant genomes have no known
publication, so their entries are the NCBI records. The sequences stay under the terms of their original sources.
