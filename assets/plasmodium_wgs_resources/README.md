# Plasmodium WGS resource files

Every reference file that elucidatornf's *Plasmodium* species workflows need, in one directory. It covers *P. falciparum*
(pf), *P. vivax* (pv), *P. malariae* (pm), *P. ovale curtisi* (poc), *P. ovale wallikeri* (pow) and *P. knowlesi* (pk).

## Setup after downloading

Three archives unpack into the same `plasmodium_wgs_resources_v1/`:

| archive | size | what |
|---|---|---|
| `plasmodium_wgs_resources_v1.zip` | 2.6 GB | everything but the bwa and minimap2 indexes; always needed |
| `plasmodium_wgs_resources_v1_human_bwa_indexes.zip` | 7.6 GB | the bwa indexes of the two host filter genomes; optional, saves over an hour of building |
| `plasmodium_wgs_resources_v1_human_minimap2_indexes.zip` | 11.3 GB | the minimap2 indexes of the two host filter genomes; optional, but building them needs 22 GB of memory |

```bash
unzip plasmodium_wgs_resources_v1.zip
unzip plasmodium_wgs_resources_v1_human_bwa_indexes.zip        # optional
unzip plasmodium_wgs_resources_v1_human_minimap2_indexes.zip   # optional
```

Two more archives here belong to the genome reference package and unpack into *its* directory, not this one. They
hold the plain, unmasked human genomes, which WGS work needs for read QC and which the masked filter genomes here are
built from; they are published with this record so that a download of only the *Plasmodium* references does not have
to carry 2 GB of human genome:

| archive | size | what |
|---|---|---|
| `plasmodium_genome_refs_v1_human_GRCh38.p14.zip` | about 1 GB | unmasked GRCh38.p14 and its annotation, into `plasmodium_genome_refs_v1/host/` |
| `plasmodium_genome_refs_v1_human_T2T-CHM13v2.0.zip` | about 1 GB | unmasked T2T-CHM13v2.0 and its annotation, into the same place |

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

`plasmodium_species_screen.nf`, `wgs_bam_species_screen.nf`, `wgs_preprocess_one_species.nf` and `wgs_host_depletion.nf` take the same
`--plasmodium_resource_dir`. The two single-species ones use the host filters, and `wgs_preprocess_one_species.nf` maps to the reference `final_refs.tsv` gives for
`--species`, which has to be named since this directory covers six of them; host depletion needs no parasite reference at all. The directory can be
moved or copied anywhere: no file in it refers to a path outside it.

## Contents

| path | what |
|---|---|
| `manifest.tsv` | which file each workflow param gets, relative to this directory |
| `host_genomes/*-T2T-CHM13v2.0.*`, `T2T-CHM13v2.0_host_chroms.txt` | first host filter: the six species' pan-genomes + masked T2T-CHM13v2.0 (with its chrM), and the host contigs to remove. No mycoplasma: it is in the contaminant filter alone, so the host counts are host only |
| `host_genomes/*-GRCh38.p14.*`, `GRCh38.p14_host_chroms.txt` | second host filter: the same with GRCh38.p14 |
| `host_filter_genomes/masks/` | human regions masked because simulated *Plasmodium* reads map to them, and the Illumina adapter sequence masked in the pan-genomes |
| `contam_filter/` | reagent contaminant filter: the separation genome + 25 bacteria + the two mycoplasmas, and the 54 contigs to remove. On by default (`--wgs_contam_filter`), and the only pass that removes mycoplasma |
| `separation_genome/` | parasite-only genome that pairs of a co-infected sample are assigned to species with, and its contig → species table |
| `host_residual_filter/` | **not shipped — assembled after download** by `make_host_residual_genome.sh`: the separation genome above joined with an *unmasked* host genome (for human, `plasmodium_genome_refs_v1/host/T2T-CHM13v2.0.fasta`), every contig labelled only `parasite` or `host`. It removes the host reads the cross-masked filter genomes cannot. Both halves already ship, so the join is built rather than carried |
| `species_kmer_db/` | species k-mer screen database (canonical 31-mers unique to each species) |
| `final_refs/`, `final_refs.tsv` | the reference each species' reads are mapped to: Pf3D7, PvP01, PmUG01, Poc221, Pow222, PkH |
| `genome_sources.tsv` | every genome used: accession, where it was used, what was changed, and its keys in `references.bib` |
| `PROVENANCE.md` | how each genome in this package was built from those assemblies, with the commands |
| `references.bib` | the publications and data records to credit |
| `setup_resource_dir.sh` | checks the files and builds missing indexes |
| `md5sum.txt` | checksums of every other file; check with `md5sum -c md5sum.txt` |

Every genome here has had host-contaminated contigs dropped and short host inserts replaced with N, and host1
carries the human mitochondrion that the NCBI T2T assembly does not include; see `PROVENANCE.md` §2b.

The workflows need a bwa index beside every genome, and a minimap2 index (made with `-x sr`) beside the host and contaminant filter
genomes. bwa-mem2 indexes are a different format and don't work.

## How the genomes were made

- **Host contamination.** Six pan-genome contigs are host sequence that was assembled into a *Plasmodium*
  assembly, and twelve short host inserts sit inside genuine parasite contigs; host reads map to these with a
  perfect score and so are labelled parasite and never removed. They are dropped and masked respectively in
  every genome here. Ten of the twelve contaminated PkH contigs are macaque, the host that line is passaged in.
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
