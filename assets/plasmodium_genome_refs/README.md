# Plasmodium reference files

The reference files that elucidatornf's workflows and elucidator's primer pool design use, in one directory: 20 *Plasmodium* genomes
from the six human-infecting species (*P. falciparum*, *P. malariae*, *P. vivax*, *P. knowlesi*, *P. ovalecurtisi* and
*P. ovalewallikeri*) with their annotations, *P. falciparum* drug resistance positions, k-mer sets and HMMs for multigene families, and
the host, contaminant, WGS and RNA-seq resources. It is published as eight archives, so you only download what you need.
It replaces the files of <https://github.com/nickjhathaway/plasmodium_genomes>.

## What to download

| to run | archives |
|---|---|
| amplicon and MIP clustering (Illumina or nanopore), PathWeaver, variant calling on haplotypes | `core` |
| multigene k-mer extraction, or the var, rifin, stevor and surfin HMMs | `core`, `multigene` |
| the WGS workflows | `core`, `wgs`, `host_filter`, `host_residual_filter` |
| the RNA-seq workflow | `core`, `multigene`, `rnaseq`, `rnaseq_kmers`, `host_filter` |
| read QC or primer design against the human genome | add `human` |

| archive | download | what |
|---|---|---|
| `plasmodium_refs_v1_core.zip` | 0.15 GB | the genomes, annotations, drug resistance positions, tables and setup scripts; always needed |
| `plasmodium_refs_v1_multigene.zip` | 0.09 GB | `hmms/` and `kmer_sets/multigene/` |
| `plasmodium_refs_v1_rnaseq_kmers.zip` | 0.25 GB | `kmer_sets/rnaseq/` |
| `plasmodium_refs_v1_host_filter.zip` | 1.1 GB | `host_filter_genomes/` and `contam_filter/`, the host and reagent contaminant filters |
| `plasmodium_refs_v1_host_residual_filter.zip` | 0.97 GB | `host_residual_filter/`, the second host filter of the WGS workflows |
| `plasmodium_refs_v1_wgs.zip` | 0.56 GB | `wgs_resources/`: species screen, species separation and VQSR resources |
| `plasmodium_refs_v1_rnaseq.zip` | 2.1 GB | `rnaseq_resources/`: the transcript filter, what the salmon index is built from, the single-cell reference |
| `plasmodium_refs_v1_human.zip` | 2.1 GB | `host/`: GRCh38.p14 and T2T-CHM13v2.0, unmasked, with annotations |

To download on a server, set `RECORD` to the number at the end of the Zenodo record's address and list the archives you need:

```bash
RECORD=<number>
for a in core multigene; do wget -c "https://zenodo.org/records/$RECORD/files/plasmodium_refs_v1_$a.zip"; done
```

Run the same commands again to resume an interrupted download. A link copied from the record's page ends in `?download=1`; leave that
off, or `wget` makes it part of the file name. The page lists each archive's md5, to compare with `md5sum plasmodium_refs_v1_*.zip`.

## Setup after downloading

Unzip the archives in the same place. They all unpack into `plasmodium_refs_v1/`, and no two hold the same file:

```bash
for z in plasmodium_refs_v1_*.zip; do unzip -q "$z"; done
```

`setup_reference_tree.sh` then checks the files, writes `manifest.tsv` for the archives it finds and builds the indexes the tools look
for. **The workflows need it to have been run.** Run it in their container:

```bash
apptainer exec oras://ghcr.io/nickjhathaway/elucidator-sif:develop bash plasmodium_refs_v1/setup_reference_tree.sh
```

```bash
docker run --rm -u $(id -u):$(id -g) -v "$PWD":"$PWD" -w "$PWD" nickjhathaway/elucidator:develop bash plasmodium_refs_v1/setup_reference_tree.sh
```

If it reports a damaged file, unzip that file's archive again and rerun it. For a damaged index, delete the index and rerun it.

Run it again after adding an archive; it only builds what isn't there. With `core` alone it took 3.5 minutes on a busy 48-core server,
and the finished directory is 4.1 GB. The larger archives take longer:

- **`host_filter` needs 22 GB of memory** to build its minimap2 index, and about an hour for its bwa index. With less memory, build the
  `.mmi` on another machine and copy it beside its fasta; mapping with it takes about 12 GB.
- **`host_residual_filter`** has a bwa index of about the same size.
- **`rnaseq`** also needs a salmon index, which the setup script leaves to `reference_setup/build_reference_indexes.py` (11 minutes,
  16 GB of memory); see `rnaseq_resources/README.md`.
- **`human`** adds about 6.5 GB of indexes and files for each genome. `-p` leaves the human genomes unindexed.

On a network filesystem, add `-w /local/scratch/dir` to build on a local disk (20 GB free) and move the indexes into place when done. In a
container that directory has to be bound too (`-B` for apptainer, `-v` for docker).

## Contents

| path | what |
|---|---|
| `manifest.tsv` | which file each workflow parameter gets, for the files the workflows look up here. Written by the setup script from `manifests/`, one list per archive |
| `checksums/` | one md5 list per archive; the setup script checks the ones that are there |
| `genomes.tsv` | every genome: its species (`pf`, `pv`, `pm`, `poc`, `pow`, `pk` or `human`), whether it is that species' primary genome, and its files, relative to this directory |
| `genomes/` | the *Plasmodium* genomes, `<genome>.fasta` |
| `info/gff/` | their annotations, `<genome>.gff` |
| `info/pf_drug_resistant_aaPositions.tsv` | *P. falciparum* amino acid positions associated with drug resistance, as Pf3D7 transcripts |
| `info/pf_drug_resistant_aaPositions.bed`, `..._locs.tsv` | the Pf3D7 locations of those positions |
| `kmer_sets/multigene/` | *`multigene` archive.* 19-mers unique to each of 23 *P. falciparum* gene sets, for multigene k-mer extraction, with the regions (`beds/`) and sequences (`refs/`) they came from |
| `kmer_sets/rnaseq/` | *`rnaseq_kmers` archive.* The two k-mer tables of the RNA-seq workflow: `kmer_filter_table.tsv.gz` (rRNA, mycoplasma, rest of the genome) and `kmer_sort_table.tsv.gz` (58 gene sets, mycoplasma, rest of the genome) |
| `hmms/` | *`multigene` archive.* HMMER3 models of rifins, stevors, surfins and var domains; see the table below. The var domain models are based on Rask et al. 2010 (`rask2010_var_domains` in `references.bib`), the others were built by the author of elucidatornf |
| `host/` | *`human` archive.* The human genomes and annotations, kept apart because the tools use every genome in `genomes/` unless told which |
| `genome_sources.tsv` | where each genome came from, what was changed, and its keys in `references.bib` |
| `host_contamination.py` | finds and removes host sequence assembled into a parasite reference, and the annotation records on it; the genomes here have already been through it, see `PROVENANCE.md` |
| `references.bib` | the publications to credit |
| `PROVENANCE.md` | how every file that isn't a downloaded genome was made, with the commands |
| `setup_reference_tree.sh` | checks the files and builds missing indexes |
| `reference_setup/` | `build_reference_indexes.py`, which rebuilds whichever indexes a download does not carry |
| `host_filter_genomes/`, `contam_filter/`, `host_residual_filter/`, `wgs_resources/` | *Their own archives.* See `wgs_resources/README.md` |
| `rnaseq_resources/` | *`rnaseq` archive.* See `rnaseq_resources/README.md` |

### HMMs

| file | alphabet | models | what |
|---|---|---|---|
| `hmm_rifins.txt` | nucleotide | 2 | the rifin PEXEL + semiconserved + hypervariable region |
| `hmm_stevors.txt` | nucleotide | 1 | the stevor gene, from 100 bp upstream of the start codon |
| `hmm_surfins.txt` | nucleotide | 10 | surfin genes, one model per sequence-similarity group |
| `hmm_vars.txt.gz` | nucleotide | 37 | var domains (DBLa, CIDRa, ...), var2csa's own domains among them |
| `hmm_vars_intron1.txt.gz` | nucleotide | 38 | the same 37 plus a model of var intron 1 |
| `hmm_vars_subdomains.txt.gz` | nucleotide | 200 | the sub-domain types of those domains (DBLa1.1, DBLa2, ...) |
| `hmm_vars_protein.txt.gz` | amino acid | 37 | the var domains, translated |
| `hmm_vars_subdomains_protein.txt.gz` | amino acid | 200 | the var sub-domains, translated |

The nucleotide models are for `nhmmscan` (`elucidator runnhmmscan`), the amino acid ones for `hmmsearch`
(`elucidator runHmmsearch`). Both take a model file gzipped or not. Only the var models are split into domains, so a
hit from them names a domain of a gene, not a whole gene. `PROVENANCE.md` has how each was built.

Two genomes have short stretches replaced with N: PvP01 (2,106 bp, human-like or Illumina adapter sequence) and Pow222 (211 bp,
adapter). Contig names and coordinates are unchanged. The stretches overlap three genes, all in PvP01: PVP01_1400100, PVP01_0008990
and PVP01_0009150.

In the Poc221 and Pow222 annotations, 120 and 237 CDS lines have no parent transcript. They are left as they were downloaded.

The human genomes in `host/` are not masked. The WGS and RNA-seq workflows filter host reads with the masked copy in `host_filter_genomes/`.

Each k-mer table has a `nonUniqueKmers_<table>` beside it, which the tools read too, so keep the two together. The tables are made
from Pf3D7 with `elucidator findUniqKmersFromGenomeSubRegionsMultiple`. The RNA-seq ones also have the k-mers of *Mycoplasma orale*
and *Mycoplasma arginini*, added with `elucidator addToUniqKmersSet`.

## Using it

With `R=/path/to/plasmodium_refs_v1`:

| for | options |
|---|---|
| amplicon workflows, read QC, PathWeaver | `--genome_ref_dir $R --species pf` |
| multi-species amplicon panels | `--genome_ref_dir $R --species pf,pv`, the main species first |
| multigene k-mer extraction | `--genome_ref_dir $R` |
| the WGS workflows | `--plasmodium_resource_dir $R` |
| RNA-seq | `--rnaseq_ref_files_dir $R` |
| var domains of assembled contigs | `elucidator runnhmmscan --hmmModel $R/hmms/hmm_vars.txt.gz --fasta contigs.fasta --dout var_domains` |
| var domains of translated contigs | `elucidator runHmmsearch --hmmModel $R/hmms/hmm_vars_protein.txt.gz --fasta proteins.fasta --dout var_domains_protein` |
| elucidator primer pool design | `--unspecificAmplificationGenomes $R/host/GRCh38.p14.fasta` |

Any single file can be replaced with its own option, which wins over the directory: `--known_amino_acid_changes_fnp` for the drug
resistance positions (`none` turns them off), `--genome_dir` and `--gff_dir` for the genomes.

`genomes.tsv` is what `--species` reads: the genomes of each species, the one that variants are called against (`primary`) and its drug
resistance positions. An elucidatornf without `--genome_ref_dir` takes the paths one by one, such as
`--genome_dir $R/genomes --gff_dir $R/info/gff --vc_primary_genome Pf3D7`, and then uses every genome in `genomes/`.

SeekDeep, PathWeaver and elucidator programs that take `--genomeDir` use every genome in it. To use only some, add
`--selectedGenomes`, such as `--selectedGenomes Pf3D7,PfHB3`. The names for a species are in `genomes.tsv`:

```bash
awk -F'\t' '$2 == "pf" {print $1}' genomes.tsv | paste -sd, -
```

## Adding a genome

Put `<genome>.fasta` in `genomes/` and `<genome>.gff` in `info/gff/`, with the same contig names in both, add a row to
`genomes.tsv`, and run `setup_reference_tree.sh` again, which only builds the missing indexes.

## Credit

The genomes in this package are other groups' work. If you use them, please cite the genomes' original publications:
`genome_sources.tsv` lists them per genome and `references.bib` has the entries. If you use the var HMMs, please also cite
Rask et al. 2010 (`rask2010_var_domains`, <https://doi.org/10.1371/journal.pcbi.1000933>).

Our own work here is CC BY 4.0. The data from other groups stays under the terms of its sources, which `LICENSES.md` lists.
