# Plasmodium genome references

The reference genomes, annotations, drug resistance positions, k-mer sets and HMMs that elucidatornf's workflows and elucidator's
primer pool design use, in one directory: 20 *Plasmodium* genomes from six species, two human genomes, and *P. falciparum* k-mer
sets and HMMs for multigene families and genes of interest.
It replaces the files of <https://github.com/nickjhathaway/plasmodium_genomes>.


> **These files are a subtree of one reference tree.** Since 2026-12-24 the three reference packages
> unpack into a single root, `plasmodium_refs_v1/`, which both `--genome_ref_dir` and
> `--plasmodium_resource_dir` point at. The root's `manifest.tsv` names every file any workflow needs,
> by a path relative to the root, so the host and contaminant filters are shared rather than copied and
> a parasite-only download is about 1 GB. Run `setup_reference_tree.sh` at the root once after
> unpacking. See [docs/design/reference_packages.md](../../docs/design/reference_packages.md) for the
> layout, the five archives and what changed.

## Setup after downloading

There are three archives, which unpack into the same `plasmodium_genome_refs_v1/`:

| archive | where it is published | what |
|---|---|---|
| `plasmodium_genome_refs_v1.zip` | here | the *Plasmodium* genomes, annotations and everything else; always needed |
| `plasmodium_genome_refs_v1_human_GRCh38.p14.zip` | with the WGS resources | human GRCh38.p14 and its annotation; optional |
| `plasmodium_genome_refs_v1_human_T2T-CHM13v2.0.zip` | with the WGS resources | human T2T-CHM13v2.0 and its annotation; optional |

A human genome is needed to look for host reads in read QC, and for host off-target amplification in primer design.
Neither is in this record: the two human archives are published with the WGS resource package, which needs them
anyway, so that a download of just the *Plasmodium* references stays small. They still unpack into `host/` here, which
is where `genomes.tsv` and the workflows look for them.

```bash
unzip plasmodium_genome_refs_v1.zip
unzip plasmodium_genome_refs_v1_human_GRCh38.p14.zip      # optional
unzip plasmodium_genome_refs_v1_human_T2T-CHM13v2.0.zip   # optional
```

`setup_reference_tree.sh` then checks the files and builds the indexes the tools look for. Run it in the workflows' container:

```bash
apptainer exec oras://ghcr.io/nickjhathaway/elucidator-sif:develop bash plasmodium_genome_refs_v1/setup_reference_tree.sh
```

```bash
docker run --rm -u $(id -u):$(id -g) -v "$PWD":"$PWD" -w "$PWD" nickjhathaway/elucidator:develop bash plasmodium_genome_refs_v1/setup_reference_tree.sh
```

On a 48-core server this took 3.5 minutes with both human genomes (`-t 4`, the default). The finished directory takes 4.5 GB of disk,
plus about 6.5 GB for each human genome. `-p` leaves the human genomes unindexed.

## Contents

| path | what |
|---|---|
| `genomes.tsv` | every genome: its species (`pf`, `pv`, `pm`, `poc`, `pow`, `pk` or `human`), whether it is that species' primary genome, and its files, relative to this directory |
| `genomes/` | the *Plasmodium* genomes, `<genome>.fasta` |
| `info/gff/` | their annotations, `<genome>.gff` |
| `info/pf_drug_resistant_aaPositions.tsv` | *P. falciparum* amino acid positions associated with drug resistance, as Pf3D7 transcripts |
| `info/pf_drug_resistant_aaPositions.bed`, `..._locs.tsv` | the Pf3D7 locations of those positions |
| `kmer_sets/multigene/` | 19-mers unique to each of 23 *P. falciparum* gene sets, for multigene k-mer extraction, with the regions (`beds/`) and sequences (`refs/`) they came from |
| `kmer_sets/rnaseq/` | the two k-mer tables of the RNA-seq workflow: `kmer_filter_table.tsv.gz` (rRNA, mycoplasma, rest of the genome) and `kmer_sort_table.tsv.gz` (58 gene sets, mycoplasma, rest of the genome) |
| `hmms/` | HMMER3 models of rifins, stevors, surfins and var domains; see the table below. The var domain models are based on Rask et al. 2010 (`rask2010_var_domains` in `references.bib`), the others were built by the author of elucidatornf |
| `host/` | the human genomes and annotations, kept apart because the tools use every genome in `genomes/` unless told which |
| `genome_sources.tsv` | where each genome came from, what was changed, and its keys in `references.bib` |
| `host_contamination.py` | finds and removes host sequence assembled into a parasite reference, and the annotation records on it; the genomes here have already been through it, see `PROVENANCE.md` | 
| `references.bib` | the publications to credit |
| `PROVENANCE.md` | how every file that isn't a downloaded genome was made, with the commands |
| `setup_reference_tree.sh` | checks the files and builds missing indexes |
| `reference_setup/` | `build_reference_indexes.py`, which rebuilds whichever indexes a download does not carry |
| `md5sum.txt`, `host/*.md5` | checksums; check with `md5sum -c` from this directory |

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

The human genomes are not masked. The WGS workflows filter host reads with their own masked copies, which are not in this package.

Each k-mer table has a `nonUniqueKmers_<table>` beside it, which the tools read too, so keep the two together. The tables are made
from Pf3D7 with `elucidator findUniqKmersFromGenomeSubRegionsMultiple`. The RNA-seq ones also have the k-mers of *Mycoplasma orale*
and *Mycoplasma arginini*, added with `elucidator addToUniqKmersSet`.

## Using it

With `R=/path/to/plasmodium_genome_refs_v1`:

| for | options |
|---|---|
| amplicon workflows, read QC, PathWeaver | `--genome_ref_dir $R --species pf` |
| multi-species amplicon panels | `--genome_ref_dir $R --species pf,pv`, the main species first |
| multigene k-mer extraction | `--genome_ref_dir $R` |
| RNA-seq, k-mer tables | `--rnaseq_kmer_filter_table_fnp $R/kmer_sets/rnaseq/kmer_filter_table.tsv.gz --rnaseq_kmer_sort_table_fnp $R/kmer_sets/rnaseq/kmer_sort_table.tsv.gz` |
| RNA-seq, HMMs | `--rnaseq_joint_quant_hmms rifins:$R/hmms/hmm_rifins.txt,stevors:$R/hmms/hmm_stevors.txt,surfins:$R/hmms/hmm_surfins.txt,vars:$R/hmms/hmm_vars.txt.gz` |
| var domains of assembled contigs | `elucidator runnhmmscan --hmmModel $R/hmms/hmm_vars.txt.gz --fasta contigs.fasta --dout var_domains` |
| var domains of translated contigs | `elucidator runHmmsearch --hmmModel $R/hmms/hmm_vars_protein.txt.gz --fasta proteins.fasta --dout var_domains_protein` |
| elucidator primer pool design | `--unspecificAmplificationGenomes $R/host/GRCh38.p14.fasta` |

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
Rask et al. 2010 (`rask2010_var_domains`, <https://doi.org/10.1371/journal.pcbi.1000933>). The sequences stay under the terms of their
original sources.
