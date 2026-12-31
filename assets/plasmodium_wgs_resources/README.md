# Plasmodium WGS resource files

Every reference file that elucidatornf's *Plasmodium* species workflows need, in one directory. It covers *P. falciparum*
(pf), *P. vivax* (pv), *P. malariae* (pm), *P. ovale curtisi* (poc), *P. ovale wallikeri* (pow) and *P. knowlesi* (pk).
It also has the known-variant files that the related *P. falciparum* variant calling workflow,
[wgs_pf_variant_calling_workflow](https://github.com/EPPIcenter/wgs_pf_variant_calling_workflow), needs.

This is `wgs_resources/` of `plasmodium_refs_v1/`, and also describes the host and contaminant filters beside it. The WGS workflows need
the `core`, `wgs`, `host_filter` and `host_residual_filter` archives; the `README.md` at the root lists them all and has the setup
instructions. Paths below are relative to that root.

**Memory:** building the host filter's minimap2 index peaks at 20-22 GB, whether with 1 or 4 threads, while mapping with it takes about
12 GB.

## Using it

```bash
nextflow run elucidatornf/wgs_preprocess_plasmodium.nf \
      --input_fastq_dir fastq/ \
      --plasmodium_resource_dir /path/to/plasmodium_refs_v1 \
      --outdir wgs_preprocessed
```

`plasmodium_species_screen.nf`, `wgs_bam_species_screen.nf`, `wgs_preprocess_one_species.nf` and `wgs_host_depletion.nf` take the same
`--plasmodium_resource_dir`. The two single-species ones use the host filters, and `wgs_preprocess_one_species.nf` maps to the reference `final_refs.tsv` gives for
`--species`, which has to be named since this directory covers six of them; host depletion needs no parasite reference at all. The directory can be
moved or copied anywhere: no file in it refers to a path outside it.

### *P. falciparum* variant calling

`wgs_pf_variant_calling_workflow` is a separate repository and doesn't read `manifest.tsv`, so give it the two paths. Its reference has to be the
genome the bams were mapped to, which for `wgs_preprocess_plasmodium.nf` is the one here:

```bash
nextflow run wgs_pf_variant_calling_workflow/main.nf \
      --bam_dir wgs_preprocessed/pf \
      --genome_fnp /path/to/plasmodium_refs_v1/genomes/Pf3D7.fasta \
      --vqsr_resource_dir /path/to/plasmodium_refs_v1/wgs_resources/pf_vqsr_resources \
      --filter_mode both
```

## Contents

| path | what |
|---|---|
| `host_filter_genomes/*-T2T-CHM13v2.0.*`, `T2T-CHM13v2.0_host_chroms.txt` | the host filter (host1): the six species' pan-genomes + cross-masked T2T-CHM13v2.0, including its chrM (GRCh38's `NC_012920.1`, itself cross-masked over 1950-4050 since 2026-12-28) and the 4,163 `GRCh38only_*` fragments, and the 4,188 host contigs to remove. No mycoplasma: it is in the contaminant filter alone, so the host counts are host only |
| `host_filter_genomes/masks/` | human regions masked because simulated *Plasmodium* reads map to them, and the Illumina adapter sequence masked in the pan-genomes |
| `host_filter_genomes/GRCh38only_gap_regions.fasta` | the 4,163 pieces (14.2 Mb) of GRCh38 that are absent from T2T-CHM13v2.0, appended to host1 and to the residual filter so a T2T-only filter stops missing them. Named for their GRCh38 coordinates and prefixed `GRCh38only_`; see `PROVENANCE.md` §2 |
| `contam_filter/` | reagent contaminant filter: the separation genome + 25 bacteria + a ten-species *Staphylococcus* set with five plasmids + four mycoplasma genomes + a short unidentified library sequence, and the 85 contigs to remove. On by default (`--wgs_contam_filter`), and the only pass that removes mycoplasma |
| `wgs_resources/separation_genome/` | parasite-only genome that pairs of a co-infected sample are assigned to species with, and its contig → species table |
| `host_residual_filter/` | **its own archive** (`host_residual_filter`): the separation genome joined with an *unmasked* host genome and with `host_filter_genomes/GRCh38only_gap_regions.fasta`, every contig labelled only `parasite` or `host`. It removes the host reads the cross-masked filter genome cannot. Shipped rather than built on arrival: `make_host_residual_genome.sh` needs the unmasked host from the `human` archive, so building it would cost a 2.1 GB download to save 0.9 GB, for every WGS user, now that the pass is on by default. Its bwa index is built after download, like host1's. Separate from `host_filter` because the RNA-seq workflows share that archive but do not use this pass |
| `wgs_resources/species_kmer_db/` | species k-mer screen database (canonical 31-mers unique to each species) |
| `wgs_resources/final_refs.tsv` | the reference in `genomes/` each species' reads are mapped to: Pf3D7, PvP01, PmUG01, Poc221, Pow222, PkH |
| `wgs_resources/pf_vqsr_resources/` | known *P. falciparum* variants for recalibrating variant and base quality scores (VQSR and BQSR), on Pf3D7 v3 coordinates: the three MalariaGEN genetic crosses, all calls (`*.combined.final.vcf.gz`) and those that passed (`*.pass.vcf.gz`), the Jacob et al. 2014 microarray SNPs, and the MalariaGEN region classes. For the variant calling workflow only; see `PROVENANCE.md` §7 |
| `wgs_resources/genome_sources.tsv` | every genome used: accession, where it was used, what was changed, and its keys in `references.bib` |
| `wgs_resources/PROVENANCE.md` | how each genome in this package was built from those assemblies, with the commands |
| `wgs_resources/references.bib` | the publications and data records to credit |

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

This package only repackages other groups' genomes and variant calls. If you use it, please cite the genomes' original publications:
`genome_sources.tsv` lists them per genome and `references.bib` has the entries. Some contaminant genomes have no known
publication, so their entries are the NCBI records. For `pf_vqsr_resources/`, cite `miles2016_pf_crosses`, `malariagen_pf_crosses` and
`jacob2014_pf_microarray`; the crosses are CC BY 4.0, which requires it. The sequences stay under the terms of their original sources.
