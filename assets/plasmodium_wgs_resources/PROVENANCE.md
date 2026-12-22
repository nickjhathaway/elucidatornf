# How these files were made

Every genome in this package is built from published assemblies; none of the sequence is new. `genome_sources.tsv` says
where each assembly came from, which files it went into, what was changed in it, and the publication to cite.
This records how the files were derived from them, with the commands.

The tools are `elucidator` (<https://github.com/nickjhathaway/elucidator>), BBMap (`bbmask.sh`, `bbduk.sh`,
`randomreads.sh`), minimap2, bwa, bedtools and mosdepth — all in the workflows' container. The build directory on the
author's server (`wgs_species_pan_genomes`) keeps the scripts, per-step logs and the full curation tables; what follows
is the substance of them.

## 1. Pan-genomes

One per species: a reference assembly, plus whatever sequence the species' other assemblies have that the reference
does not. They exist because a single reference misses enough of a species to let its reads fall through a host filter
and into another species.

| pan-genome | from |
|---|---|
| `allPf` | Pf3D7, then 7G8, CD01, Dd2, GA01, GB4, GN01, HB3, IT, KE01, KH01, KH02, SN01 |
| `allPv` | PvP01, then PvPAM, PvW1 |
| `allPm` | PmUG01 only (the chimp *P. malariae*-like PmlGA01 was deliberately left out) |
| `allPoc` | PocGH01, then Poc221 |
| `allPow` | PowCR01, then Pow222 |
| `allPk` | PkH, then Malayan Strain Pk1 |

Each assembly is first **screened** for sequence that is not the parasite: the whole assembly against T2T-CHM13v2.0
(`minimap2 -x asm5`) and against mycoplasma, its 150 bp tiles (step 50) against both (`minimap2 -x sr`), and against the
other assembly of its species (`-x asm10`). Then it is **curated**: human or mycoplasma regions at 97% identity or more
are replaced with N, unless they are low-complexity (AT ≥ 0.90 or dinucleotide entropy < 2.5) or annotated rRNA; contigs
under 100 kb are dropped when they are at least half contaminant, or 20-50% contaminant and not covered by the other
assembly of the species. The per-contig decisions are in the build directory's `curation/curation_log.tsv`.

The pan-genome is then grown one assembly at a time:

```bash
elucidator getUniqKmerBlocksOnGenomeAgainstRef --kmerLength 31 --genome <next assembly> --ref <pan-genome so far>
bedtools merge -d 100 | keep blocks >= 250 bp | split at runs of N | keep pieces >= 250 bp
```

Added blocks are named `<contig>-<start>-<end>`, so their origin stays readable. In the ovale pan-genomes the added
blocks were checked to be own-species sequence: PocGH01 is the better match for 85% of the Poc221 blocks (median
identity 0.963 against 0.910 to PowCR01), PowCR01 for 88% of the Pow222 blocks (0.966 against 0.907). Most of the
10-11 Mb each ovale assembly adds is divergent multigene-family sequence.

### Adapter masking

PvP01 and Pow222 carry Illumina adapter constructs (P5/P7 with a library index), which reach the pan-genomes built from
them. Those were found with `bbduk.sh k=21 hdist=1 kmask=N` against BBMap's `adapters.fa` plus PhiX and replaced with N:
42 regions, 2,249 bp, in the allPv and allPow parts. The regions are in `host_filter_genomes/masks/adapter_mask_regions.bed`.
No human, mycoplasma, Pf, Pm, Poc or Pk sequence was masked.

## 2. Human genomes in the host filters

The human part of both host-filter genomes is masked twice, so that *Plasmodium* reads cannot be thrown away as human:

```bash
# 1. low-complexity sequence
bbmask.sh in=<human>.fasta out=masked_<human>.fasta window=80 entropy=0.70 ke=5

# 2. regions that simulated Plasmodium reads map to, per assembly
randomreads.sh ref=<assembly>.fasta len=150 mininsert=250 maxinsert=450 coverage=50 paired=t seed=1
minimap2 -x sr <masked human> <reads>     # and: bwa mem -M
mosdepth --by 1000 <per-assembly depth>
# keep 1 kb bins at >= 10x, bedtools merge -d 100, slop 50, union of the minimap2 and bwa masks
```

The two host genomes in this package use the **max** rule: a bin is masked when any single assembly reaches 10x there.
The per-species genomes elsewhere sum depth across a species' assemblies instead, which is a lower bar the more
assemblies a species has — it made the Pf mask 28.9 Mb against 2.3 Mb under the max rule. Masked in the end: T2T 2,424
regions (2,684,400 bp), GRCh38 2,536 regions (2,813,074 bp), in `host_filter_genomes/masks/`.

A host-filter genome is the six pan-genomes, then the twice-masked human, then *Mycoplasma orale* and *M. arginini*,
in that order, with `_contig_labels.tsv` giving each contig's species. `<ref>_host_chroms.txt` lists the contigs
the workflow removes reads from.

**Why one genome for all six species:** per-species host genomes discard 5-17% of any species not in them as human, and
38% of Pf on the Pv genome; this one loses at most 8 pairs per million of any species. It keeps 0.66% of human reads
(production Pf keeps 0.81%). On 43 held-out Pf PacBio assemblies it loses 41 pairs per million, and 0.052% of var.
About 1,300 human pairs per million still land on parasite contigs, so a species screen has to treat that as background.

The minimap2 indexes are built with `-x sr` (k21 w11), not plain `-d` (k15 w10), which cost about twice the CPU on Pf
reads. Every bwa index was verified by mapping 20,000 random exact 150-mers back and requiring none unmapped and none
imperfect — a silently corrupt bwa index once made bwa hang for 22 hours. `setup_resource_dir.sh` builds whatever
indexes a download is missing.

## 2b. Host-contaminated contigs removed

Six pan-genome contigs are host sequence assembled into a *Plasmodium* assembly, and twelve short host inserts sit inside
otherwise genuine parasite contigs. Both are worse here than in a plain reference: host reads map to them with a perfect
score, any best-hit rule labels them parasite, and they are then never removed. The six contigs are dropped and the
twelve intervals replaced with N in the pan-genome, both host-filter genomes and the reagent contaminant filter. The
source assemblies are cleaned the same way in `plasmodium_genome_refs`; see its `PROVENANCE.md`.

Found with `host_contamination.py` (shipped in `plasmodium_genome_refs`) against both human genomes, *Macaca mulatta*
GCF_049350105.2 and the two New World monkeys the *P. vivax* lab lines are passaged in. Ten of the twelve contaminated
PkH contigs are macaque, the passage host.

The human mitochondrion `NC_012920.1` was also added to host1, unmasked, and to its removal list. The NCBI T2T assembly
has no mitochondrion, so host1 had never carried one. It is unmasked because the cross-mask of §2 had marked 3.1 kb of
chrM as parasite-like solely on the strength of `PKNH_00_v2_archived_contig_40`, a macaque NUMT that is now gone; with it
removed, no reference puts a single simulated read on chrM.

## 3. Separation genome

The genome a co-infected sample's host-depleted pairs are mapped to (`bwa mem -a -P -K 100000000`) before
`elucidator BamAssignPairsBySpecies` gives each pair to a species by alignment score — never by MAPQ, which says nothing
about which species a read belongs to.

Its nuclear sequence is the parasite half of the T2T host-filter genome, so the contigs and the adapter masking are the
same. Its organelles are one mitochondrion and one apicoplast per species, taken from that species' final reference
(`final_refs.tsv`), each **rotated** to Pf3D7's start and strand (anchored on the first 2 kb of the Pf3D7 organelle,
aligned with `-x asm20`) and then **padded** with its own first 300 bp, so a read crossing the assembly's cut point
still aligns in full. These are the `*_rotpad` contigs; the rotations are in `separation_genome/organelles/`.

Dropped from the pan-genome half: all 21 `*_MIT` and `*_API` contigs and blocks, four MalayanPk1 organelle pieces, and
`Pow222_Contig_501-0-792`, which is a *P. malariae* mitochondrion fragment inside the Pow222 assembly (99.1% identical
to `PmUG01_MIT`).

This replaced a first version in which Pow's only mitochondrion was `PowCR01_MIT` — 13 mismatches, a 4 bp insertion and
a 123 bp deletion away from Pow222, which made Pow mitochondrial reads fit PocGH01 better. The Poc and Pow mitochondria
are 98.6-98.8% identical, so many ovale mitochondrial pairs stay honestly ambiguous.

## 4. Reagent contaminant filter

The separation genome, plus 25 reagent contaminant genomes (common sequencing-reagent bacteria, labelled `contam`) and
the two mycoplasmas (`myco`); `contam_myco_chroms.txt` lists the 54 contigs whose pairs are removed. Parasite sequence
is in it on purpose, so parasite reads have somewhere of their own to land. Simulated parasite reads, organelles
included, mapped to no contaminant.

It is a separate step rather than part of the host genomes because adding 140 Mb of bacteria to the 3.3 Gb host genome
took minimap2's memory from 11.8 GB to 19.9 GB: the host index sits at about 98.5% of the point where minimap2's hash
tables all double, so the bacteria tipped it over. This genome needs 2.3 GB. On a full-depth library (15M pairs) the
step removed 2.3% of reads in 1.5 minutes.

## 5. Species k-mer screen database

`species_kmer_db/` is the database of `plasmodium_species_screen.nf`: canonical 31-mers unique to each species.

```bash
# 1. species-unique k-mers from the adapter-masked pan-genomes, with every assembly as "core"
elucidator buildSpeciesKmerDb --backgroundSets human,artifacts --sampleEvery 10
#    a k-mer is kept for a species only if it is at least 2 edits from every other species,
#    from T2T, from GRCh38 and from adapters/PhiX; 1 in 10 kept (FracMinHash)

# 2. the regions worth screening: placed chromosomes, minus multigene-family genes +/- 1 kb
#    and the chromosome ends outside the first and last non-family gene
elucidator speciesKeepRegions --assemblies assemblies.tsv

# 3. the shipped database: each species set intersected with its keep-region k-mers
elucidator subsetSpeciesKmerDb --db <step 1> --subsetDir <keep k-mers> --suffix _keep
elucidator writeSpeciesKmerTables

# 4. the assignment matrix, from reads simulated off assemblies the database was not built from
elucidator speciesAssignmentMatrix     # randomreads.sh pairs at 100/150/250 bp, seed 7
```

The matrix was simulated from held-out material wherever possible: 33 Claessens PacBio Pf assemblies, PvW1, MalayanPk1,
PocGH01 + Poc221, PowCR01 + Pow222, and PmUG01 (the only *P. malariae* assembly, so not held out).
`genomeSizes.tsv` is the mean nuclear size per species. Organelle k-mer sets are written but not used by the calls,
since ovale organelle k-mers are not species-reliable.

Checks: synthetic mixtures come back within 0.5 percentage points; clean real libraries assign within about ±10% of
simulation (*P. malariae* −17%); cross-ovale signal stays at or below 0.3% genome-wide.

## 6. Final references

`final_refs/` is the one assembly each species' reads are finally mapped to — Pf3D7, PvP01, PmUG01, Poc221, Pow222,
PkH — as published, except that PvP01 and Pow222 have the adapter stretches masked (see `genome_sources.tsv`). These
are whole assemblies, not pan-genomes: variant calls need coordinates that match the published annotation.
