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

The host genome uses the **max** rule: a bin is masked when any single assembly reaches 10x there.
The per-species genomes elsewhere sum depth across a species' assemblies instead, which is a lower bar the more
assemblies a species has — it made the Pf mask 28.9 Mb against 2.3 Mb under the max rule. Masked in the end: T2T 2,407
regions (2,664,700 bp), one of them on the mitochondrion, in `host_filter_genomes/masks/`. Another 18 regions (21,800 bp) had been
masked because of parasite contigs that §2b and the curation removed; they are unmasked in the genome and not in the list.

A host-filter genome is the six pan-genomes, then the twice-masked human, then the GRCh38-only gap set of the next
subsection, in that order (mycoplasma is in the reagent contaminant filter alone, so host counts are host only), with `_contig_labels.tsv` giving each contig's species. `<ref>_host_chroms.txt` lists the contigs
the workflow removes reads from.

**Why one genome for all six species:** per-species host genomes discard 5-17% of any species not in them as human, and
38% of Pf on the Pv genome; this one loses at most 8 pairs per million of any species. It keeps 0.66% of human reads
(production Pf keeps 0.81%). On 43 held-out Pf PacBio assemblies it loses 41 pairs per million, and 0.052% of var.
About 1,300 human pairs per million still land on parasite contigs, so a species screen has to treat that as background.

The minimap2 indexes are built with `-x sr` (k21 w11), not plain `-d` (k15 w10), which cost about twice the CPU on Pf
reads. Every bwa index was verified by mapping 20,000 random exact 150-mers back and requiring none unmapped and none
imperfect — a silently corrupt bwa index once made bwa hang for 22 hours. `setup_reference_tree.sh` builds whatever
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

The human mitochondrion `NC_012920.1` was also added to host1 and to its removal list. The NCBI T2T assembly has no
mitochondrion, so host1 had never carried one. Its bases 1951-4050 (2,100 bp, 16S rRNA and ND1) are masked by the rule of §2.

### GRCh38-only human sequence appended to host1

T2T-CHM13v2.0 is not a superset of GRCh38: sequence present in GRCh38 and absent from T2T escapes a T2T-only host
filter entirely. Ten field samples' leftover contigs put a figure on it — 940 contigs and 37,519 reads in 8 of 10
samples, up to 663 per million kept reads, matching a GRCh38 host contig with no T2T hit at any preset. The worst
locus, chr3:191.5-191.6 Mb, accounted for 155 contigs across 8 samples; the rest are GRCh38 alt, patch and unplaced
scaffolds and single loci on chr1, 2, 5, 7, 8, 10, 13, 15 and 21.

The gap set closes it without reinstating the host2 pass. The max-cross-masked GRCh38 (query) was aligned to the
**unmasked** T2T (target) with `minimap2 -c -x asm20 --secondary=no`; the target is unmasked so that deliberately
masked parasite-like regions do not read as absent. Presence is counted per base from the `cg:Z:` CIGAR, over M/=/X
operations only — a PAF record's qstart..qend spans gapped alignments, so GRCh38-only insertions inside an alignment
block would otherwise count as present, which is exactly the sequence being sought. Unaligned runs of >=500 bp, split
on N, gave 3,973 candidate regions totalling 14.5 Mb.

Candidates then get the same parasite screen the rest of the package gets, per base rather than per region: 150 bp
tiles (step 150) against all six final references with `minimap2 -x sr`, and any tile span aligning over >=100 bp at
**>=90% identity** is masked to N before re-splitting at >=500 bp. The identity floor matters — most tile alignments
land between 30% and 60% identity, which is noise, and an all-or-nothing rule discarded a 20 kb human region for one
tile matching PkH at 51%. Masking removed 188,561 bp, 1.3% of the set. 1,394 of the 1,438 credible hits are to PvP01,
911 of them to one 61 kb contig, `Transfer.PvP01_00_22.final`; only 279 bp of that contig is human-like, so it carries
a short element shared with abundant GRCh38-only repeat sequence rather than being a contaminated contig.

Result: 4,163 pieces, 14,217,303 bp, prefixed `GRCh38only_` and named for their GRCh38 coordinates, appended to host1,
to the residual host filter and to the RNA-seq host1 (byte-identical to the WGS host1), labelled `host` and added to
each removal list. Parasite cost, measured as reads whose best alignment the gap set takes from host1: 354 of 2,000,000
Pf3D7 pairs, 0.02%. Mapping the control against the gap set in isolation instead reports 15.6%, which is an artifact of
giving the reads nowhere better to go: the median such alignment scores AS 31, a ~31 bp local seed, and the pieces are
ordinary-complexity sequence (AT 54-63%, 5-mer entropy 8.45-9.59).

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

The separation genome, plus 25 reagent contaminant genomes (common sequencing-reagent bacteria, labelled `contam`),
ten staphylococcal genomes and five staphylococcal plasmids (also `contam`), and four mycoplasma genomes (`myco`):
*M. orale* and two strains of *M. arginini*, HAZ145_1 and LGL1, and *M. equirhinis*, and four short records of one
unidentified library sequence (`contam`); `contam_myco_chroms.txt` lists the 85 contigs whose pairs are removed. Parasite sequence
is in it on purpose, so parasite reads have somewhere of their own to land. Simulated parasite reads, organelles
included, mapped to no contaminant.

*M. arginini* LGL1 and *M. equirhinis* were added 2026-12-23. After filtering with the first two genomes, the leftover reads
of the PfKH01 and Pf3D7 public libraries still assembled into contigs of up to 6.5 kb that match these two at 98-99% and are
missing from the others. No 150 bp piece of either (every 50 bp) matches parasite sequence over 100 bp or more. The host filter
genomes' build tree and the species k-mer database still have only the first two.

The **staphylococcal set was added 2026-12-24**: the RefSeq reference genome of *S. aureus*, *S. haemolyticus*,
*S. hominis*, *S. capitis*, *S. warneri*, *S. saprophyticus*, *S. lugdunensis*, *S. pettenkoferi*, *S. caprae* and
*Mammaliicoccus sciuri*, plus five small staphylococcal plasmids, 25 records and 25.8 Mb in all. The one
*S. epidermidis* strain already in the filter was too far from the staphylococci in the data: in a 10-sample field
batch the leftover reads of one sample assembled into contigs matching *S. haemolyticus* and *S. aureus* plasmids and
chromosomes at 88-97%, which the filter did not catch. No 150 bp piece of the new sequence (every 150 bp, 171,686
tiles) matches any parasite genome over 100 bp or more. On that sample the filter now takes 3,393 read pairs where it
took 115, and on 2 million read pairs of the Pf3D7 public library it takes exactly as many as before (4,385), none of
them on a new contig. The species k-mer database and the host filter genomes' build tree do not have these genomes.

The **`Synthetic_construct_PRJNA679547_1` to `_4`** records were added 2026-12-30. They are 122-163 bp arrangements of one
unidentified molecule, 132 bases and a short poly-A run, assembled from merged read pairs of three RNA-seq runs of
PRJNA679547 (Wichers et al. 2021). 50 of that project's 56 runs have it, up to 6% of read pairs, and it assembled into
false gene contigs. The six runs without it are the two patients whose RNA the authors did not globin-deplete, but those
runs also differ in read length, so the source is not established. It has no full-length match in the NCBI nucleotide
database, and 94 bases of it are in a *Chryseobacterium* assembly's plasmid, CP050996.1. Its longest exact match to a
parasite genome is 17 bases. On host-depleted SRR13197319 the filter now takes 518,218 read pairs where it took 12,445,
and on SRR13197346, which does not have the sequence, exactly as many as before.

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

`wgs_resources/final_refs.tsv` names the one assembly each species' reads are finally mapped to — Pf3D7, PvP01, PmUG01, Poc221, Pow222,
PkH — which are in `genomes/`. `PROVENANCE.md` at the root lists what was masked or removed (adapter
stretches, host-contaminated contigs, and five *P. falciparum* contigs in PkH). Coordinates are as published. These are whole assemblies, not pan-genomes: variant calls need coordinates that match the published annotation.

## 8. How this package is rebuilt, and why its genomes are frozen

`build_wgs_resources.sh` copies every file and checks each copy against the md5 recorded beside its source, so a
rebuild either reproduces the package or fails loudly. What it copies from changed on 2026-12-24.

The filter genomes, the six final references and the separation genome are taken from a frozen snapshot,
`plasmodium_refs_sources/v1/` (`$REFS`), holding the exact bytes this package ships. They are not re-derived,
because they no longer can be: their curation ran across several passes -- the contamination scan and apply of
§2b, the PkH contig removals, the adapter and telomere masking, the organelle re-orientation of §3, and the
GRCh38-only gap set appended to host1 -- and the inputs to those passes have since moved on. `$SRC/curated/` is a
later generation of the contamination curation than what shipped and disagrees in both directions: a rebuild from
it drops 8 PkH contigs more than the shipped PkH and keeps 16 Poc221 contigs fewer. Re-running the curation gives
a different, defensible set; it does not give v1. The tools that produced these files (`host_contamination.py`,
`reorient_organelles.py` with its `origins.tsv`, `clean_separation_genome.py`) are kept as the record of how, and
the snapshot is the record of what.

The snapshot holds real copies, not hard links, so patching a file inside a built package cannot silently rewrite
that file's own source. In-place patching of the built packages is what put the build tree a month behind in the
first place.

The RNA-seq files (host2's transcriptome filter, the single-cell reference and the salmon index) are frozen there too, under
`rnaseq_sources/`.

## 7. *P. falciparum* known variants

`pf_vqsr_resources/` is the cache that `bin/fetch_pf_crosses.sh` of `wgs_pf_variant_calling_workflow` makes, copied unchanged, so
that script's `--verify` works on it too (`pf_vqsr_cache.sha256` is its list of checksums).

| files | source | changes |
|---|---|---|
| `{3d7_hb3,hb3_dd2,7g8_gb4}.combined.final.vcf.gz`, their `.tbi`, `regions-20130225.onebased.txt` | *P. falciparum* Genetic Crosses 1.0, MalariaGEN, <https://doi.org/10.5281/zenodo.18760865>, CC BY 4.0 | none; they match the md5s Zenodo lists |
| `{3d7_hb3,hb3_dd2,7g8_gb4}.pass.vcf.gz` | the files above | `bcftools view -f PASS`: 42,087, 36,461 and 34,471 variants |
| `jacob2014_chip_sites.vcf.gz` | `ref/jacob2014_chip_sites.vcf` of <https://github.com/bguo068/snp_call_nf> (MIT, Bing Guo): the microarray SNPs of Jacob et al. 2014 on Pf3D7 v3 coordinates | compressed and indexed; 25,824 SNPs |

Every reference allele in the seven VCFs matches `final_refs/Pf3D7.fasta` (`bcftools norm --check-ref w`), and all are on the 14
chromosomes, none on the organelles.

`regions-20130225.onebased.txt` is kept as published: its last chromosome 5 region ends at 1,343,577, 20 bp past the end of the
chromosome. The variant calling workflow uses its own corrected copy of these regions, not this file.
