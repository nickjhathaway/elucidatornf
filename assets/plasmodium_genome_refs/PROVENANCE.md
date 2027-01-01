# How these files were made

Everything in this package that is not a downloaded genome or annotation was derived from one. This records the steps for
each, with the commands as they were run. `genome_sources.tsv` and `references.bib` cover the genomes themselves: where
each came from, what was changed in it, and the publication to cite.

`elucidator` is <https://github.com/nickjhathaway/elucidator>, also in the workflows' container. The HMMs were built with
HMMER 3.4 (`hmm_surfins.txt` with 3.3.2) and aligned with MUSCLE (v3 `-in/-out` in the older notebooks, v5 `-align/-super5`
in the newer ones).

Most steps here were re-run from the recorded commands in December 2026 and gave files identical to the packaged ones;
each section says what was checked. `build_genome_refs.sh` in elucidatornf's `assets/plasmodium_genome_refs/` is what
assembles this directory, and it checks every copy against its source.

## Genomes and annotations

The *Plasmodium* genomes and GFFs are the files of <https://github.com/nickjhathaway/plasmodium_genomes> v2.0.0, which
collects assemblies from VEuPathDB and, for Poc221 and Pow222, from the Higgins reference repository. The human genomes
and their annotations are the NCBI RefSeq releases. Two changes were made here:

- **T2T-CHM13v2.0** has no mitochondrion in the NCBI assembly, so GRCh38.p14's (`NC_012920.1`) was added.
- **PvP01 and Pow222** have short stretches replaced with N, found by matching Illumina adapter and PhiX sequence with
  BBMap's `bbduk.sh k=21 hdist=1` against `adapters.fa` plus PhiX, merging hits within 20 bp and keeping those of at least
  30 bp with a 20 bp exact adapter match: PvP01 41 stretches (2,106 bp), Pow222 3 stretches (211 bp). Contig names,
  coordinates and lengths are unchanged, so the annotations still apply. The stretches overlap three PvP01 genes
  (`PVP01_1400100`, `PVP01_0008990`, `PVP01_0009150`).

### Host-contaminated contigs removed

Scanned 2026-12-22 with `host_contamination.py` against five host assemblies: both genomes in `host/`, *Macaca mulatta*
GCF_049350105.2 (the host *P. knowlesi* H is passaged in), and the two New World monkeys the *P. vivax* lab lines are
passaged in, *Saimiri boliviensis* GCF_048565385.1 and *Aotus nancymaae* GCF_030222135.1. *Plasmodium* and its vertebrate
hosts last shared an ancestor well over a billion years ago, so a long, highly identical match to a host genome is
sequence carried over from the blood or the passage animal, not homology.

Contigs at least 30% covered by host alignments at 80% identity or better were dropped, with their annotation records.
Shorter host inserts inside otherwise genuine contigs -- 200 bp or more at 95% identity or better -- were replaced with N
instead, which keeps every coordinate, so the annotations still apply.

| genome | contigs | dropped | masked | annotation records removed |
|---|---|---|---|---|
| PkH | 164 -> 152 | 12 | — | 0 |
| Poc221 | 1,177 -> 1,139 | 38 | 2 intervals, 470 bp | 58 |
| Pow222 | 787 -> 764 | 23 | — | 31 |
| PvP01 | 242 -> 239 | 3 | 11 intervals, 2,452 bp | 0 |

Ten of PkH's twelve match *M. mulatta* at 93.4-99.9%. The 89 annotation records are the per-contig `contig` records plus
seven gene models, every one a "hypothetical protein". Re-scanning the cleaned genomes flags nothing. Rerun the scan with
`host_contamination.py scan --query genomes/*.fasta --host host/*.fasta <passage animals> --out-dir DIR`; the full
screen, including the host assemblies and thresholds that were tried, is written up separately.

### *P. falciparum* contigs removed from PkH

Removed 2026-12-23, with their annotation records: `PKNH_00_v2_archived_contig_60`, `_80`, `_96`, `_101` and `_110`, 7,717 bp
in all, which takes PkH from 152 contigs to 147. Each matches a *P. falciparum* strain end to end at 95-99.9% identity, on
chromosome 10 (`_60`) or 13 (the rest). The other *P. knowlesi* assembly, Malayan Strain Pk1, has no close copy of any of
them: at most about 76% identity, apart from a 100 bp piece of `_101`. Pf3D7 lacks these sequences too, so a comparison with
Pf3D7 alone does not find them. One gene model went with them, `PKNH_0005800` (RTN1) on `_96`.

*Checked:* the other 147 records are unchanged and in the same order, and no contig of PvP01, PvPAM, PvW1, PmUG01, Poc221 or
Pow222 passes the same test (at least 30% of the contig in one match of 95% identity or better to a *P. falciparum* genome here).

## Rebuilding, and the curated genomes

`build_genome_refs.sh` copies every file and compares each copy with its source's md5, so a rebuild either
reproduces the package or fails. Seven genomes -- PvP01, PvPAM, PvW1, PmUG01, Poc221, Pow222 and PkH -- and their
GFFs come from a frozen snapshot, `plasmodium_refs_sources/v1/curated_genomes/`, rather than from
`$PLASMODIUM`. They were curated with `host_contamination.py` (contaminated contigs dropped, short host inserts
masked), had adapter sequence masked, and had their organelles re-oriented onto the Pf3D7 origin by
`reorient_organelles.py`, which rewrites the annotation as well. That curation ran across several passes whose
inputs have since moved on, so it is frozen rather than re-derived -- `wgs_resources/PROVENANCE.md` §8 sets
out why in full. Pf3D7 and the twelve other *P. falciparum* strains are unchanged and still come from
`$PLASMODIUM`.

Until 2026-12-24 only PvP01's and Pow222's **fasta** were redirected to the masked copies, and the GFF was always
taken from `$PLASMODIUM`, so a masked genome shipped with an annotation built against the unmasked one. The
re-oriented species were worse off: the organelle rotation moves every organelle feature, so their GFFs did not
match their genomes at all. Both now come from the same place.

## Drug resistance positions

`info/pf_drug_resistant_aaPositions.tsv` is a hand-kept list of *P. falciparum* amino acid positions associated with
resistance, as Pf3D7 transcript and codon. It is not derived from anything in this package; the papers behind individual
positions are not recorded here. Its locations in `info/pf_drug_resistant_aaPositions.bed` and `..._locs.tsv` come from the
annotation, one position at a time:

```bash
elucidator getBedOfAminoAcidPositionsFromGff --gff info/gff/Pf3D7.gff --2bit genomes/Pf3D7.2bit \
      --geneID <transcript> --aaStart <position> --aaStop <position> --overWrite --out <position>.bed
```

*Checked:* all 79 positions were recomputed from `Pf3D7.gff`; the coordinates and strands match the packaged bed exactly.

## k-mer sets

All k-mer sets are 19-mers of Pf3D7, built in November 2024 with `elucidator findUniqKmersFromGenomeSubRegionsMultiple`.
Each set is a list of regions (a bed per gene set); a k-mer is kept for a set when it appears nowhere else in the genome,
on either strand. The `nonUniqueKmers_<set>` file beside each table holds the k-mers that were dropped for being shared,
and the tools read it too, so the pair has to stay together.

### `kmer_sets/multigene/`

The sets used by the multigene k-mer extraction workflow, 23 of them:

```bash
elucidator findUniqKmersFromGenomeSubRegionsMultiple --bedFnp regions.tsv --dout <dir> \
      --genomeFnp genomes/Pf3D7.fasta
```

`--dout` writes the whole set: the k-mer tables, and the regions (`beds/`) and sequences (`refs/`) each set came from,
which are all in this directory. `regions.tsv` is the region list as it was given, except that the bed paths were
shortened to the file names, since the originals point into the `beds/` tree of the server it was built on.

### `kmer_sets/rnaseq/`

Two tables for the RNA-seq workflow, each built the same way and then given the k-mers of *Mycoplasma orale*
(`LR214940.1`) and *M. arginini* (`AP014657.1`), which are common culture contaminants:

```bash
# sort table: 58 gene sets
elucidator findUniqKmersFromGenomeSubRegionsMultiple --bedFnp bedRegions_withFullVarFullRifin_plusrRNA.tsv \
      --out sort.tsv.gz --genomeFnp genomes/Pf3D7.fasta --numThreads 15 --overWrite
elucidator addToUniqKmersSet --countTable sort.tsv.gz --fasta Mycoplasma_orale_argini.fasta \
      --regionName mycoplasma --out kmer_sort_table.tsv.gz --overWrite

# filter table: the four rRNA sets
elucidator findUniqKmersFromGenomeSubRegionsMultiple --bedFnp bedRegions_rRNA.tsv \
      --out filter.tsv.gz --genomeFnp genomes/Pf3D7.fasta --numThreads 15 --overWrite
elucidator addToUniqKmersSet --countTable filter.tsv.gz --fasta Mycoplasma_orale_argini.fasta \
      --regionName mycoplasma --out kmer_filter_table.tsv.gz --overWrite
```

The filter table's one Pf set, `pfrRNA`, is the rRNA genes of Pf3D7, taken from the annotation by description:

```bash
elucidator gffDescriptionsCount --gff info/gff/Pf3D7.gff | egrep "ribosomal" | egrep "RNA" | tail -4 | cut -f1 > rRNA_descriptions.txt
elucidator gffToBedByDescription --gff info/gff/Pf3D7.gff --description rRNA_descriptions.txt \
      --features ncRNA_gene --out rRNA_locs
```

The gene-family regions of the sort table (rifins, stevors, surfins, clags, vars) were taken the same way, from the
descriptions of each family, and the single-copy genes of interest from their transcripts. The var and rifin regions
are whole genes; `stevors_hmm_determined.bed` is the stevor regions found by the stevor HMM below.

*Checked:* both RNA-seq tables and the multigene set were rebuilt from these commands and from the same
region lists; the k-mers, their sets and the `nonUniqueKmers_` files are identical to the packaged ones.

## HMMs

Each family was built in the same shape: take the family's genes out of the 13 long-read *P. falciparum* assemblies
(Pf3D7, Pf7G8, PfCD01, PfDd2, PfGA01, PfGB4, PfGN01, PfHB3, PfIT, PfKE01, PfKH01, PfKH02, PfSN01, all in `genomes/`) by
their annotation description, align them, build a model, search the assemblies with it, realign the hits, and build again.
That second pass is what makes the models cover sequence that the annotation misses.

```bash
elucidator multiGenomeExtractGenesWithDescription --descriptions <descriptions file> --geneName <family> \
      --genomeDir genomes/ --gffDir info/gff/ --overWriteDir --dout <family>
```

### `hmm_rifins.txt` (2 models, nucleotide)

Rifin genes of the 13 assemblies, cut to the PEXEL + semiconserved + hypervariable part of the gene. The region bounds
come from the protein alignment, with SignalP6 for the signal peptide and the PEXEL motif for its end. Pf3D7's regions
were aligned and built first, that model was used to find the same region in every unique rifin gDNA sequence
(`runnhmmscan --hmmStartFilter 25` with `--incT 50 --incdomT 50 -T 50`), and the hits were realigned:

```bash
muscle -align Pf3D7_rifin_pexel_semiconserved_hypervariable_regions.fasta -output aln_...
hmmbuild -n Pf3D7_rifin_pexel_sc_hv --symfrac 0.95 Pf3D7_..._nuc_hmm.txt aln_...
# ... scan, then from the realigned hits:
hmmbuild -n pfrifin_rifin_pexel_sc_hv --symfrac 0.95 pfrifin_others_..._nuc_hmm.txt aln_Pf3D7_rifin_pexel_sc_hv.fasta
hmmbuild -n pfrifin_PF3D7_0401600_rifin_pexel_sc_hv --symfrac 0.95 pfrifin_PF3D7_0401600_..._nuc_hmm.txt aln_p_sc_hv_PF3D7_0401600_nuc.fasta
cat pfrifin_others_..._nuc_hmm.txt pfrifin_PF3D7_0401600_..._nuc_hmm.txt > hmm_rifins.txt
```

`PF3D7_0401600` is too far from the rest to align with them, so it has its own model; the packaged file is the two
concatenated, in that order. Built February 2025, from 1,816 and 13 sequences.

*Checked:* both models rebuild identically from their recorded alignments.

### `hmm_stevors.txt` (1 model, nucleotide)

Stevor genes of the 13 assemblies, each from 100 bp upstream of the start codon, through two rounds of
scan-and-realign (`runnhmmscan ... --hardScoreNormCutOff 0.70`):

```bash
cat hmm_stevors_again_*_withinRegions/noOverlapMergedFiltHits.fasta > again_allFilteredSubSeqs.fasta
muscle -in again_allFilteredSubSeqs.fasta -out aln_again_allFilteredSubSeqs.fasta
hmmbuild -n pfstevors hmm_pfstevors_final.txt aln_again_allFilteredSubSeqs.fasta
```

Built 14 May 2024, from 424 sequences, 1,107 positions long. Earlier builds of the same recipe exist (March and April
2022, from 75 bp upstream); this is the newest.

*Checked:* rebuilt from `aln_again_allFilteredSubSeqs.fasta` with `hmmbuild` defaults, identical to the packaged file.

### `hmm_surfins.txt` (10 models, nucleotide)

Surfin genes of the 13 assemblies, taken by the description "surface-associated interspersed", grouped by sequence
similarity and built one model per group:

```bash
elucidator gffToBedByDescription --excludeFeatures mRNA --gff allPf.gff --description surfinDescriptions.txt --out surfinsByDesp.bed
elucidator clusterByKmerSim --fasta surfinsByDesp.fasta --useHDBS --HDBSproposedClusters 10 --HDBSCountSingletGroups \
      --dout surfins_clusterBy_DbScan_hdbscan_processedClusters10 --numThreads 12
for x in *.fasta; do muscle -quiet -in $x -out aln_$x; done
for x in aln_*.fasta; do hmmbuild -n surfin<group> hmm_surfin<group>.txt $x; done
cat hmm_surfin* > hmm_pfsurfins.txt
```

Ten of the groups have enough sequences to build from; the packaged file is their models concatenated.

*Checked:* all ten rebuild identically — but only with `hmmbuild` defaults. The notebook's `--symfrac 0.25` does not
reproduce them, so the packaged models were built without it.

### `hmm_vars*.txt.gz` (37 to 200 models, nucleotide and amino acid)

The var models cover domains, not whole genes, and are the one part of this package based on someone else's definitions:
the domain classes of Rask et al. 2010 (<https://doi.org/10.1371/journal.pcbi.1000933>, `rask2010_var_domains`), whose
Dataset S1 sequences were used alongside our own. Please cite that paper if you use them.

The var cDNA of the 13 assemblies and the Rask sequences (without the *P. reichenowi* ones) were cut at their domain
boundaries and pooled per domain. Sequences too close to var2csa were dropped, since var2csa has models of its own:

```bash
elucidator getBestKmerDetailedKmerDistAgainstRef --fasta <domain>.fasta --ref <var2csa domains> \
      --measureOpt similarityLenAdjust     # dropped at >= 0.85
```

Then, per domain:

```bash
# nucleotide, super-domains (DBLa, CIDRa, ...; 24 models)
muscle -super5 filt_<domain>.fasta -output aln_super5_filt_<domain>.fasta
hmmbuild -n <domain> --fragthresh 0 hmm_<domain>.txt aln_super5_filt_<domain>.fasta
cat hmm_filt_* > allSuperHmms.txt

# nucleotide, sub-domains (DBLa1.1, DBLa2, ...; 187 models) — aligned with -align, DBLd1 with -super5
muscle -align filt_<subdomain>.fasta -output aln_filt_<subdomain>.fasta
hmmbuild -n <subdomain> --fragthresh 0 hmm_<subdomain>.txt aln_filt_<subdomain>.fasta
cat hmm_filt_* > allSubHmms.txt

# amino acid: the same sequences translated, then aligned and built the same way
elucidator guessAProteinFromSeq --fasta filt_<domain>.fasta --getLongest
hmmbuild -n <domain>-protein --fragthresh 0 hmm_translated_filt_<domain>.txt aln_..._translated_filt_<domain>.fasta
```

The var2csa models (13 of them, in every one of these files) were built separately, from PathWeaver var2csa assemblies
of field samples and lab strains: each region's alignment expanded back to every sequence
(`elucidator expandOutCollapsedToUnique`), then `hmmbuild --symfrac 0.25 -n <region>`. The field-sample alignments are
not in this package. DNA models October 2023, protein models July 2024; the domain models 8 October 2024.

Each packaged file is a concatenation:

| file | = |
|---|---|
| `hmm_vars.txt.gz` | the 24 super-domain models + the 13 var2csa models |
| `hmm_vars_subdomains.txt.gz` | the 187 sub-domain models + the 13 var2csa models |
| `hmm_vars_protein.txt.gz` | the translated super-domain models + the translated var2csa models |
| `hmm_vars_subdomains_protein.txt.gz` | the translated sub-domain models + the translated var2csa models |
| `hmm_vars_intron1.txt.gz` | an intron 1 model + the contents of `hmm_vars.txt.gz` |

The intron model is intron 1 of the var genes of the 13 assemblies, those at least 600 bp long, aligned together
(February 2025):

```bash
cat Pf*_varGeneInfos/intron1.fasta > intron1/allIntron1.fasta
muscle -super5 allIntron1.fasta -output aln_allIntron1.fasta
hmmbuild -n intron1varsFrom13 hmm_intron1varsFrom13.txt aln_allIntron1.fasta
cat hmm_intron1varsFrom13.txt allVarSuperHmmsVar2csaSubHmms.txt > allVarSuperHmmsVar2csaSubHmmsIntron1From13Hmms.txt
```

*Checked:* every file is exactly the concatenation above, of models that match their sources. Of the 422 domain models
rebuilt from their recorded alignments, 407 are identical and 15 differ only in the last decimal of some probabilities.
The var2csa and intron models rebuild identically. The gzipped files were checked to hold exactly their source bytes, and
both protein files were run through `elucidator runHmmsearch` gzipped and ungzipped: same domain hits either way.
