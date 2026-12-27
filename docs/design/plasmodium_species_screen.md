# Plasmodium species screen and species-aware WGS preprocessing (design draft)

Status: proposal, updated 2026-11-29 with Nick's decisions (see [Decisions](#decisions-2026-11-29)).
The only step done is the Pm/Poc/Pow/Pk pan-genome rebuild (2026-11-29).

## Goals

1. **Screen**: a quick pass over raw fastq that estimates, per sample, the share of Plasmodium
   reads from each species (Pf, Pv, Pm, Poc, Pow, Pk) and flags co-infections.
2. **Decide**: use the screen to pick each sample's primary species, and whether it needs the
   species-separation step.
3. **Preprocess**: one Plasmodium preprocessing workflow (generalizing `wgs_preprocess_one_species.nf`).
   It has genomes for all species, picks which ones to use from the screen, and splits reads by
   species when a co-infection is found.

## Decisions (2026-11-29)

| question | decision |
|---|---|
| classifier | **elucidator k-mer sets**. Work out an efficient way to store and look up k-mers longer than the custom hash's 19-mer limit. Also consider downsampling and edit-distance-robust k-mers (see A1) |
| host genome | **keep the species genome inside the host-filter genome.** Without it, parasite reads get pulled to human. With it, the mapping parameters can be more lenient and remove more human. One combined all-species + human genome would avoid choosing per sample, but it may slow the mapping a lot. **Benchmark its speed** before deciding (C1) |
| ambiguous reads | **lean toward giving them to the primary species.** Set the cut-offs from empirical data, not MAPQ (C3) |
| P. cynomolgi | not added |
| k-mer DB hosting | public release if the size allows; plan the hosting once the DB is settled |
| subsampling | **random**, not the first N reads. Some public fastqs were regenerated from coordinate-sorted BAMs, so the first reads all come from a few chromosomes |

## What the earlier work did (2021-2024)

Sources: `Dropbox/.../allSRAData/classifyingSamples/crossSpecies/backup/determingCrossSpicies.qmd` and
`Dropbox/.../Pf_Determine_Regions_Of_Interest/crossSpecies/processingForCrossSpeciesDetermination.qmd`.

- **Unique 17-mers per species set.** Built with `elucidator findUniqKmersBetweenSeqSetsMulti`
  (k=17, entropy filter 1.90-1.99). The sets were pf (13 isolates plus var/stevor exon fastas),
  pv (PvP01, PvSal1), poc, pow, pk, pm (PmUG01, PmlGA01), mycoplasma and human (GRCh38).
- **Counting.** `countingUniqKmersFromSetsInUnmappedAlns` ran on the unmapped/Pf BAMs, and
  `countingUniqKmersFromSets` on fastq. The call was `fracUniqFound > 0.01` and `reads > 10000`.
- **Organelles and rRNA.** Mito, apicoplast and rRNA k-mer sets were run with
  `countingUniqKmersFromSetsInRegionsAlnsBestSet`, and `mash screen` was also tried.
- **Separation.** bwa mapped reads to `combinedGenomes/allPf_allPk_allPm_allPo_allPv`, and
  `BamFilterByChroms` ran once per species with an `allBut_<sp>.txt` list. Each species' reads were
  then re-mapped to that species' single reference. The output is in
  `/tank/data/plasmodium/falciparum/pfdata/mix_species_infections`.

Problems to fix:
- **Stale genomes.** PvSal1 is in pv and in the combined genome, and it carries human sequence. allPm
  is mostly PmlGA01, the chimp "P. malariae-like" assembly. allPo is old.
- **Short k-mers.** k=17 was chosen to fit the custom hash (19-mer maximum), and it needed entropy
  filtering on these AT-rich genomes.
- **Read assignment.** Separation took the primary alignment's chromosome at face value.

## Genomes (njh)

Rebuilt with the allPv recipe in `/tank/data/plasmodium/wgs_species_pan_genomes/` (see its README):

| set | assemblies | notes |
|---|---|---|
| pf | `combinedGenomes/allPf` (2024-10-26) | current |
| pv | `combinedGenomes/allPv` (2026-11-28: curated PvP01, then PvPAM and PvW1 blocks) | current. **PvSal1 excluded** (human junk) |
| pm | PmUG01 | built 2026-11-29: 63 records, 33.6 Mb. **PmlGA01 kept out** (chimp P. malariae-like), so this is curated PmUG01 only |
| poc | PocGH01, then Poc221 | built: 3,444 records, 44.9 Mb (Poc221 added 11.4 Mb of divergent own-species blocks) |
| pow | PowCR01, then Pow222 | built: 3,316 records, 44.1 Mb (Pow222 added 10.5 Mb) |
| pk | PKNH (PkH), then Malayan_Strain_Pk1 | built: 629 records, 27.6 Mb (Malayan added 3.3 Mb) |
| human | T2T-CHM13v2 (plus GRCh38) | background set |

Each assembly gets the human screen before its blocks are added. It is cut into 150 bp tiles
(`seqkit sliding -W 150 -s 50`) that are mapped with `minimap2 -x sr` to T2T. Contigs that are mostly
human are dropped, and human pieces are masked, but the conserved rRNA is kept.

## Stage A: species screen

### A1. Species k-mer database (offline, once per genome release)

`build_plasmodium_species_db.nf` reads a `set → fasta list` TSV and writes the tables plus a manifest
(assembly names, md5s, k, set sizes, elucidator version).

**Which k-mers**, applied in this order:
1. **Pan-unique.** The k-mer is in some assembly of the species, and in no other species and not in
   human. Used for per-read classification.
2. **Edit-distance robust.** Keep only k-mers that are **≥ 2 edits from every k-mer of every other set**
   (human included). A single sequencing error or SNP in a read from another species, or from an
   isolate missing from the DB, then can't produce a false hit. Checking each candidate's 1-edit
   neighbours (3k substitutions, plus indels) against the other sets' full tables costs about
   30M candidates × ~250 lookups per species. That is hours, but it runs once. This needs long k:
   with short k, random 1-edit neighbours of another genome's k-mers are common.
3. **Core.** The subset found in every assembly of the species. Used for the breadth check
   (independent of isolate).
4. **Organelle subsets.** Mito and apicoplast k-mers, kept separate, for presence evidence only.
5. **Downsample by hash**, last (FracMinHash, as mash/sylph do): keep `hash(kmer) % s == 0`, s≈10.
   Fractions stay unbiased, and a 150 bp read at k=31 still hits about 12 k-mers. Per-read hard-count
   thresholds scale down to match.

**Storing k > 19.** Done 2026-12-01: njhseq `TwoBitKmerEncoder` (2-bit, k ≤ 32, canonical, invertible
`mix()` for hash sampling); the extractor k-mer paths in njhseq, elucidator and SeekDeep use it.

**Sizes** (distinct canonical k-mers, ntCard 1.2.2 estimates, about ±1%; njh `~/claude_scratch/kmer_counts`):

| set | k=21 | k=25 | k=31 |
|---|---|---|---|
| allPf / allPv / allPm | 23.2M / 33.6M / 29.5M | 25.1M / 34.5M / 30.4M | 27.2M / 35.4M / 31.1M |
| allPoc / allPow / allPk | 35.3M / 34.1M / 22.0M | 36.0M / 34.8M / 22.5M | 36.7M / 35.6M / 23.0M |
| six species together | 164M | 174M | 182M (the sum is 189M, so about 6.6M are shared between species) |
| T2T-CHM13v2.0 | 2.26G | 2.39G | 2.52G |
| GRCh38.p14 | 2.26G | 2.39G | 2.51G |
| six species + T2T | 2.42G | 2.57G | 2.70G (human/parasite overlap is below ntCard's error) |
| Mycoplasma orale + arginini | 1.36M | 1.37M | 1.34M |

Memory at k=31:
- **Build.** Everything the edit-distance filter checks neighbours against (six species + human) is 2.7G k-mers:
  21.6 GB as one sorted `uint64` array, against about 100 GB as an `unordered_set`. Use sorted arrays: it fits in
  memory on njh (251 GB) and arwen (124 GB), so no Bloom filter or on-disk structure is needed.
- **Edit-distance filter cost.** About 176M species-unique candidates; after s=10 sampling about 18M, times about
  250 one-edit neighbours, is about 4.4G lookups. That is an hour or two of binary searches on one core, minutes
  when threaded, done once per release.
- **Screen database.** After s=10 sampling the six species' unique k-mers are about 18M, or about 145 MB.

**Builder** (done 2026-12-01, elucidator `kmerSetExp`):
- `writeSortedKmers --fasta <f> --out <f>.kmers --kmerLength 31` writes a fasta's sorted, unique canonical codes as a binary
  file (`NJHSKMR1` header: k, flags, count, then `uint64` codes) plus `<out>.json`. T2T: 1:55, 25.5 GB RSS, 2.512G k-mers.
- `buildSpeciesKmerDb --sets sets.tsv --backgroundSets human --sampleEvery 10` reads rows of `set, role, name, kmers`.
  `content` rows define a set; `core` rows are per-isolate assemblies (core = in every one); `subset` rows mark
  organelle k-mers. It heap-merges every file into the union (sorted `uint64` + a set mask), keeps one-set k-mers,
  samples them by `mix(code) % s`, then drops any with a one-edit source in another set. One-edit sources: 3k substitutions;
  a read deletion (the prefix or suffix of the (k+1)-mer with a base inserted); a read insertion (the (k-1)-mer with a base removed,
  plus a base at either end): 597 lookups at k=31 through a 2^26 top-bits index. Sampling before the edit filter gives the
  same result as after, since both filters act on single k-mers. Outputs: `<set>.kmers`, `<set>_core.kmers`,
  `<set>_<subset>.kmers`, `uniqueKmers.tsv.gz` (both orientations, readable by `extractByCountingUniqKmersFromSets`),
  `stats.tsv`, `subsetStats.tsv`, `manifest.json`. Matches a brute-force Python version on synthetic sets.

**First build** (njh `~/claude_scratch/speciesdb/real`: `run.sh`, `sets.tsv`, `db_s10/`). Content: the six `combinedGenomes/all*`,
Mycoplasma orale+arginini, human = T2T + GRCh38. Core: the 13 Pf isolates, PvP01/PvPAM/PvW1 (raw), PmUG01, and
PocGH01/Poc221, PowCR01/Pow222, PkH/MalayanPk1 (all curated). Subsets: `_API`/`_MIT` contigs of each pan-genome.
Union 2.78G k-mers, 6.7M in more than one set. The build took 4:34 on 32 threads at 28 GB RSS (the merge 3.5 min, the edit filter 35 s).

| set | unique | sampled (s=10) | removed by edit filter (subst / read del / read ins) | final | final core | apicoplast / mito |
|---|---|---|---|---|---|---|
| pf | 26.8M | 2.68M | 94.6k / 22.0k / 8.7k (4.7%) | 2.56M | 1.66M | 1,832 / 389 |
| pv | 35.0M | 3.50M | 87.9k / 4.8k / 2.4k (2.7%) | 3.41M | 2.01M | 743 / 90 |
| pm | 30.8M | 3.08M | 62.8k / 9.2k / 4.8k (2.5%) | 3.01M | 3.01M (one assembly) | 1,599 / 171 |
| poc | 30.6M | 3.06M | 845.6k / 21.8k / 12.2k (28.7%) | 2.18M | 1.64M | 705 / 38 |
| pow | 29.4M | 2.94M | 839.9k / 18.2k / 15.3k (29.7%) | 2.07M | 1.59M | 626 / 41 |
| pk | 22.7M | 2.27M | 101.2k / 5.3k / 3.3k (4.8%) | 2.16M | 2.14M | 730 / 111 |
| mycoplasma | 1.36M | 136k | 45 | 136k | - | - |

- Poc and Pow share 6M k-mers and lose about 29% of their unique ones to one-substitution neighbours in each other. They are
  sister species, so this is expected; they still keep about 2.1M k-mers each.
- Mito keeps 38-389 k-mers per species (the mito genome is conserved), so for presence evidence the apicoplast (600-1,800) is the stronger subset.
- Binary tables total 123 MB for the six species; `uniqueKmers.tsv.gz` is 265 MB.

**v2: adapter masking (2026-12-01, current DB `db_v2_s10`, script `run_v2.sh`).** The first screen check found Illumina adapter
constructs (P7 + index + PE adapter) inside the pan-genomes, e.g. PvP01 chr13:11,705, `Transfer.PvP01_00_22`:44,353,
`Transfer.PvP01_00_4`:2,121. Adapter-dimer reads in raw fastq hit those "Pv-unique" k-mers, so Pf-only samples showed up to
1.3% Pv. Fix, both now part of the build:
- mask each content pan-genome with `bbduk.sh ref=artifacts k=21 mink=11 hdist=1 kmask=N` before `writeSortedKmers`. That
  masked 3,011 bp in Pv and 164-335 bp in each other species;
- add an `artifacts` background set (bbmap `adapters.fa`, `phix174_ill.ref.fa.gz`, `phix_adapters.fa`; 8.3k k-mers), so their
  one-edit neighbours are dropped too.

Only a few hundred k-mers per species changed (Pv 3,406,220 to 3,405,985).

**Installed genomes masked too (2026-12-01).** A stricter rule than the DB build's: bbduk `k=21 hdist=1`, hits merged within 20 bp,
kept if at least 30 bp and sharing an exact match of 20 bp or more with an adapter. Raw bbduk output would also mask ~70 kb of chance 21-mer hits in human.
- `combinedGenomes/allPv`: 40 regions, 2,107 bp. `combinedGenomes/allPow`: 2 regions, 142 bp. Both host-filter genomes:
  the same 42 regions. allPf, allPm, allPoc, allPk and human: none.
- `plasmodiumRefGenomes` PvP01: 40 regions, the same as allPv. Pow222: 3 regions, 211 bp. Three PvP01 gene models run into
  adapter sequence: PVP01_1400100, PVP01_0008990 (PIR) and PVP01_0009150.
- All indexes were rebuilt and the bwa ones checked; READMEs, curation logs and md5s were updated. bwa-mem2 was not rebuilt.
- Work area and the unmasked originals: njh `/tank/data/plasmodium/wgs_species_pan_genomes/adapter_masking/`.

### A2. `plasmodium_species_screen.nf`

Implemented 2026-12-02 (`plasmodium_species_screen.nf`, `modules/local/species_screen/main.nf`,
`conf/params/species_screen.config`). Per sample: `seqtk sample -2 -s <seed>` on both mates
(`--species_screen_read_pairs`, default 2M, 0 = all) → `FASTP_TRIM` → `SPECIES_SCREEN_COUNT`. The per-sample counts and
mean trimmed read lengths are merged with `collectFile` (published as `species_screen_counts.tsv` and
`species_screen_read_lengths.tsv`), so `SPECIES_SCREEN_CALL` stages two files however many samples there are, and
writes `species_screen_species.tsv` and `species_screen_calls.tsv`. `--species_screen_db_dir` must hold
`uniqueKmers.tsv.gz`, `breadthKmers_core.tsv.gz`, `matrix.tsv` and `genomeSizes.tsv`. The v4 DB is installed on njh at
`/tank/data/plasmodium/wgs_species_pan_genomes/species_kmer_db/v4_placed` (README, build scripts and the v2 parent beside it).
The screen steps need an elucidator with the 2026-12-02 programs (njh's global install has them; the image doesn't yet).
First run (njh `~/claude_scratch/speciesdb/nf_test`, 4 samples at 300k pairs, Nextflow 26.10, docker
for subsample/fastp, the screen on the host's elucidator): every task completed, mates stay paired, and the
calls match the 1M-pair analysis (PA0339-CW Pow present/piled, QP0216-C Poc present, SRR25642560 Pow present/low_reads).
Rerun on njh's rebuilt global elucidator (2026-12-03): all four tables identical.
Breadth depends on depth: pow ERR8666768's 0.22% Poc pile-up has breadth 0.67 at 300k pairs (trace) against 0.37 at 1M
(localized), because fewer pile-up reads re-hit the same k-mers. Its call is below the share cut-off either way, but
`localized` needs depth; keep the 2M default.

1. **Random subsample.** `--species_screen_read_pairs` (default 2M; 0 means all), with a fixed seed and
   the same draw applied to both mates (e.g. `seqtk sample -s <seed>`, or an elucidator
   reservoir-sampling command). The whole file is still read, but that is I/O-bound and far faster
   than mapping.
   Then trim the subsample with fastp (poly-G, adapters) so `frac_of_total` and the subsample budget aren't spent on junk;
   in the WGS preprocess, screen `FASTP_TRIM` output. Use the mean trimmed length to pick the matrix. Use the WGS
   preprocess fastp settings unchanged: old low-quality runs (GA II era) lose most reads to quality trimming, and that is
   accepted since the pipeline targets modern data.
2. **Classify** each pair: `elucidator countingUniqKmersFromSetsBestSet --hardCountOff 2 --kmerTable
   <db>/uniqueKmers.tsv.gz --breadthKmerTable <db>/breadthKmers_core.tsv.gz`. The breadth table (each species' core
   k-mers, one orientation, set named by species; `make_breadth_table.py`) adds `breadthKmers, breadthHits,
   breadthDistinct, breadthExpected, breadth` columns to the output; without it the output is unchanged.
   `--kmerHitsOut` dumps every hit k-mer (set, canonical code, pairs) for diagnostics such as placing hits on a genome.
   Cost on 1M pairs with 10 threads: 49 s / 10.4 GB without breadth, 70 s / 11.5 GB with it. The breadth table belongs
   in the DB build (`build_plasmodium_species_db.nf` manifest).
3. **Summarize** to `species_screen.tsv`, per sample × species:
   - `reads`, raw share, corrected DNA share (`dnaFrac`, simulated matrix at the mean trimmed length), genome copies
   - `breadth` = distinct core k-mers hit / K(1 − e^(−H/K)), for H core-k-mer hits over the species' K core k-mers.
     Reads spread over the genome give about 1; reads piled on a few loci re-hit the same k-mers and give far less
   - `genomeWideFrac` = `dnaFrac × min(1, breadth)`, the share carried by genome-wide reads
4. **Call** (prototype `calls.py`, validated below). The primary species has the largest `dnaFrac`. Every other species
   with `reads ≥ min_reads` (20) is:
   - `present` if `genomeWideFrac ≥ --species_coinfection_min_frac` (default 0.005); flags `piled` (breadth < 0.6:
     pile-ups on top of genome-wide reads) and `low_reads` (< 100 reads: can't rule out reads from another sample)
   - `localized` if breadth < 0.6 and below the cut-off (cross-mapping onto a few loci)
   - `trace` otherwise (genome-wide but too low to tell from carry-over or index hopping)

   A sample is co-infected if any species is `present`. Writes `species_calls.tsv`, plus a run report. Organelle
   k-mers are not used: ovale organelle k-mers gave a spurious Poc signal (see Validation).

## Stage B: species registry

Implemented 2026-12-03, simpler than first planned. The combined host genomes (C1) serve every species, and the contig →
species labels replace a contig prefix, so only the final reference is per species:
- `--plasmodium_species_table`: tab separated, header `species	final_genome_fasta`. On njh:
  `/tank/data/plasmodium/wgs_species_pan_genomes/plasmodium_species_final_refs.tsv` (Pf3D7, PvP01, PmUG01, Poc221,
  Pow222, PkH from `plasmodiumRefGenomes`; Nick chose Poc221/Pow222 over PocGH01/PowCR01 for the ovales).
- `--species_separation_genome_fasta_fnp` / `--species_separation_contig_labels_fnp`: the separation genome and its labels.
  On njh: `.../wgs_species_pan_genomes/separation_genome/` (v2, 2026-12-03: `allPfPvPmPocPowPk.fasta`, 26,798 contigs,
  228 Mb; `scripts/build_separation_genome.sh` + `rotate_pad_organelles.py`; bwa index verified; README there).
  - Nuclear: the parasite half of the combined host1 genome, with the same contigs and masking.
  - Organelles: one mitochondrion and one apicoplast per species, from the final refs. Each is rotated to Pf3D7's start and
    strand and padded with its own first 300 bp, so reads across an assembly's cut point align in full.
  - All pan-genome `_MIT`/`_API` contigs and blocks are dropped, along with other organelle-like contigs (MalayanPk1
    MF373419/MF373420 pieces; `Pow222_Contig_501`, a Pm mitochondrion fragment in Pow222).
  - v1, the host1 parasite half as it was, is in `separation_genome_v1/`. Its only Pow mitochondrion was PowCR01_MIT, which
    has 13 mismatches, a 4 bp insertion and 1 bp and 123 bp deletions vs Pow222/PowML03. That sent Pow mito reads to Poc.
- Params: `conf/params/wgs_plasmodium.config`.

**One resource directory (2026-12-15).** `--plasmodium_resource_dir` replaces the 10 reference flags of the three species
workflows (`lib/PlasmodiumResources.groovy`).

> Superseded on 2026-12-24: that directory is now a subtree of one reference tree, and the zips below are the five archives
> described in [reference_packages.md](reference_packages.md#one-tree-several-archives-2026-12-24). The paths and sizes in this
> entry are what v1 looked like as three packages.
- njh: `/tank/data/plasmodium/plasmodium_wgs_resources/v1` (42 GB, 32 GB on the compressed `/tank`), with the three zips to upload to
  Zenodo beside it: `plasmodium_wgs_resources_v1.zip` (2.6 GB, everything but the bwa and minimap2 indexes) and
  `plasmodium_wgs_resources_v1_human_bwa_indexes.zip` (7.6 GB, optional) and `plasmodium_wgs_resources_v1_human_minimap2_indexes.zip`
  (11.3 GB, optional).
- `setup_reference_tree.sh`, in the package, checks a download and builds the indexes it lacks, then compares them with the originals'
  md5s. Tested in the elucidator image on njh: 11 min with the human bwa zip, 1 h 26 min without, byte-identical both times.
  The human minimap2 indexes build in 1.5 min each but peak at 22 GB of memory (the same with 1 thread), against 12 GB for mapping with
  them, so they have their own zip. `-w` builds on a local disk,
  for a package on NFS.
- `manifest.tsv` maps param to path, relative to the directory. Individual flags win. A genome and its contig list are taken from
  the same place, never one from each.
- Every file in `md5sum.txt`, indexes included, must exist, or the run stops at the start.
- Built by `assets/plasmodium_wgs_resources/build_resource_dir.sh` from the directories in this doc. Copies are checked against the
  md5s recorded when the genomes were built.
- `genome_sources.tsv` (accession, use, changes, citation keys) and `references.bib` credit the sources. The Plasmodium and human
  accessions were confirmed by comparing sequence lengths with NCBI. Pf7G8 (Otto 2018) has no assembly accession in NCBI or ENA.
- The human genomes' low-complexity masking was `bbmask.sh window=80 entropy=0.70 ke=5`, for both (from
  `wgs_processing_developmental.qmd` in elucidator's `development/WGS/`).

## Stage C: `wgs_preprocess_plasmodium.nf`

### C1. Host depletion

Today each species has its own host genome: masked human + that species' pan-genome + mycoplasma. The
species half matters. Without it, parasite reads in regions similar to human are pulled to human. With
it, the filter can be lenient and remove more human. There are two options for co-infections:

- **(a) Primary species' host genome.** The minority species' reads in its own human cross-map regions
  are lost, because those regions aren't masked and the minority genome isn't in the parasite half.
  Measure how much is lost.
- **(b) One host genome: human masked against the union of all species' masks, plus every species'
  pan-genome.** It works the same for any species, but the index is bigger (about 3.1 Gb human +
  roughly 200 Mb parasite, so the parasite part adds under 10%). The real speed cost is unknown, and
  minimap2/bwa time may also change with more competing hits. **Benchmark**: same reads, both
  genomes, wall time and kept/lost read sets, with the existing sweep scripts in
  `elucidator/development/WGS/wgs_processing_developmental.qmd`.

Mask BEDs that can be unioned (all on the same low-complexity-masked human, each work dir has
`combined_union_mask.bed` and per-aligner `mosdepth*/p?_crossmap_regions_to_mask.bed`):
- Pf T2T / GRCh38: `/tank/data/plasmodium/falciparum/wgs_processing_developmental_area/pf_on_human{,_GRCh38}_masking_work/`
- Pv T2T / GRCh38: `/tank/data/plasmodium/vivax/wgs_processing_area/pv_on_human_masking_work/{T2T,GRCh38}/`
- Pm, Poc, Pow, Pk T2T / GRCh38: `/tank/data/plasmodium/wgs_species_pan_genomes/human_masking_work/<sp>/{T2T,GRCh38}/`
  (made 2026-11-29 by `scripts/build_human_crossmap_masks.sh` there; only the masks, no host fastas yet)

T2T mask sizes: Pf 28.9 Mb (13 assemblies), Pv 209 kb (3), Pm 445 kb (1), Poc 320 kb (2), Pow 527 kb (2),
Pk 827 kb (2). GRCh38 is within 10% of each.

**The mask rule is not comparable across species.** A bin is masked when its depth *summed over the species'
assemblies* is ≥ 10, so the bar falls as assemblies are added: about 0.8x per strain for Pf, 10x for Pm. With
"any one assembly ≥ 10x" instead, Pf is 2.29 Mb, Pv 26 kb, Poc 133 kb, Pow 237 kb, Pk 295 kb, and Pm unchanged
(`scripts/mask_threshold_compare.sh`, tables in that README). Option (a) can keep the summed rule, which the Pf
host-filter tests validated. For option (b), the summed-rule union is almost all Pf mask, about 1% of human, so
the benchmark should compare both rules.

**Benchmark (2026-11-30, `/tank/data/plasmodium/wgs_species_pan_genomes/host_genome_benchmark/README.md`).**
The production host1 chain was run on 1M simulated pairs per species and 1M real human pairs against six
genomes: Pf, Pv and all-species, each with the summed and the single-assembly ("max") mask.
- Option (a) removes 5-17% of any species that is not in the genome as human (38% of Pf on the Pv genome).
  Option (b) removes ≤ 8 per million for every species.
- Human pairs kept: all_max 0.66%, all_sum 0.85%, pf_max 0.64%, pf_sum 0.82% (production Pf: 0.81%).
  The max rule keeps about 1,800 fewer human pairs per million and costs no parasite reads.
- CPU time on human and own-species reads is the same. Option (b) is 5-20x cheaper on other species' reads,
  because they no longer fall through to bwa. minimap2 memory is 11.7 GB vs 11.4 GB.
- **Chosen (Nick, 2026-11-30): option (b) with the max rule (`all_max`).** Installed as T2T and GRCh38 versions in
  njh `/tank/data/plasmodium/wgs_species_pan_genomes/host_genomes/` (`allPfPvPmPocPowPk_maxcrossmasked-{T2T-CHM13v2.0,GRCh38.p14}_mycoplasma.fasta`,
  contigs files `{T2T-CHM13v2.0,GRCh38.p14}_host_chroms.txt`; README there). Caveat: about 1,300 per million human pairs land
  on parasite contigs, spread across species (Pf 455, Pm 266, Pk 223, Pow 217). The screen (C2) must treat these
  as background before calling a minority species.
- **Reagent contaminant + mycoplasma filter (2026-12-03), a separate step, not in the host genomes:**
  - 25 reagent/kit contaminant bacteria (`/tank/data/genomes/reagent_contaminants/`, 140 Mb) plus *M. orale/arginini*.
    They were chosen from the 4-sample test's unmapped pairs (Ralstonia, Burkholderia, Pseudomonas, Pandoraea) plus the
    usual kit-contaminant genera.
  - Reads are mapped with minimap2 to the separation genome plus these bacteria and mycoplasma (njh
    `.../wgs_species_pan_genomes/contam_filter/`, 370 Mb, `scripts/build_contam_filter_genome.sh`). Pairs on the 54
    `contam`/`myco` contigs are removed (`BAM_FILTER_BY_CHROMS`), and unmapped pairs stay. What minimap2 leaves unmapped
    then goes through bwa (`-M`) against the same genome and filter, like the host chain's second pass.
  - **Order (2026-12-23): minimap2 before the host passes, bwa after them.** Both used to run after the host passes.
    Once mycoplasma left the host genomes that hid most of it: of PfDd2's 748 mycoplasma pairs (score ≥ 50% of the
    pair's length, better than parasite and unmasked human by ≥ 10), host1 called 217 human and left 463 unmapped, and
    68 reached the filter. None reached the final BAM. Mapped to the contaminants first, all 748 are caught.
    - **`-s 140`** on that minimap2 pass (`conf/base.config`), because it now sees all the human reads. At the default
      `-s 40`, 429 of the 452 pairs it took from 3M pairs each of ST130 and 8078138168 weren't clear contaminants,
      and 426 of those scored as well or better on human. At 140 it was 2 of 12, with all 748 of PfDd2's still caught.
    - **bwa stays after the host passes**, on what the last host bwa pass kept, so it doesn't align every human read.
  - **Host-unmapped reads were lost with `--wgs_host2_filter false` (fixed 2026-12-23).** host1's bwa filter wrote its
    unmapped pairs to a separate file for host2, and without host2 nothing read it: 56 to 250,844 reads per sample in
    the 14-sample test. The last host pass now keeps them, as host2's always did.
  - Params: `--wgs_contam_filter_genome_fasta_fnp` (its `.mmi` and bwa index beside it) and
    `--wgs_contam_filter_contigs_fnp contam_myco_chroms.txt`. Null skips the step. Counts go to
    `fastp_and_filter_info/<sample>_contam_{minimap2,bwa}_filt_*`.
  - **Why not in the host genome:** appending the bacteria there (`host_genomes_contam/`, built and tested, now unused)
    took minimap2 from 11.8 to 19.9 GB. Its index holds 16,384 hash tables that double when 77% full, and the host index
    sits at ~98.5% of the point where they all double (~413M minimizers), so the 140 Mb tipped it.
  - **Headroom:** the current host index has about 40 Mb left before the same jump.
  - Simulated parasite reads, organelles included, didn't go to any contaminant.
  - **4 test samples:** the filter removed 45k reads (PA0339-CW) and 125k (QP0216-C), at 2 GB. The bacteria-in-host
    version had removed Pf/bacterium chimeras (21-29 Pf pairs of ~780k) and PA0339-CW's trace "Pk" (23 pairs, bacterial).
  - **Full depth (PA0339-CW):** 2.3% of reads removed, 2.3 GB. Minimap2 alone removed about 25k fewer pairs than
    with the bacteria in the host genome, which had a second bwa pass.
  - **bwa pass (added 2026-12-03):** on minimap2's unmapped pairs it removed 24,834 more in PA0339-CW (closing that
    gap) and 10,139 in QP0216-C (1M), mostly Ralstonia, Achromobacter, Burkholderia, Delftia, Pseudomonas: divergent
    strains minimap2's seeds miss. Without it, all but 4 and 2 of those pairs were unmapped at separation; those 6
    went to Pf and were bacterial, a Pf/Staph chimera, or weak partial hits. bwa took 11 s at full depth.
- **Held-out Pf check** (same README): 34.9M pairs simulated from 43 Claessens PacBio assemblies, none of them in
  allPf. Each assembly was split at N gaps, human pieces were screened out with the qmd bbsplit script, and pieces
  of at least 20 kb were kept. Excluding human/mycoplasma stretches still left in the assemblies, the filter loses
  34-51 pairs per million.
  - var loses 0.036% (all_sum), 0.049% (pfprod), 0.052% (all_max), 0.055% (pf_sum) or 0.078% (pf_max).
  - rifin and stevor each lose under 0.04%.
  - The combined genome loses fewer held-out Pf reads than the Pf-only genome under the same rule.
  - The max rule costs about 150 var pairs per million var pairs, for about 1,850 fewer human pairs kept per million.
  - About half of the losses are pairs with one mate on Pf and one on human, removed by `--any_mate`.
  - The production k15 index (`pfprod`) used about 2x the minimap2 CPU of the `-x sr` indexes on Pf reads.

### C2. Screen

Read `species_screen_calls.tsv` (`--species_calls`), or run Stage A inline on the host-depleted reads (implemented:
subsample → `SPECIES_SCREEN_COUNT` → `SPECIES_SCREEN_CALL_SAMPLE`, one call per sample so a sample's separation doesn't wait
for the rest; all samples' tables are also merged into `<outdir>/species_screen/`). The host-depleted reads are already
trimmed, so the screen skips fastp, and 2M pairs of them carry far more parasite than 2M raw pairs.

**Implemented 2026-12-03** (`wgs_preprocess_plasmodium.nf`, `subworkflows/local/WGS/run_wgs_preprocess_plasmodium.nf`,
`modules/local/species_separation/main.nf`): fastp → the wgs_preprocess_one_species host chain (normally on the combined T2T / GRCh38
host genomes) → screen → separation → each called species' pairs mapped to its final reference with markdup, published as
`<outdir>/<species>/<sample>.sorted.bam` (`SPECIES_MAP_BWA_MARKDUP` carries the species; read group SM stays the sample).
Separation tables: `<outdir>/species_separation/`; per species summaries: `<outdir>/fastp_and_filter_info/<species>/`.
Samples with primary `none` or no call are skipped with a warning. `--wgs_skip_existing` skips a sample with a BAM under any
species directory.

### C3. Species separation (`--wgs_separate_species auto|always|never`, default `auto`)

Implemented as `SPECIES_SEPARATE`: `bwa mem -a -P -K 100000000` to the separation genome (Stage B), piped to a BAM in bwa's
read-name order. `-P` is needed because a pair that bwa pairs gets only one record per mate even with `-a`, so the other
species' alignments are lost and score 0; 64% of PA0339-CW's ovale-mito pairs were like that. `-K` makes the output
independent of the thread count. Then `elucidator bamExp BamAssignPairsBySpecies --contigLabels <labels> --minScoreMargin 10 --ambiguousTo mostAbundant`.
A pair's score for a species is its two mates' best AS on that species' contigs added (an unaligned mate adds 0). Outputs
`<sample>_sep_<species>_R{1,2}.fastq.gz` for every species plus `_ambiguous` and `_unmapped`, `_speciesAssignment.tsv`
(unique, ambiguous added, written, share) and `_ambiguousSets.tsv` (tied species set, pairs, given to).
- **Ambiguous pairs** (`--species_ambiguous_to`, 2026-12-03):
  - `most_abundant` (default): each tied set goes to whichever of its species has the most unique pairs in the sample.
    The assigner holds each set's pairs in a temporary file until the unique counts are known. A set where no species has
    a unique pair stays ambiguous.
  - `primary`: a tied pair goes to the primary only when the primary is in the tie. With a Pf primary, that left
    PA0339-CW's ~30,900 Poc/Pow ties with no species and thinned its Pow mitochondrion.
  - `none`: tied pairs are left out.
  - With `most_abundant`, a minor Poc/Pow still loses the reads it shares with the major. Nick accepts that for now.
- **Unmapped pairs** (no alignment in the separation genome) are left out of a co-infected sample's species BAMs (Nick,
  2026-12-03). A single-species sample maps all its host-depleted reads as usual, unmapped ones included.
  - In the 4-sample test the unmapped pairs were mostly reagent bacteria: Ralstonia, Burkholderia, Pseudomonas, Pandoraea.
  - They also held a little Pf sub-telomeric sequence that isn't in `allPf`.
- Only the primary and `present` species are mapped; localized and trace species' pairs stay in the separation fastqs (not
  published). Margin set from simulation (Validation).
- **A species the screen never saw gets its pairs rerouted to the primary** (2026-12-22). If a species is absent from
  `present`, `localized` *and* `trace`, it cannot be in the sample, so its bin holds pairs mis-assigned away from the
  primary rather than real reads of that species; they go to the primary instead of being dropped. A species in any of
  the three columns is never rerouted, which is what makes this safe: keyed on `present` alone it would fire only at
  trace level, where at 0.2% Pk it would move 1,993 genuine Pk pairs into the Pf map to recover 157 Pf pairs. The
  primary's final map then takes several bins, concatenated (gzip members join without recompression).
- **Telomeric repeat and the separation genome** (2026-12-22). The telomere heptamer GGGTT(T/C)A is conserved across the
  genus — 36.1% GGGTTCA in pf against 36.8% in pk — so it carries no species signal, but the assigner will still score
  it, and the six assemblies hold very different amounts: 9,115 ppm in pk against 3,056 (pf), 1,942 (pv) and 667-738
  (pm, poc, pow). Tracts ≥150 bp, the length a 150 bp read needs to align end to end, run 142 in pk against 61 in pf and
  0-3 in pm/poc/pow, which is why pk won these pairs and the low-density species never did. Worst of all is the PkH
  archived bin (`PKNH_00_v2_archived_contig_*`, 139 contigs / 0.41 Mb) at 13.7% heptamer, which supplied the winning pk
  alignment for 72% of mis-assigned pairs in a held-out Pf set. `assets/plasmodium_wgs_resources/clean_separation_genome.py`
  drops those contigs and masks heptamer tracts (100 bp windows ≥80% heptamer, 0.041% of the genome), and
  `build_resource_dir.sh` derives `separation_genome/` with it instead of copying the pan-genome.
  - Measured on 997,482 held-out Claessens/Gambia Pf pairs: mis-assigned to pk 394 → 157 (dropping the archived bin
    alone) → 21 (masking as well); coverage lost in the terminal 5 kb of each chromosome 6.53% → 3.02%, core 0.0042%.
  - **Telomere healing stays detectable.** A read that is part unique sequence and part heptamer still aligns by its
    anchor. 90 pairs tiling the healed end of `PfDd2_08` (1,365,744 bp against Pf3D7's 1,472,805, the chr-8 truncation
    that removes hrp2; its last 343 bp are heptamer) gave pf 87 / pk 3 on the pan-genome as shipped, and pf 90 / pk 0
    after cleaning. Nothing became unmapped under any variant. Reads that are ≥85% heptamer lose their confident call
    and become `ambiguous`, which `most_abundant` then folds into the dominant species.
  - In Pf+Pk mixtures the cleaning holds: pf→pk stays at 21-33 from 0% to 2% Pk, at the cost of genuine pk leaking into
    pf rising from 48 to 74 per million at 2%. Not tested near equal Pf:Pk, where the `most_abundant` tiebreak is a
    coin flip.
- **Full depth** (PA0339-CW, ~15M pairs, 2026-12-03; first run with the bacteria in the host genomes): 41 min end to end.
  - `SPECIES_SEPARATE` took 17 min and 3.3 GB on 4 CPUs, and wrote ~19 GB to its work dir (the `-a` BAM plus fastqs).
  - Final Pf map 8 min and 2.5 GB, Pow 52 s.
  - Pf 11.84M pairs, Pow 1.89M (464k of them ambiguous pairs given to Pow), Poc 2,775, unmapped 624k (4.3%).
  - That run's host minimap2 steps peaked at 29.2 GB (host1) and 19.8 GB (host2): the bacteria in the index, plus
    samtools sort buffers.
  - Rerun with the separate contaminant filter and unsorted host BAMs: host1 minimap2 12.1 GB, host2 11.8 GB, host
    BAM filters 56 MB, contaminant filter 2.3 GB, separation 2.7 GB, final maps ≤ 2.3 GB. Same species results.
  - Host BAMs are no longer coordinate sorted (all four host-filter pipelines). `BamFilterByChroms` only needs mates
    together, and the kept reads were verified identical for `wgs_preprocess_one_species` and `rnaseq_process_pf`.
  - Final mapping uses `bwa mem -K 100000000`, so it doesn't depend on the thread count or the kept reads' order.

1. bwa maps the reads to the combined pan-genome (contigs named with a species prefix).
2. **Assign pairs by species-level uniqueness, not MAPQ.** MAPQ answers "is this the best place *in the
   whole genome*?". A read from a multicopy gene or paralog family (var, rifin, stevor, rRNA,
   duplicated genes) has MAPQ 0 even when every candidate location is in the same species. A MAPQ ≥ q
   rule therefore drops those genes, which is the problem hit in the Pf/human filtering. Do this
   instead:
   - collect all alignments of the pair (`bwa mem -a`, or XA with a raised `-h` cap; the default `-h 5`
     drops XA for reads with more hits, which are exactly the multicopy ones)
   - group the hits by species and take each species' best pair score
   - pair → species X if X's best score exceeds every other species' best score by ≥ Δ; `ambiguous` otherwise
   - with `--species_ambiguous_to most_abundant` (default), ambiguous pairs go to the most abundant tied species
   - this is the same rule as the Pf/human filter ("doesn't match human", not "MAPQ high"), applied
     across species. It needs a new elucidator command, or a mode for `BamFilterByChroms`
3. Each species' reads are remapped to that species' `final_ref` with markdup, giving one BAM per
   species plus a separation summary (pairs per species, ambiguous share and where it went).
4. Δ and the default for ambiguous pairs come from the simulated mixtures (below). In particular,
   check how many multicopy-gene reads end up ambiguous between species and whether that changes
   when they are given to the primary.

`wgs_preprocess_one_species.nf` keeps working (later a `species = pf` wrapper), so the current Pf and Pv
setups aren't affected.

### C4. Residual host (`--wgs_host_residual_filter`, default on)

`HOST_RESIDUAL_FILTER` runs after the contaminant filter and before the screen, on every sample, whether or not
species separation triggers. It is the same alignment and assigner as C3 — `bwa mem -a -P -K 100000000`, then
`BamAssignPairsBySpecies --minScoreMargin 10` — against a different genome: the cleaned separation genome plus the
**unmasked** host, with every contig labelled only `parasite` or `host`. `--ambiguousTo parasite` folds ties the
conservative way, and the `parasite`, `ambiguous` and `unmapped` bins are concatenated back into one pair of fastqs.
Only pairs positively called host are dropped.

The label is `host`, not `human`: the host is human for clinical samples but needn't be — WGS of a mosquito midgut
would put a mosquito genome here and nothing else about the pass changes.

**The genome is assembled, not shipped.** Both halves already ship — the parasite half as this package's
`separation_genome/`, the unmasked human as the genome reference package's `host/T2T-CHM13v2.0.fasta` — so
`assets/plasmodium_wgs_resources/make_host_residual_genome.sh` joins them and writes the labels after download,
rather than the packages carrying a third copy of 3.4 GB. It reproduces the measured genome byte-identically
(verified 2026-12-22). It must be given the *cleaned* separation genome: run against the published v1, which
predates the cleaning, it keeps the 139 PKNH_00 archived contigs.

**Why a separate pass, and why unmasked.** C1's host passes are *absolute*: a pair goes if it maps to a cross-masked
host genome. The host regions that cross-map to Plasmodium are N in that genome, so reads from them cannot be
removed there — and they are exactly the reads that then land on the final reference. Measured on njh 2026-12-22,
200,000 of ST126's human-called reads: 83% of their Pf3D7 placements fall in five 1-kb windows that are pure (TA)n
and poly-A/T (`Pf3D7_14_v3:1,675,000`, `Pf3D7_09_v3:1,135,000`, `Pf3D7_06_v3:1,219,000`, `Pf3D7_06_v3:858,000`,
`Pf3D7_03_v3:677,000`), with only 37% properly paired; against unmasked human they are 98% properly paired on the
acrocentric, satellite-rich chromosomes (chr15 takes 96%). Masking is what lets them through, so only an unmasked
human reference can take them back. The two tests are complementary by construction: masking stops the absolute test
eating Pf, and this relative test recovers what masking let through.

**Why one collapsed parasite label.** It makes the question parasite-vs-human instead of which-species, so the
species margin, telomeric repeat and the heptamer asymmetry stop mattering here — they are artifacts of making one
alignment answer two questions. Held-out Pf retention rises from 999,147 to 999,974 per million for identical human
removal.

**Measured (njh, 2026-12-22; `~/claude_scratch/hrf/`)**

| measurement | result |
|---|---|
| 1,000,002 real human pairs (ERR3239276/81/83), parasite + unmasked T2T | 22 pairs/M called parasite |
| the same against parasite + unmasked GRCh38 | 31 pairs/M |
| held-out Claessens Pf, 997,482 real pairs | 989,848 parasite + 7,608 unmapped, **26** lost to human |
| simulated reads, all six species | pf 2, pv 0, pm 0, poc 0, pow 2, **pk 160** human pairs/M |
| delivered Pf3D7 BAMs of the three UCSF outliers | ST126 78.8% human, 4051126240-ST326 31.6%, ST130 6.65% |

T2T is chosen over GRCh38: the two are within noise (with ambiguous kept separate it is 6 vs 4), but T2T is already
the host1 genome, so it costs no extra download.

**`unmapped` is kept, unlike C3.** Mapped back to Pf3D7 with the pipeline's own `bwa mem -M`, **zero** of the 6,091
unmapped human pairs put even one mate on Pf3D7, and M2's 7,608 unmapped Pf pairs gave 1 read. So the bin is
genuinely "matches neither", it never reaches the final BAM, and dropping it would throw away 0.76% of real Pf for
nothing.

**Counts.** The module writes a `totalReadCounts`-shaped table with `filter = residual_host_filt`, so it row-binds
with the host and contaminant passes and `WGS_BUILD_FINAL_SAMPLE_SUMMARY` gains `human_filtered_reads`,
`residual_host_filtered_pct_of_input` and `residual_host_kept_reads`; its kept count becomes the final-BAM
denominator. The per-sample `_hostfilt_speciesAssignment.tsv` is published under `<outdir>/host_residual_filter/`.
The `filter` value is `residual_host_filt` and deliberately does **not** start with `host`: the summary selects the
absolute host passes with `^host` (plus the legacy `host_unnamed` fallback), which would otherwise swallow it.

**Open: whether host2 can then go, and what it is actually for.** With this pass in place GRCh38 (host2) earns
little: of 1 M human pairs, 6,478 survive host1 and 6,145 survive host1+host2 — 333 more removed — but after the
relative filter the arms leak 15 vs 14 pairs/M. It costs 7 held-out Pf pairs, 14.5 GB and a whole minimap2+bwa pass.
Before dropping it, though, two things it uniquely covers were checked (njh, 2026-12-22):

- **The mitochondrion, which host1 is missing — but C4 already covers.** The NCBI T2T-CHM13v2.0 assembly
  (`GCF_009914755.1`) has **no mitochondrion at all**: the download is 24 records ending at chrY. The shipped
  `host/T2T-CHM13v2.0.fasta` has 25 because GRCh38.p14's `NC_012920.1` was grafted on by hand (recorded in
  `assets/plasmodium_genome_refs/genome_sources.tsv`, and byte-identical to GRCh38's copy). host1's filter genome
  was built from the unaugmented assembly, so that addition never reached it — its removal list is 26 entries, no
  chrM — while GRCh38's host2 genome has chrM and lists it.

  **But C4's genome is assembled from the shipped 25-record T2T, so the relative pass does remove mito reads, and
  they are the largest single thing it catches:** of the host-called pairs in the M3 arm where host1 ran alone,
  `NC_012920.1` took 106 primary alignments — more than any nuclear chromosome. So host2's mitochondrial advantage
  is already neutralised, and adding a cross-masked chrM to host1 (16.5 kb) is now an optimisation — catching those
  reads absolutely and earlier — rather than the hole it first looked like. Masking it would matter: Plasmodium has
  its own mitochondrion and the conserved *cox1*/*cob* stretches are exactly what the cross-mask exists for.
- **Alternate haplotypes and patch scaffolds, which T2T has none of.** Of the 333 pairs/M only host2 removes, 83%
  land on primary GRCh38 chromosomes — the same core sequence T2T has, so no unique capability — while 10% (33
  pairs/M, 23 distinct contigs) land on non-primary scaffolds and 7% on chrM — and the chrM share is already
  covered by C4, per the bullet above. The non-primary hits are led by
  `NT_167249.2` = **HSCHR6_MHC_SSTO_CTG1**, a 4.9 Mb MHC/HLA alternate haplotype, plus chr8/chr15/chr1 FIX and
  NOVEL patches. GRCh38.p14 carries 680 such contigs, 210 Mb in all; T2T is 25 contigs, 3,117 Mb, one haplotype,
  no alts. **33 pairs/M is a floor, not an estimate:** the benchmark is three individuals, which cannot sample HLA
  diversity, and this is per-individual sequence by construction.

**Screened 2026-12-22: the hybrid is not worth building, and host2 can go.** The 680 non-primary GRCh38.p14
scaffolds were aligned to T2T (`minimap2 -cx asm20 -N 100 -p 0.1`) and their real sequence (210.1 Mb span, 11.0 Mb
of it N, so 199.2 Mb real) checked for anything T2T has no homolog for:

| identity floor | sequence with no T2T homolog | share of real |
|---|---|---|
| >= 90% | 0.8 Mb | 0.4% |
| >= 95% | 1.0 Mb | 0.5% |
| >= 99% | 6.8 Mb | 3.4% |

At >= 95% only 138 of 680 scaffolds carry *any* unique sequence and just 2 carry more than 100 kb; by class,
alt loci hold 0.8 Mb of their 100.5 Mb and the 164 FIX patches hold essentially none of their 65.6 Mb. So GRCh38's
non-primary content is ~99.5% sequence-redundant with T2T, and a "non-redundant hybrid" would be +0.03% of T2T, not
the ~7% a whole second genome costs.

That left the question of why host2 then caught 33 pairs/M on these scaffolds. **It is not masking:** the T2T
intervals homologous to the MHC haplotypes are 0.9% N in host1, *less* masked than the 3.1% genome-wide baseline.
It is read-level divergence — a 95%-identity haplotype is ~7 mismatches per 150 bp read, which `minimap2 -cx asm20`
aligns happily and `bwa mem` on a short read often will not. Simulating 2 M 150 bp PE pairs across all 680
scaffolds and running the real host1 pass settles the size of that:

- host1 removes **99.821%** of alt-derived pairs; 3,567 survive.
- Of the survivors, **667 land on a parasite contig** (335 per million alt-derived reads); the other 2,900 map
  nowhere, and per the bin check above those never reach a final BAM.
- Feeding those 667 through C4's relative test removes **658 of 669 (98.4%)**, leaving 11.

So host1 and C4 together already handle alt-haplotype reads to within ~5 pairs per million *alt-derived* reads, and
recovering even those would need the whole 210 Mb rather than the non-redundant 1 Mb, since what leaks is
divergent-but-homologous sequence, not novel sequence. **Conclusion: drop host2 rather than replace it.** Keeping
GRCh38 costs 7 held-out Pf pairs, 14.5 GB and a full minimap2+bwa pass to buy ~1 pair per million once C4 is on.
Adding a cross-masked chrM to host1 (16.5 kb) when it is next rebuilt is the one piece worth carrying over.

Masking itself stays necessary either way: it is what stops the *absolute* passes eating Pf, so the cross-mask BEDs
and the masked genomes are not made redundant by C4.

**A read-level low-complexity filter is not an alternative.** fastp's complexity metric counts bases that differ
from the next base, so (TA)n scores 100%: of 200,000 of ST126's human-called reads, mean complexity is 93.2% and
exactly **one** would fail `--complexity_threshold 30`. It removes ~none of this population while costing real Pf
coverage (0.71% of 25 bp bins lose ≥20%, measured over 57 simulated Pf sets), and some analyses need the
low-complexity regions. See `wgs_processing_developmental.qmd`.

## Stage D: screening BAMs from the Pf-only pipelines (`wgs_bam_species_screen.nf`)

Added 2026-12-04. Many samples went through `wgs_preprocess_one_species.nf` / `wgs_host_depletion.nf`, whose final BAMs are
`bwa mem -M` against Pf3D7 (all host-depleted pairs, unmapped ones included, coordinate sorted and indexed). This entry
finds the ones that need `wgs_preprocess_plasmodium.nf`, without re-running the host filter.
- Files: `wgs_bam_species_screen.nf` and `modules/local/bam_species_screen/main.nf`. It reuses `SPECIES_SCREEN_COUNT`.
  The BAM handling is in elucidator (develop, `kmerSetExp_bamSpeciesScreen.cpp` and `kmerSetExp_speciesScreen.cpp`):
  `bamSpeciesScreenExtract` and `speciesScreenCall --bamScreenStats`, so it needs an elucidator built from develop on or
  after 2026-12-04. A first version used shell scripts (samtools + awk); the C++ port gives byte-identical outputs (see
  the validation below).
- Params: `conf/params/bam_species_screen.config`. `--bam_screen_input` takes a directory of indexed BAMs or a glob.
  It also needs `--species_screen_db_dir` and uses the screen's call params. The sample name is the BAM name without
  `.sorted.bam`, and `--wgs_rename_tsv` / `--wgs_samples_keep_file` apply as in the other WGS entries.

**Which pairs are screened.** Screening only the unmapped pairs is not enough. bwa aligns many other-species reads to
Pf3D7 locally with clipping and mismatches. Of all pairs in single-species runs (1M-pair test BAMs below), these mapped
to Pf3D7 with both mates at > 15% divergence (NM + clipped bases over read length): Pow 37%, Poc 39%, Pm 21%, Pv 3%, Pk 9%.
A mate is **Pf-like** when it is aligned within `--bam_screen_max_divergence` (default 0.05), and a pair is Pf-like when
both mates are. Pairs within 0.05 of Pf3D7, as % of all pairs:

| run | ≤ 0.02 | ≤ 0.05 | ≤ 0.10 | ≤ 0.15 |
|---|---|---|---|---|
| Pv ERR15861409 / QS0060-C | 0.000 / 0.02 | 0.02 / 0.08 | 0.08 / 0.19 | 0.15 / 0.30 |
| Pm ERR13604550 | 0.000 | 0.02 | 0.06 | 0.18 |
| Pk ERR9751950 | 0.01 | 0.03 | 0.07 | 0.13 |
| Pow ERR8666768 | 0.000 | 0.000 | 0.03 | 0.12 |
| Poc ERR17722869 | 0.02 | 0.09 | 0.50 | 1.30 |
| Pf QP0194-C / QP0163-C | 46.2 / 52.3 | 51.8 / 59.2 | 55.4 / 63.5 | 57.1 / 65.5 |

So at 0.05 almost no other-species pair is taken for Pf. A Pf sample still screens 40-50% of its pairs, mostly unmapped
(human and bacteria in these unfiltered subsamples). `elucidator bamSpeciesScreenExtract` splits each BAM's pairs in one
pass. It reads primary records only, holds each mate until its partner arrives, and writes the screened pairs as fastq,
reverse-strand mates restored to the sequenced strand.
- **Pf-like pairs** are counted and not screened.
- **Organelle pairs** (a mate on a contig matching `--bam_screen_organelle_contigs`, default `_(MIT|API)_|M76611|API_IRAB`)
  are counted only. The screen has no organelle k-mers (A1), and their copy number would inflate Pf. In PA0339-CW, 35% of
  pairs were on `Pf3D7_MIT_v3`. With them counted as Pf, its Pow share fell from 12.3% to 8.9%.
- **Every other pair** (both or one mate unmapped, or divergent) is written as fastq and screened with
  `SPECIES_SCREEN_COUNT`. There is no fastp step, because the Pf pipelines trimmed the reads before mapping.
- Unpaired reads and orphan mates are counted, not screened.
- **Depth: a 2M-pair subsample by default** (`--bam_screen_max_pairs 2000000`). It keeps a read when the hash of its name
  passes, the same hash as `samtools view --subsample --subsample-seed`, so mates stay together. The fraction comes from
  the index's record counts (`idxstats`). The breadth bar (0.6) was set on 2M-pair screens,
  and `wgs_preprocess_plasmodium.nf` decides separation on 2M host-depleted pairs, so this applies the same test.
  Breadth is not monotonic in depth: screening every pair of the immrse BAMs (20-45M pairs) moved real Pm co-infections
  from breadth 0.89 to 0.57 (8078138169) and 0.77 to 0.32 (8078138362), making them `localized`, while 8078138168
  rose from 0.66 to 0.95. Uneven real coverage piles extra hits on the same k-mers. Use 0 (every pair) only for counts,
  not calls.
- An unreadable BAM is retried once, then skipped, warned about and listed in `bam_species_screen_failed.txt`.

**Putting the denominator back.** `speciesScreenCall` corrects the counts with `counts = Mᵀ n` and reports shares of the
corrected pairs, so dropping Pf's pairs would make every minor species look large. Pf-like pairs (P) are added back as Pf
pairs before the call, by `speciesScreenCall --bamScreenStats <stats> --bamScreenRefSpecies pf`:
- each set's `reads` += P × M[pf][set], using the Pf matrix row at the read length nearest the BAM's mean
  (`meanReadLength` in the stats);
- `totalPairs` = all pairs in the BAM.

NNLS then returns P more Pf pairs, the same as if they had been screened at the simulated Pf rate. Breadth is not
changed, so a minor Pf (Pv- or ovale-primary sample) still needs Pf k-mer hits from its screened pairs. An earlier version
set Pf breadth to 1. That called Pf `present` at 1% in poc ERR17722869 from 870 Pf-like pairs and 0 Pf k-mer pairs.

**Contaminants and human are left to the k-mers.** Old BAMs can hold human and reagent bacteria among their unmapped
pairs, and no host or contaminant filter is run here. Shares are of species-assigned pairs only, so unassigned human or
bacteria don't move them. Species k-mers are ≥ 2 edits from human (T2T + GRCh38) and the adapter/PhiX/mycoplasma
background (A1). Real human gave 1 assigned pair per million. Bacteria have given at most trace-level hits: the 23
"Pk" pairs in PA0339-CW (C1) were below the 20-read and 0.5% bars. A contaminant filter would add minimap2 + bwa
against 370 Mb per sample, to remove reads that already can't make a call.

**Outputs** (`--outdir`):
- `bam_species_screen.tsv`, one row per sample: `bamPairs`, `refLikePairs` (the Pf-like mapped pairs), `organellePairs`,
  `screenedPairs`, `plasmodiumPairs`, `primary`, `primaryShare`, `shares` (corrected DNA share of every species not
  absent), `present`/`localized`/`trace`, `reprocess` and `reason`.
- `reprocess` is `yes` when the primary species isn't Pf, or another species is `present`, i.e. when
  `wgs_preprocess_plasmodium.nf` would map the sample differently. Trace and localized species are listed in the reason
  but don't trigger it.
- `bam_species_screen_{species,calls,pairs}.tsv`: all samples' `speciesScreenCall` tables and pair counts. The
  `reads` column of the species table includes the added Pf-like pairs.
- `counts/` holds each sample's raw screen of its screened pairs. `samples/` holds each sample's calls and summary row
  (`<sample>.species_screen_{species,calls,bam_screen}.tsv`).

**Validation (njh `~/claude_scratch/bam_screen`, `run_test.sh`).** Run natively on Nextflow 26.10 with the global
elucidator and `run_biotools`.

18 Pf-pipeline-style BAMs were made from the 1M-pair test subsamples (`make_bams.sh`: the `MAP_BWA_MARKDUP` command
against Pf3D7). They hold 4 Pf-only samples, 9 co-infections, and single-species Pv, Pm, Pk, Poc and Pow runs. Compared
with the direct 2M-pair screens of the same samples (`nf_val2m`; these BAMs have 1M pairs, so no subsampling):
- The primary species and every `present` call are the same in all 18 samples.
- Shares are within 1.7 points. The BAM screen gives Pf about 1 point less in the big mixtures, since Pf-like pairs
  convert at the simulated rate.
- The only status changes are among trace, localized and absent, all below 0.5%.
- Flags match the known status: PA0339-CW Pow 13.3% (piled), QP0216-C Poc 6.0%, PV0255-C Pv primary + Pf 4.2%, and Pow
  ERR8666768 Pow primary (`reprocess yes`). The 4 Pf-only samples are `no`.

| sample | known | primary | present | reprocess |
|---|---|---|---|---|
| PA0339-CW | Pf + Pow | pf 86.7% | pow 13.3% (piled) | yes |
| QP0216-C | Pf + Poc | pf 94.0% | poc 6.0% | yes |
| PV0255-C | Pv + Pf | pv 95.8% | pf 4.2% | yes |
| PV0327-C | Pv + Pf | pv 52.9% | pf 47.1% | yes |
| QP0097-C | Pow + Pf (+ Pm 0.5% trace) | pow 56.6% | pf 42.9% | yes |
| IGS-MWI-063sA | Pm + Pf | pm 66.1% | pf 33.9% | yes |
| PE0215-C / QG0314-C | Pf + Pm | pf 97.1 / 96.6% | pm 2.9 / 3.4% | yes |
| pow ERR8666768 | Pow only | pow 99.8% | . | yes (primary) |
| ERR15861409 / QS0060-C | Pv only | pv 100% | . | yes (primary) |
| pm ERR13604550 / pk ERR9751950 / poc ERR17722869 | single species | pm / pk / poc ≥ 99.4% | . | yes (primary) |
| QM0121-C, QM0125-C, QP0163-C, QP0194-C | Pf only | pf ≥ 99.998% | . | no |

Real full-size BAMs from the Pf-only pipeline: 12 immrse samples (njh
`/tank/cauldron/data/plasmodium/falciparum/ucsf/immrse/bams`, 1.0-3.7 GB, 12-45M pairs; `immrse_bams/`, `out_immrse/`)
against their direct 2M-pair screens (`~/claude_scratch/immrse_prelim2/prelim_*.tsv`). Every flag agrees.

| sample | direct screen | BAM screen | reprocess |
|---|---|---|---|
| 8078138168 | pm present 22.9% | pm present 20.6% | yes |
| 8078138169 | pm present 0.71% | pm present 0.66% | yes |
| 8078138362 | pm present 1.86% | pm present 1.36% (piled) | yes |
| 4089106712 | pm trace 0.41% | pm trace 0.33% | no |
| 8078137653 | pm trace 0.27% | pm trace 0.19% | no |
| 8078138148 | pm localized 0.20% | pm localized 0.17% | no |
| 4089106644 | poc trace 0.14% | poc trace 0.12% | no |
| 4089107058 | pow trace 0.06% | pow trace 0.06% | no |
| 4064928010, 4074600944, 4074608135, 4074608250 | Pf only | Pf only | no |

- Minor shares run 0-30% lower than the direct screen, relative to the share (8078137653 0.27% → 0.19%). A minor species just above 0.5% could
  come out `trace`, so treat `trace` calls at 0.3-0.5% as borderline.
- Cost per BAM: extraction 10-45 s (~2.5 of its 4 CPUs busy, 50-70 MB), count 1-1.3 min (7.4 GB), call < 1 s. Most of the
  extraction is decompressing the whole BAM, since the subsample is by read name. A whole BAM took 3-7 min to extract
  (shell version).
- Nextflow 26.10.6 and 26.04.3 gave identical tables.
- `countingUniqKmersFromSetsBestSet` segfaulted once (exit 139, 4064928010 at 49 s) and passed on retry. It is the same
  unexplained intermittent crash as the one prototype heap corruption above.
- **C++ port (2026-12-04).** `bamSpeciesScreenExtract` replaced the samtools + awk script and `speciesScreenCall
  --bamScreenStats` the adjust and summary scripts. Its fastqs (as sorted records) and pair counts are byte-identical to
  the script's on the 18 test BAMs, the 12 immrse BAMs subsampled to 2M pairs, and 3 whole BAMs. The species and calls
  tables are identical too. The summary's `shares` can differ in the 5th decimal: the C++ rounds the full value, the
  script rounded a 6-digit print. Matching `samtools view --subsample` needs its seed scramble: samtools hashes with
  `srand(seed); rand()`, not the seed itself, so the picks are the same only with the same C library. On one 1.9 GB
  BAM: 102 s CPU and 51 MB, against 122 s and 144 MB for the script.
- **njh page-cache bit flip (2026-12-04).** The rerun of 4089106712 failed on every attempt with a BGZF inflate error at
  block offset 1,777,359,662, though the first run had read the whole BAM. A cached read of that 2 MiB differed from an
  `iflag=direct` read by one byte (0x80 → 0x88). The cached block fails to inflate, and the server's copy inflates with
  a valid CRC. So the file is fine, and njh held a flipped bit in its NFS page cache (it has no ECC; see the earlier
  fastq bit flip). `posix_fadvise(DONTNEED)` on the file dropped the bad page, and the rerun matched. BGZF's CRC is why
  it failed loudly.

## Validation

- **Simulated mixtures** from held-out isolates (DB built without them). Species pairs at 50/50,
  90/10, 99/1 and 99.9/0.1, with 0%, 50% and 95% human. Measure estimated vs true fraction,
  false-positive rate, separation accuracy and per-gene loss (multicopy families in particular).
- **Negatives**: the 74 monoclonal Pv WGS samples (PRJEB89933), and Pf lab strains.
- **Known positives**: `/tank/data/plasmodium/falciparum/pfdata/mix_species_infections`.
- **Sorted-input check**: a coordinate-sorted fastq gives the same screen as its shuffled copy.

**First screen check (2026-12-01, DB v2).** Used `countingUniqKmersFromSetsBestSet --hardCountOff 2` (a pair is called for
a species if it has at least 2 hits there and no other species has 2 or more) on `uniqueKmers.tsv.gz`, with 1M random pairs per sample. It took
30 s and 12 GB per sample on the Mac, mostly loading the text table into hash sets. There were 30 samples: 23 from
`mix_species_infections` (picked from the 2022 mash screens, `*_screen_k31.tsv`), 4 Pf-only, and 3 PRJEB89933 monoclonal Pv.
Work area: Mac scratchpad `screen_test/`, njh `~/claude_scratch/speciesdb/screen_test` (subsampled reads).
- **Every mash-positive sample is detected**, with read shares that rank like the mash identities. Pv: 50-95% in strong
  co-infections, 1.9-2.3% at mash identity 0.96. Pm: 26-71% strong, 0.9-3.0% weak.
- **Poc and Pow are told apart**, which mash couldn't do. PF0810-C, PF0130-C and QP0216-C are Poc; QP0097-C, QP0111-C,
  PE0401-C and PA0339-CW are Pow. The other ovale species gets 0.1-0.3% of the dominant one's reads (e.g. PF0810-C: Poc 95.1%,
  Pow 0.29%), so a co-infection cut-off near 1% of Plasmodium reads (or a breadth check) is needed between them.
- **Negatives are clean.** Monoclonal Pv: Pf at most 0.001%. Pf-only: other species at most 0.003% (DB v1 had up to 1.3% Pv
  from adapter dimers, see A1 v2).
- **Two 2021 notes were wrong.** QS0060-C (the Pk follow-up) and QS0153-C (the Po extraction) are both Pv mono-infections
  (99.99% and 99.7% of Plasmodium reads), with no Pk or Po. QP0097-C has 0.48% Pm (mash Pm identity 0.923), which may be a real
  third species; it needs a breadth check.
- No sample had Pk, so Pk sensitivity is untested (needs a simulated mixture).
- The screen command (A2) should load the binary `.kmers` arrays instead of the text table, and report core-k-mer breadth.

**SRA single-species check (2026-12-01, DB v2).** 22 held-out public WGS runs labelled Pk, Pm, Poc or Pow
(`/tank/data/plasmodium/species_screen_validation/sra_wgs`, 2 of the 24 picked couldn't be downloaded). Same screen, 1M
random pairs each, run on njh (`~/claude_scratch/speciesdb/screen_test/sra`; about 2 min and 12 GB per sample). Shares are % of
Plasmodium-assigned pairs.
- **Pk: 5/5**, Pk 99.91-99.999%, other species at most 0.08%. This is the first Pk sensitivity data.
- **Poc: 6/6 and Pow: 6/6** called correctly, but the other ovale species gets **0.05-2.1%** in every run (Poc runs: Pow
  0.17-2.0%; Pow runs: Poc 0.05-2.1%). That is far higher than the 0.1-0.3% in the clinical set, and it shows up in both
  directions in all 12 runs, so it's most likely a DB effect (k-mers unique against the two reference panels but shared by
  other strains) rather than 12 co-infections. A percent cut-off can't separate this from a real minor ovale; it needs the
  breadth check (spread across core k-mers / the genome) or a Poc/Pow-specific pass.
- **Pm: 2/5 clean** (ERR4019159, ERR13604550, ≥99.99% Pm). The other three are mixed:
  - ERR13604675: Poc 80.2%, Pm 18.2%, Pow 1.4%. Looks like a Poc+Pm co-infection (or a mislabel).
  - ERR12119337: Pf 89.2%, Pm 10.8%. ERR12119369: Pf 98.9%, Pm 1.1%. Both are from PRJEB19807 (Sanger, HiSeq X) and look
    like Pf infections with Pm, labelled by the Pm finding.
- **LDH check of the ovale cross-signal (2026-12-01).** Poc and Pow LDH (951 bp, chr12) are identical within species
  (PocGH01 = Poc221, Pow222 = PowCR01) and differ at 30 fixed SNPs with no indels. 613 Poc-only and 613 Pow-only LDH 31-mers
  (in no other ovale, Pf, Pv, Pm or Pk genome; `~/claude_scratch/speciesdb/ovale_ldh/`) were counted in the full fastqs.
  Labelled species: 3-686 LDH pairs per run. Other ovale: 1 read in SRR28462699 (Poc run) and 1 in SRR28462708 (Pow run), 0
  in the other 10. Real co-infections at the genome-wide shares would give ~7 such reads in total; 2 seen (Poisson p ≈ 0.03).
  So the 1-2% cross-signal is mostly not co-infection. LDH depth is uneven in some runs (ERR11644140: 9 pairs at ~90x mean,
  likely sWGA).
- **ERR13604675's "Poc" is odd.** It had 0 LDH hits of either ovale species despite 80% Poc genome-wide. Its Poc-assigned
  reads are 97.4% identical to PocGH01 on average (37% at ≥99.5%; a true Poc run gives 99.5% and 84%), and they pile up on
  PocGH01's unplaced `archived_contig_*` contigs and the mitochondrion (10 kb windows: median 1.9x, top windows 80-140x;
  LDH 0.2x). So most of this signal comes from a few regions, not the whole Poc genome. Next check: whether the Poc DB set
  leans on the archived contigs, and whether the cross-signal reads in the Pow runs land there too.
- **The archived contigs are PIR territory.** PocGH01 is 38% unplaced (638 `archived_contig_*`, 12.7 Mb), and 82% of their
  2,347 genes are PIR (1,929), most of the rest STP1, exported/PHIST and tryptophan-rich. 36% of the DB's Poc k-mers (core
  too, so shared with Poc221) come only from these contigs, though only 6.8% lie inside PIR/STP1 gene bodies (Pow 3.3%); the
  rest is the intergenic sequence around them. ERR13604675's top-coverage windows are all PIR, plus the mitochondrion.
- **CDS-only DB (v3, `db_v3_cds`) doesn't fix it.** DB v2's species and core sets intersected with the CDS k-mers of each
  species' annotated assemblies (Pf3D7; PvP01, PvPAM, PvW1; PmUG01; PocGH01, Poc221; Pow222, PowCR01; PkH; no gff for the other
  Pf assemblies or MalayanPk1), so uniqueness is still judged against whole genomes (`make_cds_db.py`). It keeps 27-47% of
  each set (Poc 594k, Pow 569k). Cross-ovale signal is unchanged (Pow runs: Poc 0.04-2.3%, v2 0.05-2.1%; Poc runs: Pow
  0.14-2.4%, v2 0.17-2.0%), and ERR13604675 is still 76% Poc. Everything else holds: all clinical co-infections detected,
  negatives ≤ 0.003%, Pk ≥ 99.9%. Species read shares shift between DBs (QP0097-C: Pf 47.6% → 62.6%, Pow 51.8% → 36.9%)
  because the per-species k-mer density changes, so read share is not an abundance estimate without normalising by it.
- **The cross-ovale reads come from unplaced multigene-family contigs, not co-infection.** Whole 1M-pair subsamples were
  mapped (bwa) to PocGH01, Poc221, PowCR01 and Pow222. A read was called cross-species if it fits a minor-species reference at
  ≥99% identity over ≥100 bp with an alignment score ≥10 above its best on the labelled species
  (`~/claude_scratch/speciesdb/ovale_ldh/cross_reads.{sh,py}`). In two Pow runs and two Poc runs these reads made up 0.06-0.95%
  of all reads, and **only 0-8 per run landed on the 14 placed chromosomes**. The rest were on unplaced contigs: PIR (and
  Vir/Cir in PowCR01), STP1 and the sequence around them, or only on the second reference (Poc221/Pow222, mostly unplaced
  `_Contig_` sequence). A real 1-2% co-infection would put most of its reads on the placed chromosomes. Each ovale reference
  is 25-38% unplaced (8.5-12.7 Mb); PmUG01 and PvP01 have 4-5 Mb, PkH 0.4 Mb and Pf3D7 none.
- **DB v4 (`db_v4_placed`): placed chromosomes minus multigene families fixes most of it.** DB v2's species and core sets
  intersected with k-mers from the 14 placed chromosomes of each annotated reference (`placed_regions.py`,
  `build_v4_placed.sh`, `make_subset_db.py` in `~/claude_scratch/speciesdb/real/`). Masked out: multigene-family genes ±1 kb
  (PIR/Vir/Cir, STP1, var/PfEMP1, rifin, stevor, Pfmc-2TM, SURFIN, SICAvar/KIR, fam-l/fam-m, tryptophan-rich, PHIST) and each
  chromosome end up to its first non-family gene. Poc221/Pow222 genes are labelled from their polypeptide `product=` and
  `orthologous_to` links to PocGH01 (~600 family genes each on placed chromosomes; PocGH01/PowCR01 have 34/74, their PIRs
  being unplaced). PvW1 is left out (its genes are all "unspecified product"), so Pv comes from PvP01 + PvPAM. Uniqueness is
  still judged against whole genomes. Keeps 55-90% of each set (Poc 1.21M, Pow 1.27M, Pf 1.83M, Pv 2.35M, Pm 2.54M, Pk 1.94M);
  the organelle k-mers drop out of the species sets (they stay as subsets).
- **DB v3∩v4 (`db_v34_placed_cds`)**: v4 intersected with the CDS k-mers; 34-58% of v4 (Poc 435k, Pow 428k).
- **Sweep, 52 subsamples, minor-ovale share in single-species SRA runs (v2 / v3 / v4 / v3∩v4, % of Plasmodium):**

  | run | v2 | v3 | v4 | v3∩v4 |
  |---|---|---|---|---|
  | pow ERR8666768 | 2.06 | 2.29 | 0.21 | 0.04 |
  | pow ERR17722951 | 1.81 | 1.57 | 0.22 | 0.10 |
  | pow ERR17722908 | 1.14 | 1.20 | 0.17 | 0.06 |
  | pow ERR12380539 | 0.95 | 0.87 | 0.07 | 0.03 |
  | poc ERR11644140 | 2.05 | 2.41 | 1.16 | 0.32 |
  | poc ERR17722869 | 1.25 | 0.90 | 0.22 | 0.05 |
  | poc ERR8664931 | 0.99 | 1.29 | 0.31 | 0.18 |
  | poc ERR1739852 | 0.17 | 0.14 | 0.01 | 0.01 |
  | poc SRR25642560 (7k reads) | 1.50 | 1.20 | 1.12 | 0.81 |
  | pow SRR25642587 (4k reads) | 2.14 | 1.88 | 1.00 | 1.17 |
  | poc SRR28462699 | 0.21 | 0.15 | 0.20 | 0.13 |
  | pow SRR28462708 | 0.05 | 0.04 | 0.05 | 0.03 |

  The SRR284627xx pair (same study, 1 LDH read each of the other species) doesn't move with any DB, so it looks like real
  carry-over between samples; SRR256425xx is also a same-study pair. Pk, Pv, Pf negatives and all clinical co-infections are
  unchanged by v4 and v3∩v4. ERR13604675 goes Poc 80% → 53% (v4) → 48% (v3∩v4) of only 39k / 12k reads.
- **Read loss in v4 is uneven, and that is the point.** Most samples lose 5-15% of assigned reads, but MDA (amplified)
  libraries lose much more: poc ERR11644140 723k → 111k (v3∩v4 19.5k), ERR8664931 606k → 173k; hybrid-selection
  SRR28462699 loses 1.5%. Amplification piles reads on unplaced/multigene sequence, which inflated v2 read counts. Adding the
  organelle k-mers back into the v4 species sets (`db_v4o_placed_organelle`, 9 samples) recovers none of the MDA loss but
  most of it for in-house PA0339-CW (503k → 769k) and QG0314-C (413k → 553k), i.e. high organelle copy number. It also brings
  back PA0339-CW's Poc 0.008% → 0.22% in a Pf+Pow sample: the ovale organelle "unique" k-mers are not species-reliable. Keep
  organelles out of the species sets and report them separately.
- **Mixture read shares still depend on the DB.** v2 ≈ v4 and v3 ≈ v3∩v4, but CDS-only DBs shift shares toward Pf by 5-13
  points (PV0327-C Pf 49.9 / 56.7 / 50.7 / 58.1; QP0097-C Pf 47.6 / 62.6 / 52.5 / 65.9). Abundance needs per-species
  normalisation (e.g. assignment rate of simulated reads from each reference against the DB).
- **Choice: v4 as the default DB.** Cross-ovale floor ≤ 0.3% for runs with ≥ 50k Plasmodium reads (ERR11644140, an MDA run, at
  1.2%), with 2-5× the reads of v3∩v4, which matters for low-parasite samples. v3∩v4 is cleaner (≤ 0.2%) and could serve as a
  confirmation pass for a minor-species call. A minor-species call still needs a threshold plus a breadth check (reads spread
  across the placed chromosomes) rather than share alone.
- **Simulated-read normalisation (2026-12-01, njh `~/claude_scratch/speciesdb/norm/`: `sim.sh`, `run_norm.sh`, `mix.py`,
  `norm.py`, `eval_mix.py`).** Nuclear-only reads (randomreads, host-benchmark settings, 100/150/250 bp) from Pf: 43 Claessens
  PacBio assemblies (human-screened pieces from the host benchmark, in neither allPf nor v4; 33 for the matrix, 10 kept for
  the mixtures); Pv PvW1 and Pk MalayanPk1 (not v4 sources); Pm PmUG01; Poc PocGH01 + Poc221; Pow PowCR01 + Pow222.
  `M[source][set]` = pairs assigned / pairs simulated (`out_<db>/matrix.tsv`). Correction: observed counts = Mᵀ n, NNLS for
  n ≥ 0; genome copies = n / nuclear size (Pf ~23 Mb, Pk 25, Pv 29, Pm/Poc/Pow 33-36).
  - Assignment rates, 150 bp: v4 Pf 0.89, Pk 0.91, Pm 0.85, Pv 0.82, Pow 0.67, Poc 0.63; v3∩v4 Pf 0.57, Pk 0.52, Pv 0.46,
    Pm 0.41, Poc/Pow 0.30 (longer reads +1-3 points). The Pf/ovale rate ratio (1.4 in v4, 1.9 in v3∩v4) is why CDS-only DBs
    inflate Pf shares. Per-assembly Pf rate (43 Claessens, v4): median 0.893, IQR 0.884-0.897; lowest WS10_C 0.71 (its
    mycoplasma contamination).
  - Simulated leakage between species is ≤ 1e-4 (Poc↔Pow), far below the 0.03-0.3% floor seen in real single-species
    runs, so the minor-species floor must come from real data. Real human reads: 1 of 1M pairs assigned (v4), 0 (v3∩v4).
  - 12 synthetic mixtures (300k parasite pairs, or 10-20k in 1M with real human reads; seed 11): corrected shares are within
    0.5 points of truth on both DBs (e.g. Pm 60 / Pf 40: v3∩v4 raw 52.4 / 47.6 → 60.4 / 39.6; Pf 95 / Poc 4 / Pm 1: v4 raw
    96.1 / 2.9 / 1.0 → 94.9 / 4.1 / 1.0; 1% Pow in 10k Poc pairs → 1.03%).
  - **On real mixtures the correction narrows the v4 / v3∩v4 gap but doesn't close it** (Pf share: PV0327-C raw 50.7 vs 58.1
    → corrected 48.5 vs 52.5; QP0097-C 52.5 vs 65.9 → 43.9 vs 47.8; PF0130-C 68.2 vs 79.1 → 58.6 vs 64.0; IGS-MWI-063sA 36.5 vs
    59.0 → 35.6 vs 50.9). Single-species runs show why: the real v3∩v4/v4 read ratio matches simulation for Pv (0.99-1.05×)
    and Pk (1.00-1.05×) but is 1.23-1.30× for Pf, i.e. real Pf coverage is depleted in AT-rich non-coding sequence relative to
    uniform simulation; Pm and some ovale runs go the other way (0.72-0.84×). Simulation corrects k-mer density, not real
    coverage bias.
  - **Real-read calibration (`map_count.sh`, `sum_map.py`, `calib.py`; `calib_{single,scale,mixtures}.tsv`).** All 52
    subsamples mapped with bwa mem to the combined T2T host1 genome (no MAPQ filter; a pair counts on read1's primary contig,
    or its mate's). Real rate = pairs assigned to the species ÷ pairs bwa put on any parasite nuclear contig, in the 30
    single-species runs. v4 real/sim: Pf 0.93-1.01 (4 runs), Pv 0.93-1.10 (5), Pk 0.92-0.97 (5), Pm 0.83 (2), and for ovale
    runs with clean libraries 0.82-1.11 (ERR1739852, SRR28462699, SRR28462708, ERR12380539, MDA ERR8666768). v3∩v4 real/sim:
    Pf 1.20-1.23, Pm 0.60-0.69, so CDS-only rates depend on coverage bias and v3∩v4 is not usable for abundance.
  - Runs where the rate is not measurable: ERR177228xx/229xx (random library) have 25-60% of their bwa "parasite" pairs on
    Pm, Pf and Pk contigs (poc ERR17722869: 253k Pm, 94k Pf, 19k Pk vs 136k Poc) yet ≤ 0.001% of their k-mer hits go to
    those species, so bwa's denominator is polluted by sequence that carries no species k-mers; the k-mer screen is the more
    robust of the two there. MDA ERR8664931 has 95% of parasite pairs on Poc but a rate of 0.35 (amplification piles reads
    on sequence v4 excludes); MDA libraries can't be normalised this way.
  - What the ERR177228xx/229xx off-species pairs are (`offsp.sh`, `gta_reads.py`, `motif_count.py`): (1) "Pf" is poly-G:
    up to 91k pairs on `PfCD01_09-265-528`, 263 bp of telomere repeat around ~200 C's. (2) "Pm" is a C-free (GT/AT)n tandem
    repeat whose mate is the complementary (CA/TA)n, piled at one or two loci (PmUG01_13 ~1,842 kb, PmUG01_06 ~709 kb,
    PmUG01_05 ~1,193 kb) with MAPQ 0 and gapped alignments; its 30-mers are in no Plasmodium reference. Read1-is-repeat
    pairs: ERR17722869 7.6%, 951 0.65%, 908 0.38%, other ovale runs 0.03-0.05%, in-house 0.01-0.04%. Looks like phi29
    ab initio synthesis (sWGA/MDA), though ENA lists the study (PRJEB123828) as RANDOM. A mapping-based species split would
    call it a Pm co-infection; the k-mer screen ignores it.
  - fastp first (`fastp_test.sh`, `fastp_cmp.py`; the WGS preprocess settings): removes the poly-G (bwa Pf 94k → 1.6k) but
    not the repeat (bwa Pm 253k → 243k; fastp's complexity score is high for dinucleotide repeats). v4 counts drop 1-2% and
    the rate per bwa own-species pair moves ≤ 0.01. GA II run ERR1739852 (97% of bases < Q20, yet it assigns at the simulated
    rate) keeps 514 of 1M pairs: `--cut_mean_quality 20` with a 2 bp window cuts almost every read below 50 bp.
  - Against bwa shares of the minor species in 23 real mixtures: v4 + simulated matrix is closest (mean |diff| 0.96 points,
    median 0.31, max 7.9 for IGS-MWI-063sA), then v4 + real-scaled matrix (1.44 / 0.31 / 8.3; the ovale scale is dragged
    down by the runs above), v4 raw (1.65 / 0.43 / 11.3); v3∩v4 is worse in every form (raw 5.56 / 2.00 / 31.3).
  - **Decision: correct v4 counts with the simulated matrix as is.** Clean real libraries assign within about ±10% of
    simulation for every species (Pm about -17%), and a median scale picks up library artifacts. Report MDA / amplified
    libraries' fractions as uncorrectable. bwa shares are a check, not truth (the human-on-parasite background and the
    unplaced-contig ambiguity above).
- Plasmodium share of all pairs ran from 0.7% to 98%. The two lowest (Pow SRR25642587 at 0.69%, Poc SRR25642560 at 1.29%,
  about 7k and 13k pairs) were still called cleanly.
- **Minor-species call rule (2026-12-02, njh `~/claude_scratch/speciesdb/breadth/`: `screen_hits.sh`, `breadth.py`,
  `kmer_pos.py`, `calls.py`; `breadth.tsv`, `calls.tsv`).** The standalone `speciesKmerDb` got `--kmerHitsOut`
  (counts unchanged). 100 screens: 52 real subsamples, the 12 synthetic mixtures, 36 spikes.
  - Spikes into clean real single-species runs (simulated pairs, fraction of the run's bwa parasite pairs): Pow→Poc
    SRR28462699, Poc→Pow SRR28462708, Pm→Pf QP0194-C, Pf→Pv ERR15861409, Pv→Pk ERR9751950 at 0.05-2%. Genome-wide spikes
    have breadth 0.88-1.00 and are `present` from 0.5% (Pf→Pv 0.5% lands at 0.48%, `trace`); smaller ones are `trace`.
    Single-locus spikes (3 kb or 20 kb of PowCR01_12, 3 kb of PmUG01_12, at 0.5% and 2%) have breadth 0.001-0.13 and are
    all `localized`.
  - Real ovale↔ovale cross-signal in single-species runs (0.17-1.1%: pow ERR8666768, ERR17722908/951, poc ERR11644140,
    ERR8664931, pm ERR13604675's Pow) has breadth 0.11-0.54. Placed on the genome (`kmer_pos.py`, 100 kb bins), 54-96%
    of its hits sit in five bins, mostly unplaced/archived contigs; real minor ovale (PE0401-C, QP0216-C) put ≤ 3.5% there.
    All are `localized`.
  - Genome-wide cross-signal in single-species runs stays ≤ 0.30% (QS0153-C Pf, pm ERR13604675 Pf, SRR28462699 Pow,
    SRR28462708 Pf): `trace`. Hence the 0.5% default.
  - Every in-house mixture is called (Pv+Pf, Po+Pf, Pm+Pf, 1.2-48%), and none of the Pf-only or Pv-only runs gets a minor
    call. PA0339-CW's Pow is genome-wide (320 of ~1,000 bins) with pile-ups at PowCR01_07 ~1.0 Mb and PowCR01_14 ~2.2 Mb,
    so breadth 0.36: `present, piled` at 4.5% genome-wide (12.5% corrected).
  - At low parasite depth a share is a handful of reads: SRR25642587 (39 Poc pairs, 1.0%) and SRR25642560 (81 Pow pairs)
    are `present, low_reads`, the same as the true 1% mixture m10 (69 pairs). Data can't separate these.
  - Borderline: QP0097-C (Pow+Pf) has Pm at 0.48%, breadth 1.0 (`trace`); its 2021 mash Pm score was 0.92 against ~0.80
    elsewhere, so it may be a real third species.
  - Library-relative breadth (normalising by the primary species' own hit clumping) did not help: at minor-species hit
    counts the primary's expectation is about 1.
  - One of ~100 prototype screens with `--kmerHitsOut` died with heap corruption (`corrupted double-linked list`,
    PA0339-CW); 16 reruns were identical and clean, and in the same hour a `gzip -t`-clean fastq gave a CRC error once.
  - Ported into elucidator `countingUniqKmersFromSetsBestSet` (2026-12-02, committed; installed on the Mac and njh). Checked on njh in the standalone harness
    (`~/claude_scratch/speciesdb/build_port`, `build_asan`; `breadth/verify_port.sh`): counts identical to the prototype
    on 8 samples, breadth within 0.0006 (a k-mer and its reverse complement in one pair now count once), and 24
    AddressSanitizer runs (8 samples × 3, with `--kmerHitsOut`) clean.

- **Production depth (2026-12-03, njh `~/claude_scratch/speciesdb/nf_val2m`).** `plasmodium_species_screen.nf` at the 2M-pair
  default on the full fastqs of the 52 real samples above (30 local, 22 held-out SRA), v4 DB from its installed location,
  against the 1M-pair untrimmed call analysis (`breadth/calls.tsv`; `compare_2m.py`):
  - The primary species is the same in all 52 samples, and so are all 26 `present` calls (same species; shares within
    0.5 points, except pm_ERR13604675's Pm, 38% → 42%).
  - Only 10 minor species with 25-244 reads changed among trace, localized and absent (e.g. PA0339-CW Poc localized →
    trace, pk_SRR2221468 Pv trace → localized). SRR25642560's Pow drops the `low_reads` flag (130 pairs at 2M, 81 at 1M).
- **Pair assigner margin (2026-12-03, njh `~/claude_scratch/speciesdb/assign_eval`: `eval_assign.sh`, `sweep_margin.py`).**
  `bwa mem -a` to the separation genome, then `BamAssignPairsBySpecies --writeDetails`, swept over `--minScoreMargin` 1-40.
  Sets: 100k simulated 150 bp pairs from each species' reference (Pf3D7, PvP01, PmUG01, PocGH01, PowCR01, PkH; all in the
  pan-genomes), split by where read 1 starts (core = inside the v4 keep regions; family_or_end; other = unplaced and
  organelle contigs), and 50k held-out pairs per species from the matrix simulation (Pf: 33 Claessens PacBio assemblies,
  Pv PvW1, Pk MalayanPk1).
  - Correct at margin 10: own 99.90-100%, held-out 99.76-99.998%. Wrong species: own ≤ 0.09%, held-out ≤ 0.12%, and the
    margin barely changes it (held-out Pf 0.080% at 1, 0.070% at 10, 0.062% at 40). Most wrong pairs are Poc ↔ Pow on
    unplaced contigs (own Poc 88 of 100k to Pow, Pow 71 to Poc; held-out 57 and 53 of 50k), and held-out Pf/Pv → Pk (36, 30).
  - Multigene-family and chromosome-end pairs: 0 wrong and 0 ambiguous at every margin up to 30 in every species, since their
    best hits all sit in their own species. The MAPQ problem doesn't arise.
  - Ambiguous pairs grow with the margin (held-out Poc 0.016% at 10, 0.158% at 40) and are nearly always tied with the true
    species, so giving them to the primary is right for the primary's own reads.
  - Default kept at 10 (two mismatches over the pair).
  - **Rerun with `-P -K` and the v2 separation genome** (`eval_assign_v2.sh`, outputs `out_P_v1`, `out_P_v2`;
    `compare_sweeps.py`).
    - At margin 10, wrong drops to own ≤ 0.005% and held-out ≤ 0.072% (Poc 0.118 → 0.072%, Pow 0.102 → 0.036%,
      Pf 0.070 → 0.026%, Pv 0.068 → 0.036%).
    - Ambiguous rises to ≤ 0.37% (held-out Poc/Pow), nearly all tied with the true species. Nuclear numbers are the same on
      v1 and v2.
    - Margin kept at 10. Above it, ambiguous Poc/Pow grows fast (1.2% at 20, 5.8% at 40) for little drop in wrong.
  - **PA0339-CW ovale mitochondrion** (Pf + Pow; 70,803 pairs whose primary hit was an ovale mito).
    - v1 without `-P`: 12,773 pairs went to Poc in the pipeline, and 6,630 when the same pairs were remapped alone.
    - v2 with `-P`: 41,825 Pow, 28,973 ambiguous, 2 Poc, 3 Pf, so 99.99% Pow with `--ambiguousTo pow`. The Poc and Pow
      mitochondria are 98.6-98.8% identical, so ~40% of ovale mito pairs are honestly ambiguous.
  - **Ovale apicoplast artifact.** Poc221_API's first inverted-repeat copy (24,012-28,815) is 99.9% identical to Pow222_API's
    (23,998-28,802).
    - Both are only 93-95% to their own second copy, to PocGH01 and to PowML03, and match nothing else in the collection.
      It is probably an assembly artifact shared by the two Higgins 2024 assemblies.
    - Reads on it are ambiguous between Poc and Pow, so it does no harm.
    - Poc221 also lacks ~460 bp of IR that PocGH01 has (PocGH01_API 24,892-25,355). Poc reads from there go to Pow: 3 of
      115 simulated PocGH01 organelle pairs.
- **Known-truth mixtures through the whole pipeline (2026-12-04, njh `~/claude_scratch/speciesdb/mix_sep`:
  `build_mixes.sh`, `run_mix_test.sh`, `score_mixes.py`, results in `score.txt`).**
  - Setup: 11 samples of 1M 150 bp pairs, no human, run natively (global elucidator + `run_biotools`). A rerun with the
    screen's seqtk subsampling on gave identical calls and separation. Pf from the 10 held-out Claessens mixture assemblies. Pv PvW1, Pm PmUG01, Poc Poc221 and Pow Pow222 were
    mutated 0.3% (organelles 0.1%) so the strain isn't the one in the separation genome. 2% of each species' pairs are
    mitochondrial and 0.5% apicoplast.
  - **Screen:** every minor species called `present` at its true share (Pow 10% → 0.09998, 1% → 0.00997; Poc 2% + Pow 1%
    in one sample both called). Pf-only and Pow-only controls called no other species present (Pow-only: Poc `localized`
    0.00017, not separated).
  - **Correct species, of each species' pairs:** Pv 99.9%, Pm 99.9%, Pow 99.6% (with Pf), Poc 99.4% (with Pf), Pf 97.8%.
    - Pf's 2.2% shortfall is almost all one held-out assembly's bacterial contigs: WS10_C (31.3 Mb) carries a 5.9 Mb
      Burkholderia-like contig and Bradyrhizobium/Methylorubrum ones. 15,556 of the 15,658 Pf pairs unmapped at
      separation (mix01) are from them, and the contaminant filter's ~2.6k Pf removals are the Bradyrhizobium and
      Methylorubrum ones. Real Pf unmapped is ~100 pairs per 880k.
    - Pf → Pk ~280 pairs per 900k (0.03%), spread over Pf chromosomes. Pk isn't called, so they are only dropped.
  - **Ovale pairs:** organelle ties go to the more abundant ovale, as designed. Pow 50/Poc 50: 17% of Poc mito and
    apicoplast pairs went to Pow (the called primary), and Poc nuclear 0.56%. Pow 90/Poc 10: Poc 98.6% correct; Pow
    output 99.9% pure, Poc output 99.3%. In the 3-species sample, 16% of Pow organelle pairs went to the more abundant Poc.
  - **Output purity** of every called species ≥ 99.0% (lowest: Pow in the 50/50 ovale mix, from the Poc organelle ties).
  - Before separation, fastp, host and contaminant filters lost 0.05-0.5% per species, mostly fastp `too_short` reads
    and the WS10_C bacteria above.

## Implementation order

1. ~~Rebuild allPm, allPoc, allPow and allPk with the human screen~~. Done 2026-11-29 and installed in
   `/tank/data/genomes/combinedGenomes/{allPm,allPoc,allPow,allPk}` (README in each `info/`; build area
   `/tank/data/plasmodium/wgs_species_pan_genomes/`). The old allPm/allPo/allPk are tarred beside them. The 2021
   multi-species `allPf_allPk_allPm_allPo_allPv` and `allPf_allPm_allPo_allPv` are still stale.
2. ~~Human cross-map masks for Pm, Poc, Pow and Pk~~ (done 2026-11-29, see C1). ~~Benchmark host-genome
   options (a) vs (b)~~ (done 2026-11-30, see C1: option (b) with the max mask chosen; T2T and GRCh38
   versions installed in `host_genomes/`, both bwa indexes verified).
3. ~~Long-k-mer encoding in elucidator~~ (done 2026-12-01). ~~Species DB builder~~ (elucidator `writeSortedKmers` +
   `buildSpeciesKmerDb`, first DB built 2026-12-01, see A1). ~~The Python DB steps as elucidator programs~~ (2026-12-02,
   `kmerSetExp_speciesScreen.cpp`: `speciesKeepRegions`, `subsetSpeciesKmerDb`, `writeSpeciesKmerTables`,
   `speciesAssignmentMatrix`, `speciesScreenCall`; outputs identical to the prototypes, see Validation). Still to do: wrap
   it in `build_plasmodium_species_db.nf` (md5s in the manifest); bbduk masking and `randomreads.sh` stay external.
   Methods write-up: Dropbox `.../Pf_Determine_Regions_Of_Interest/crossSpecies/2026_12_02/plasmodium_species_kmer_screen.qmd`.
4. ~~`plasmodium_species_screen.nf`~~ (2026-12-02: subsample → `FASTP_TRIM` → screen with breadth → one
   `speciesScreenCall`). v4 DB installed 2026-12-03 at njh
   `/tank/data/plasmodium/wgs_species_pan_genomes/species_kmer_db/v4_placed`.
5. ~~The species-uniqueness pair assigner~~ (elucidator `bamExp BamAssignPairsBySpecies`, 2026-12-03, margin evaluated, see
   Validation), ~~species table and separation genome~~ (Stage B), ~~`wgs_preprocess_plasmodium.nf`~~ (2026-12-03, see C2/C3).
   Still to do: simulated-mixture check of the whole pipeline (abundance after separation vs truth); a `species = pf`
   wrapper for `wgs_preprocess_one_species.nf`.
6. ~~Screen BAMs from the Pf-only pipelines for samples needing reprocessing~~ (`wgs_bam_species_screen.nf`, 2026-12-04,
   see Stage D).
