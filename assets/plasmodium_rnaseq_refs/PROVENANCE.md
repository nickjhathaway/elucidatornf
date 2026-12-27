# How these files were made

The sequence in this package is other groups' work, repackaged; this records what it was built from and how.
`references.bib` has the publications to cite, and `genome_sources.tsv` the accession and the changes for each.

`build_rnaseq_refs.sh` assembles the directory from those sources and checks every copy against its source's md5.
The commands below are what made the sources themselves, which is the part that cannot be repeated from the package.

Downloads, October 2025 unless noted:

| source | files |
|---|---|
| GENCODE release 49 (`ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/`) | `gencode.v49.transcripts.fa.gz`, `GRCh38.p14.genome.fa.gz`, `gencode.v49.basic.annotation.gtf.gz` |
| Ensembl Protists release 62 (`ftp.ensemblgenomes.org/pub/protists/release-62/`) | Pf3D7 (`GCA000002765v3`) `cdna.all`, `dna.toplevel`, GTF, GFF3 |
| NCBI Datasets | T2T-CHM13v2.0 (`GCF_009914755.1`) genome, GFF3 and RNA |
| SILVA 138.1 (`arb-silva.de`) | SSU and LSU NR99 reference rRNA |
| Malaria Cell Atlas (`malariacellatlas.org/downloads/pf-ch10x-set3.zip`) | the 10x gametocyte time course |

## Rebuilding, and where these files come from

`build_rnaseq_refs.sh` copies every file and checks it against its source's md5. host1 and the contaminant filter
come from the same frozen snapshot the WGS package is built from (`plasmodium_refs_sources/v1/`), so the two
packages ship one identical human filter rather than two that can drift; they used to be read out of the built WGS
package, which made this build depend on that one having been run and on its directory layout. The k-mer tables
and HMMs come from the core package, not this tree's older copies.

This package's own inputs -- host2's transcriptome filter, the Pf genome, the single-cell reference and the salmon
index -- are frozen in that snapshot under `rnaseq_sources/`. They were built on arwen, under
`/data/general/nhathaway/projects/rna_seq_var_2025_10_21`, which njh does not mount, so until they were frozen this
package could only be rebuilt on arwen. Set `SRC` and `SALMON_SRC` to build from arwen's copies instead.

## salmon index

```bash
# decoys: every contig of both genomes
zcat GRCh38.p14.genome.fa.gz Pf3D7.dna.toplevel.fa.gz | grep "^>" | cut -d " " -f1 | sed 's/^>//' > decoys_dual.txt

# gentrome: human transcripts, Pf transcripts, then both genomes
zcat gencode.v49.transcripts.fa.gz Pf3D7.cdna.all.fa.gz \
     GRCh38.p14.genome.fa.gz Pf3D7.dna.toplevel.fa.gz | gzip -c > gentrome_dual.fa.gz

salmon index -t gentrome_dual.fa.gz -d decoys_dual.txt -i salmon_dual_hs38_pf3d7_sa -k 31
```

**The order matters.** salmon resolves ties between equally good transcripts by their order in the gentrome, so the
human transcripts have to come first: building with the Pf transcripts first moved Pf counts on raw reads by 0.15-1.7%.
The shipped index is salmon 2.8.0 (19 October 2026; the first build used 1.10.3), 523,292 references, 722 decoys.

Building it takes about 11 minutes at 16 threads, peaks at 16.4 GB of memory, and the index is 9.6 GB (arwen,
2026-12-18: 11 min 17 s). `gentrome_dual.fa.gz` and `decoys_dual.txt` are in `salmon_build/`, so the index can be
rebuilt here at any time with the salmon that will quantify; `elucidatornf/assets/reference_setup` does that.

Rebuilding the **gentrome** itself needs one file that is not in this package, GENCODE's `GRCh38.p14.genome.fa.gz`:
its human transcripts are the human half of `host2_genome.fasta` (named in `host2_remove_contigs.txt`), its Pf
transcripts the other half, and its Pf decoys `pf_genome.fasta.gz`. The core reference package's NCBI
`host/GRCh38.p14.fasta` can stand in for the GENCODE genome once its IUPAC ambiguity codes are written as N, which
is what GENCODE does: checked on arwen 2026-12-18, 702 of the 706 human decoy sequences are then identical
(`KI270825.1`, `KI270721.1`, `KI270734.1`, `KI270752.1` differ, 481 kb in all), and two samples quantified against an
index built that way — raw and human-removed — gave the same Pf counts as the shipped index.
`elucidatornf/assets/reference_setup/make_salmon_gentrome.sh` is that recipe, ordering included.

## Host filter genomes

```bash
# host2: transcripts. Pf first here, then human; host2_remove_contigs.txt is the human transcript names
zcat Pf3D7.cdna.all.fa.gz gencode.v49.transcripts.fa.gz > host2_genome.fasta
elucidator printNames --fasta gencode.v49.transcripts.fa.gz --trimAtWhiteSpace > host2_remove_contigs.txt
```

`allPfPvPmPocPowPk_maxcrossmasked-T2T-CHM13v2.0.fasta` is the same host filter the WGS resource package ships: the
six-species pan-genome plus the human T2T-CHM13v2.0 cross-masked against all of them, with the mycoplasmas moved out
to the contaminant filter, and with the GRCh38-only gap set appended (4,163 pieces, 14.2 Mb, prefixed
`GRCh38only_`; see the WGS package's `PROVENANCE.md` §2, since the two packages ship a byte-identical host1).
`T2T-CHM13v2.0_host_chroms.txt` is its 4,188 host contigs — the 25 human chromosomes and the gap pieces. It replaced an RNA-seq-only,
*Pf*-cross-masked build carrying the mycoplasmas; measured on the 32 PRJNA679547 ex vivo samples the swap keeps
0.007% more pairs overall and moves 0.012% of input out as *Pf*, so it is neutral, and the two packages no longer
carry two different human filters. How that genome was built — the pan-genome, the low-complexity masking
(`bbmask.sh window=80 entropy=0.70 ke=5`) and the cross-map masking (`randomreads.sh` at 50x, `minimap2 -x sr`
and `bwa mem`, mosdepth 1 kb bins at 10x, merged and padded) — is in the WGS resource package's `PROVENANCE.md`,
which also covers the contaminant filter. The copy of that filter here was two mycoplasma records behind; it was
brought back in step 2026-12-24, when the staphylococcal set was added, so both packages now ship the same 26,739
records and the same 81-contig removal list.

`pf_genome.fasta.gz` is the Ensembl `dna.toplevel` as downloaded.

*Checked:* `allPfPvPmPocPowPk_maxcrossmasked-T2T-CHM13v2.0.fasta`, `host2_genome.fasta`, `host2_remove_contigs.txt`, `pf_genome.fasta.gz`, the decoy list
and the gentrome all rebuild byte-identical from these commands (December 2026).

## k-mer tables

`build_rnaseq_refs.sh` copies these from the core reference package's `kmer_sets/rnaseq/`, so the two hold the same
bytes: 19-mers of Pf3D7 unique to each gene set, with the two mycoplasmas added. The core package's `PROVENANCE.md`
has the commands. The filter table is the four rRNA gene sets, the sort table 58 gene sets.

A variant that also holds human rRNA and globin k-mers was tried, built by adding the T2T rRNA transcripts and the
GENCODE `HB[AB]` transcripts with `elucidator addToUniqKmersSet`. It is not in this package. SILVA's "human" rRNA
entries looked unreliable, so the T2T rRNA was used instead where that variant was built.

## HMMs

The multigene-family models, as described in the core reference package's `PROVENANCE.md`. `build_rnaseq_refs.sh`
copies them from that package, so the two hold the same builds. A directory assembled before 2026-12-21 has the
builds that were current when it was made instead: rifins February 2025, stevors **March 2022** (the core package
ships the May 2024 build), surfins May 2022, var domains October 2024.

## Single-cell reference

`single_cell_seurat.rds` is the NF54 single-cell reference the workflow estimates stage composition against, made from
the Malaria Cell Atlas 10x gametocyte time course (`pf-ch10x-set3`) by `processing_sctransform.R`: NF54 cells only,
`min.cells = 3`, `min.features = 200`, a `STAGE_CUSTOM` metadata column, `SCTransform` with 2,000 variable features,
PCA, neighbours over dimensions 1:20, clusters at resolution 0.5, and UMAP.

*Checked:* identical to the local copy the R script wrote.
