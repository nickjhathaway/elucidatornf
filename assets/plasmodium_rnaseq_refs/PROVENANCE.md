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

`build_rnaseq_refs.sh` copies this directory's own files -- host2's transcriptome filter, the single-cell reference, the salmon index
and what it is built from -- from the frozen snapshot `plasmodium_refs_sources/v1/rnaseq_sources/`, and checks each against its
source's md5. The host and contaminant filters, k-mer tables, HMMs and Pf3D7 genome are the tree's shared copies, so the RNA-seq and
WGS workflows filter with the same files. How those were made is in `PROVENANCE.md` at the root and `wgs_resources/PROVENANCE.md`.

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
The index is not published. Ours was built by salmon 2.8.0 (19 October 2026; the first build used 1.10.3), 523,292 references, 722 decoys.

Building it takes about 11 minutes at 16 threads, peaks at 16.4 GB of memory, and the index is 9.6 GB (measured
2026-12-18: 11 min 17 s). `gentrome_dual.fa.gz` and `decoys_dual.txt` are in `salmon_build/`, so the index can be
rebuilt at any time with the salmon that will quantify; `reference_setup/build_reference_indexes.py` does that.

Rebuilding the **gentrome** itself needs one file that is not in this package, GENCODE's `GRCh38.p14.genome.fa.gz`:
its human transcripts are the human half of `host2_genome.fasta` (named in `host2_remove_contigs.txt`), its Pf
transcripts the other half, and its Pf decoys the sequences of `genomes/Pf3D7.fasta`. The `human` archive's NCBI
`host/GRCh38.p14.fasta` can stand in for the GENCODE genome once its IUPAC ambiguity codes are written as N, which
is what GENCODE does: checked 2026-12-18, 702 of the 706 human decoy sequences are then identical
(`KI270825.1`, `KI270721.1`, `KI270734.1`, `KI270752.1` differ, 481 kb in all), and two samples quantified against an
index built that way — raw and human-removed — gave the same Pf counts as our index.
`reference_setup/make_salmon_gentrome.sh` is that recipe, ordering included.

## Host filter genomes

```bash
# host2: transcripts. Pf first here, then human; host2_remove_contigs.txt is the human transcript names
zcat Pf3D7.cdna.all.fa.gz gencode.v49.transcripts.fa.gz > host2_genome.fasta
elucidator printNames --fasta gencode.v49.transcripts.fa.gz --trimAtWhiteSpace > host2_remove_contigs.txt
```

The first host filter, `host_filter_genomes/allPfPvPmPocPowPk_maxcrossmasked-T2T-CHM13v2.0.fasta`, and the contaminant filter are the
ones the WGS workflows use; `wgs_resources/PROVENANCE.md` has how they were made. The host filter replaced an RNA-seq-only build,
cross-masked against *Pf* alone and carrying the mycoplasmas: on 32 ex vivo samples of PRJNA679547 the change kept 0.007% more pairs
and moved 0.012% of the input out as *Pf*.

The Pf genome used for the decoys is the Ensembl `dna.toplevel` as downloaded; its 16 sequences are the same as in
`genomes/Pf3D7.fasta`.

*Checked:* `allPfPvPmPocPowPk_maxcrossmasked-T2T-CHM13v2.0.fasta`, `host2_genome.fasta`, `host2_remove_contigs.txt`, the decoy list
and the gentrome all rebuild byte-identical from these commands (December 2026).

## k-mer tables

`kmer_sets/rnaseq/`, in the `rnaseq_kmers` archive: 19-mers of Pf3D7 unique to each gene set, with the two mycoplasmas
added. `PROVENANCE.md` at the root has the commands. The filter table is the four rRNA gene sets, the sort table 58 gene sets.

A variant that also holds human rRNA and globin k-mers was tried, built by adding the T2T rRNA transcripts and the
GENCODE `HB[AB]` transcripts with `elucidator addToUniqKmersSet`. It isn't shipped. SILVA's "human" rRNA
entries looked unreliable, so the T2T rRNA was used instead where that variant was built.

## HMMs

The multigene-family models of `hmms/`, in the `multigene` archive; `PROVENANCE.md` at the root describes them.

## Single-cell reference

`single_cell_seurat.rds` is the NF54 single-cell reference the workflow estimates stage composition against, made from
the Malaria Cell Atlas 10x gametocyte time course (`pf-ch10x-set3`) by `processing_sctransform.R`: NF54 cells only,
`min.cells = 3`, `min.features = 200`, a `STAGE_CUSTOM` metadata column, `SCTransform` with 2,000 variable features,
PCA, neighbours over dimensions 1:20, clusters at resolution 0.5, and UMAP.

*Checked:* identical to the local copy the R script wrote.
