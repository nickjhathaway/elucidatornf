# How these files were made

The sequence in this package is other groups' work, repackaged; this records what it was built from and how.
`references.bib` has the publications to cite.

Downloads, October 2025 unless noted:

| source | files |
|---|---|
| GENCODE release 49 (`ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/`) | `gencode.v49.transcripts.fa.gz`, `GRCh38.p14.genome.fa.gz`, `gencode.v49.basic.annotation.gtf.gz` |
| Ensembl Protists release 62 (`ftp.ensemblgenomes.org/pub/protists/release-62/`) | Pf3D7 (`GCA000002765v3`) `cdna.all`, `dna.toplevel`, GTF, GFF3 |
| NCBI Datasets | T2T-CHM13v2.0 (`GCF_009914755.1`) genome, GFF3 and RNA |
| SILVA 138.1 (`arb-silva.de`) | SSU and LSU NR99 reference rRNA |
| Malaria Cell Atlas (`malariacellatlas.org/downloads/pf-ch10x-set3.zip`) | the 10x gametocyte time course |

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

Building it takes about 11 minutes at 16 threads, peaks at 16.4 GB of memory, and the index is 9.6 GB. Rebuilding
needs the two human files downloaded again (they are not in this package) with the Pf genome from `pf_genome.fasta.gz`
and the Pf transcripts from `host2_genome.fasta`, whose Pf half is the same Ensembl cDNA.

## Host filter genomes

```bash
# host2: transcripts. Pf first here, then human; host2_remove_contigs.txt is the human transcript names
zcat Pf3D7.cdna.all.fa.gz gencode.v49.transcripts.fa.gz > host2_genome.fasta
elucidator printNames --fasta gencode.v49.transcripts.fa.gz --trimAtWhiteSpace > host2_remove_contigs.txt
```

`host1_genome.fasta` is the *P. falciparum* host filter of the WGS work: the allPf pan-genome, the human T2T-CHM13v2.0
masked where simulated *Plasmodium* reads map, and *Mycoplasma orale* and *M. arginini*.
`host1_remove_contigs.txt` is its 24 human contigs plus the two mycoplasmas. How that genome was built — the pan-genome,
the low-complexity masking (`bbmask.sh window=80 entropy=0.70 ke=5`) and the cross-map masking (`randomreads.sh` at 50x,
`minimap2 -x sr` and `bwa mem`, mosdepth 1 kb bins at 10x, merged and padded) — is in the WGS resource package's
`PROVENANCE.md`.

`pf_genome.fasta.gz` is the Ensembl `dna.toplevel` as downloaded.

*Checked:* `host1_genome.fasta`, `host2_genome.fasta`, `host2_remove_contigs.txt`, `pf_genome.fasta.gz`, the decoy list
and the gentrome all rebuild byte-identical from these commands (December 2026).

## k-mer tables

The same two tables as the core reference package's `kmer_sets/rnaseq/`: 19-mers of Pf3D7 unique to each gene set, with
the two mycoplasmas added. The core package's `PROVENANCE.md` has the commands. The filter table is the four rRNA gene
sets, the sort table 58 gene sets.

A variant that also holds human rRNA and globin k-mers was tried, built by adding the T2T rRNA transcripts and the
GENCODE `HB[AB]` transcripts with `elucidator addToUniqKmersSet`. It is not in this package. SILVA's "human" rRNA
entries looked unreliable, so the T2T rRNA was used instead where that variant was built.

## HMMs

The multigene-family models, as described in the core reference package's `PROVENANCE.md`. The copies here are the
builds that were current when this directory was assembled: rifins February 2025, stevors **March 2022** (the core
package now ships the May 2024 build), surfins May 2022, var domains October 2024.

## Single-cell reference

`single_cell_seurat.rds` is the NF54 single-cell reference the workflow estimates stage composition against, made from
the Malaria Cell Atlas 10x gametocyte time course (`pf-ch10x-set3`) by `processing_sctransform.R`: NF54 cells only,
`min.cells = 3`, `min.features = 200`, a `STAGE_CUSTOM` metadata column, `SCTransform` with 2,000 variable features,
PCA, neighbours over dimensions 1:20, clusters at resolution 0.5, and UMAP.

*Checked:* identical to the local copy the R script wrote.
