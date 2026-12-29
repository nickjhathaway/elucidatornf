# Plasmodium RNA-seq reference files

The reference files that elucidatornf's *P. falciparum* RNA-seq workflow (`rnaseq_process_pf.nf`) needs. This is `rnaseq_resources/` of
`plasmodium_refs_v1/`, and also describes the files the workflow takes from the rest of it. The workflow needs the `core`, `multigene`,
`rnaseq`, `rnaseq_kmers` and `host_filter` archives; the `README.md` at the root lists them all and has the setup instructions. Without
`multigene` it still runs, but the assembled multigene contigs get no HMM domains. Paths below are relative to that root.

```bash
nextflow run elucidatornf/rnaseq_process_pf.nf \
      --input_fastq_dir fastq/ \
      --rnaseq_ref_files_dir /path/to/plasmodium_refs_v1 \
      --outdir rnaseq_out
```

Each file can also be given on its own with its own flag, which then wins over the directory, so one of them can be
swapped without rebuilding anything (`lib/RnaseqRefFiles.groovy` has the flag for each). Every input is checked before
the workflow starts.

## Contents

| path | param it fills | what |
|---|---|---|
| `host_filter_genomes/allPfPvPmPocPowPk_maxcrossmasked-T2T-CHM13v2.0.fasta` | `--rnaseq_host1_filter_genome_fasta_fnp` | first host filter, the same genome the WGS workflows use: the six-species pan-genome and the cross-masked human T2T-CHM13v2.0 |
| `host_filter_genomes/T2T-CHM13v2.0_host_chroms.txt` | `--rnaseq_host1_filter_contigs_fnp` | the 4,188 human contigs whose reads are removed |
| `contam_filter/allPfPvPmPocPowPk_reagent_contaminants_mycoplasma.fasta` | `--rnaseq_contam_filter_genome_fasta_fnp` | the reagent-contaminant and mycoplasma filter, shared with the WGS workflows; on by default |
| `contam_filter/contam_myco_chroms.txt` | `--rnaseq_contam_filter_contigs_fnp` | the contaminant and mycoplasma contigs whose reads are removed |
| `rnaseq_resources/host2_genome.fasta` | `--rnaseq_host2_filter_genome_fasta_fnp` | second host filter, at the transcript level: Pf3D7 cDNA + GENCODE v49 human transcripts |
| `rnaseq_resources/host2_remove_contigs.txt` | `--rnaseq_host2_filter_contigs_fnp` | the 533,740 human transcript names to remove |
| `rnaseq_resources/salmon_index/` | `--rnaseq_salmon_index` | salmon index of human + Pf transcripts with both genomes as decoys, built after downloading; a symlink to the current `salmon_index_<version>` |
| `rnaseq_resources/salmon_build/gentrome_dual.fa.gz`, `decoys_dual.txt` | `--rnaseq_salmon_gentrome_fnp`, `--rnaseq_salmon_decoys_fnp` | what that index is built from, 1.1 GB. See *salmon version*, below |
| `genomes/Pf3D7.fasta` | `--rnaseq_pf_genome_fnp` | Pf3D7 genome, the decoys of the joint quantification's salmon index |
| `info/pf_vsa_gene_sets.tsv` | `--rnaseq_joint_quant_gene_sets_fnp` | the 3D7 genes of each multigene family |
| `kmer_sets/rnaseq/kmer_filter_table.tsv.gz` | `--rnaseq_kmer_filter_table_fnp` | rRNA, mycoplasma and rest-of-genome k-mers, for dropping rRNA reads |
| `kmer_sets/rnaseq/kmer_sort_table.tsv.gz` | `--rnaseq_kmer_sort_table_fnp` | 58 gene sets, mycoplasma and rest of genome, for sorting reads by gene family |
| `hmms/hmm_rifins.txt`, `hmm_stevors.txt`, `hmm_surfins.txt`, `hmm_vars.txt.gz` | `--rnaseq_joint_quant_hmms` | the multigene-family models the joint quantification uses |
| `rnaseq_resources/single_cell_seurat.rds` | `--single_cell_seurat_r_object_fnp` | the NF54 single-cell reference the stage composition is estimated against |
| `rnaseq_resources/genome_sources.tsv` | - | where every genome, transcript set and data set came from: accession, what it is used in, what was changed |

A `nonUniqueKmers_<table>` file is read together with its table, so the two have to stay in the same directory.

`PROVENANCE.md` records how each of these was made, and `references.bib` the publications to cite. The human and
*Plasmodium* genomes, the transcript sets, the Malaria Cell Atlas data and SILVA are other groups' work: please cite
them.

## Credit

The genomes, annotations and data this is built from are other groups' work. Please cite them: GENCODE
(`mudge2025_gencode`) and GRCh38.p14 (`schneider2017_grch38`) for the human transcripts and genome, T2T-CHM13v2.0
(`nurk2022_t2t_chm13`, `rhie2023_t2t_y`) for the masked host genome, Ensembl Genomes (`yates2022_ensembl_genomes`) and
Pf3D7 (`gardner2002_pf3d7`) for the *P. falciparum* transcripts and genome, Otto et al. (`otto2018_pf_longread`) for
the assemblies in the pan-genome, and the Malaria Cell Atlas (`howick2019_malaria_cell_atlas`,
`dogga2024_pf_sexual_atlas`) for the single-cell reference. If you use the var HMMs, also cite Rask et al.
(`rask2010_var_domains`). `references.bib` has the entries.

## salmon version

**salmon refuses an index built by any other version of salmon** — not just another major version. 2.11.0 rejects an
index built by 2.8.0, because the index format went from v2 to v3, and 1.x and 2.x cannot read each other's at all.
A shipped index would therefore pin the package to one salmon.

So this package ships `salmon_build/` — the gentrome and the decoy list, 1.1 GB — and the setup builds the index from
them with whatever salmon is going to do the quantifying, which takes **about 11 minutes at 16 threads** (16.4 GB of
memory, 9.6 GB of index, measured on arwen in December 2026). The index goes to `salmon_index_<version>` with
`salmon_index` pointing at it, so several can sit side by side and a salmon change costs a rebuild rather than a
failed run:

```bash
python3 reference_setup/build_reference_indexes.py --only plasmodium_refs/salmon_index .
```

Run it from the root, in the workflow's container, where salmon is pinned.

**The workflow does this for itself too.** `rnaseq_process_pf.nf` asks the salmon in its container whether it can read
the index it was given and, when it cannot, builds one from `salmon_build/` and publishes it here as
`salmon_index_<version>` before quantifying anything, so an image with a different salmon costs 11 minutes instead of a
failed run. `--rnaseq_salmon_index_rebuild false` turns that off and goes back to failing before the run starts.

With salmon 2.8.0 and k=31 the index has 523,292 references of which 722 are decoys.
`PROVENANCE.md` records how the gentrome was made and, if it ever has to be rebuilt, what to watch: the human
transcripts must come first in it, or Pf counts shift slightly.
