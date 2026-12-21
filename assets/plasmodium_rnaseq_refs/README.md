# Plasmodium RNA-seq reference files

The reference files that elucidatornf's *P. falciparum* RNA-seq workflow (`rnaseq_process_pf.nf`) needs, in one
directory, for `--rnaseq_ref_files_dir`. About 23 GB.

```bash
nextflow run elucidatornf/rnaseq_process_pf.nf \
      --input_fastq_dir fastq/ \
      --rnaseq_ref_files_dir /path/to/this/directory \
      --outdir rnaseq_out
```

Each file can also be given on its own with its own flag, which then wins over the directory, so one of them can be
swapped without rebuilding anything (`lib/RnaseqRefFiles.groovy` has the flag for each). Every input is checked before
the workflow starts.

## Contents

| path | param it fills | what |
|---|---|---|
| `host1_genome.fasta` (+ bwa `.amb .ann .bwt .pac .sa`, `.mmi`) | `--rnaseq_host1_filter_genome_fasta_fnp` | first host filter: the *P. falciparum* pan-genome, *Pf*-cross-masked T2T-CHM13v2.0 and the two mycoplasmas |
| `host1_remove_contigs.txt` | `--rnaseq_host1_filter_contigs_fnp` | the 26 human and mycoplasma contigs whose reads are removed |
| `host2_genome.fasta` (+ bwa indexes, `.mmi`) | `--rnaseq_host2_filter_genome_fasta_fnp` | second host filter, at the transcript level: Pf3D7 cDNA + GENCODE v49 human transcripts |
| `host2_remove_contigs.txt` | `--rnaseq_host2_filter_contigs_fnp` | the 533,740 human transcript names to remove |
| `salmon_index/` | `--rnaseq_salmon_index` | salmon index of human + Pf transcripts with both genomes as decoys |
| `pf_genome.fasta.gz` | `--rnaseq_pf_genome_fnp` | Pf3D7 genome, the decoys for rebuilding a joint-quant salmon index |
| `kmer_filter_table.tsv.gz`, `nonUniqueKmers_...` | `--rnaseq_kmer_filter_table_fnp` | rRNA, mycoplasma and rest-of-genome k-mers, for dropping rRNA reads |
| `kmer_sort_table.tsv.gz`, `nonUniqueKmers_...` | `--rnaseq_kmer_sort_table_fnp` | 58 gene sets, mycoplasma and rest of genome, for sorting reads by gene family |
| `hmm_rifins.txt`, `hmm_stevors.txt`, `hmm_surfins.txt`, `hmm_vars.txt.gz` | `--rnaseq_joint_quant_hmms` | the multigene-family models the joint quantification uses |
| `single_cell_seurat.rds` | `--single_cell_seurat_r_object_fnp` | the NF54 single-cell reference the stage composition is estimated against |

A `nonUniqueKmers_<table>` file is read together with its table, so the two have to stay in the same directory.

`PROVENANCE.md` records how each of these was made, and `references.bib` the publications to cite. The human and
*Plasmodium* genomes, the transcript sets, the Malaria Cell Atlas data and SILVA are other groups' work: please cite
them.

## Overlap with the core reference package

Four of these files are also in the core *Plasmodium* genome reference package, which is the place to get them:

- the two k-mer tables and their `nonUniqueKmers_` files are the same files as its `kmer_sets/rnaseq/`;
- the HMMs here are older copies. The core package's `hmms/hmm_stevors.txt` is the May 2024 build rather than the
  March 2022 one, and it also holds var sub-domain, protein and intron models that are not here.

## Credit

The genomes, annotations and data this is built from are other groups' work. Please cite them: GENCODE
(`mudge2025_gencode`) and GRCh38.p14 (`schneider2017_grch38`) for the human transcripts and genome, T2T-CHM13v2.0
(`nurk2022_t2t_chm13`, `rhie2023_t2t_y`) for the masked host genome, Ensembl Genomes (`yates2022_ensembl_genomes`) and
Pf3D7 (`gardner2002_pf3d7`) for the *P. falciparum* transcripts and genome, Otto et al. (`otto2018_pf_longread`) for
the assemblies in the pan-genome, and the Malaria Cell Atlas (`howick2019_malaria_cell_atlas`,
`dogga2024_pf_sexual_atlas`) for the single-cell reference. If you use the var HMMs, also cite Rask et al.
(`rask2010_var_domains`). `references.bib` has the entries.

## salmon version

The index was built with **salmon 2.8.0** (19 October 2026), k=31, 523,292 references of which 722 are decoys. salmon
refuses an index built by a different major version, so the salmon that quantifies has to match. To rebuild it, see
`PROVENANCE.md`: the human transcripts must come first in the gentrome, or Pf counts shift slightly.
