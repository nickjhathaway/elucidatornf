# RNA-seq results

Written by elucidatornf `rnaseq_process_pf.nf` (version @PIPELINE_VERSION@) on @RUN_DATE@.
This directory holds @N_SAMPLES@ samples.

**Start with `summary/rnaseq_summary.tsv.gz`**, which has one row per sample covering read counts
through every step, QC, and Salmon mapping rates.

## Directories

| Directory | Contents |
| --- | --- |
| `summary/` | `rnaseq_summary.tsv.gz` for all samples; `<sample>_rnaseq_summary.tab.txt` per sample |
| `fastp_and_filter_info/` | fastp QC (`<sample>.fastp.json.gz`); read counts of the host and contaminant filters per pass (`_totalReadCounts`) and per contig (`_filteredByChrom`) |
| `human_removed_fastqs/` | reads left after host removal: `<sample>_kept_R1/_R2.fastq.gz` |
| `initial_quants/` | Salmon on the trimmed reads, **before** host removal; `all_quants.tsv.gz` combines all samples |
| `filtered_quants/` | Salmon on the host-removed reads; `all_quants.tsv.gz`; stage proportions from MuSiC (`pf_music_decomp_cell_proportions.tsv`) and InstaPrism (`pf_instaprism_fine_cell_proportions.tsv`, which also gives each fine stage's `coarse_stage`, and `pf_instaprism_course_cell_proportions.tsv`) |
| `kmer_extraction/` | k-mer read counts combined over all samples: `kmer_filter_*` (removing mycoplasma and Pf rRNA) and `kmer_sort_*` (sorting reads by gene) |
| `kmer_extraction/counts/` | the same count tables, per sample |
| `kmer_extraction/sorted_fastqs/<sample>/` | reads sorted by gene: `<gene>_R1/_R2.fastq.gz` pairs and `<gene>.fastq.gz` unpaired reads |
| `pathweaver_assemblies/<sample>/` | PathWeaver assemblies of the sorted reads (sets: @PATHWEAVER_SETS@): `<gene>_output_aboveCutOff.fasta`, empty when nothing assembled |
| `joint_quants/` | Salmon on the host-removed reads against the Pf transcripts plus each sample's PathWeaver contigs (Pf genome as decoys), when the joint quant is on: `<sample>_joint_quant.sf.gz` and five tables per sample, combined over all samples as `all_<table>.tsv` (see below) |
| `pipeline_info/` | Nextflow execution report, timeline and trace for each run |

## Reading the summary

- Counts are in **reads**, so each mate counts once. The Salmon columns count fragments (read pairs).
- `input_reads` = `fastp_removed_reads` + `host_reads` + `contam_filtered_reads` + `non_host_reads`.
- `host_reads` are the reads the two host filters removed: everything mapping to the listed host contigs.
- `contam_filtered_reads` are the reads the reagent contaminant and mycoplasma filter removed after that, `NA` when it was off.
- `pf_reads` are the non-host reads the k-mer filter assigns to Pf (sets: @PF_SETS@).
- `sorted_gene_reads` and the per-gene columns (@GENE_SETS@) come from the k-mer sort. `kmer_extraction/kmer_sort_extractionCounts.tsv.gz` has every gene.

## Adding samples later

Rerunning into this directory skips every sample whose outputs are already here, and rebuilds the
combined tables, the deconvolution and the summary over all samples. After changing a reference or
a setting, use a new `--outdir` or pass `--rnaseq_skip_existing false`, so old and new results aren't mixed.

## References used in the latest run

| Input | Path |
| --- | --- |
| Reference directory (`--rnaseq_ref_files_dir`) | `@REF_FILES_DIR@` |
| Host 1 genome / contigs removed | `@HOST1_GENOME@` / `@HOST1_CONTIGS@` |
| Host 2 genome / contigs removed | `@HOST2_GENOME@` / `@HOST2_CONTIGS@` |
| Salmon index | `@SALMON_INDEX@` |
| k-mer filter table | `@KMER_FILTER_TABLE@` |
| k-mer sort table | `@KMER_SORT_TABLE@` |
| Non-unique k-mer tables used | @NON_UNIQUE_KMER_TABLES@ |
| Single-cell object | `@SINGLE_CELL@` |
| Joint quant: Pf genome (decoys) / Pf transcripts | @JOINT_PF_GENOME@ / @JOINT_PF_TRANSCRIPTS@ |
| Joint quant: gene sets / domain HMMs | @JOINT_GENE_SETS@ / @JOINT_HMMS@ |

## Reading the joint quant

The joint quant counts reads the way `filtered_quants/` does (Salmon fragments, same flags), so its 3D7 genes match the filtered quant and its contig counts are in the same units. Contigs are named `<set>__<contig>`.

- `set_counts`: per set, the reads sorted to it by k-mers (`kmer_sort_reads`, counted in reads, not fragments), its 3D7 genes in the filtered quant and in the joint quant, its contigs, and their total. `joint_total_reads` = `joint_3d7_reads` + `joint_contig_reads`.
- `pathweaver_group_counts`: per PathWeaver group (one assembly graph component, `<set>:<group>`), the main counting unit. Salmon splits reads between near-identical contigs unevenly, so single contigs are less stable than their group. `domains` lists the domain models hit by the group's contigs, with how many contigs hit each; `genes_3d7` lists the 3D7 genes its contigs were labelled with. By default (`--rnaseq_joint_quant_ats_bucket`), contigs mostly covered by ATS domain hits are counted in one `<set>:ATS` group instead, since the conserved ATS joins otherwise unrelated vars into one group. With `--rnaseq_joint_quant_ats_regroup`, the other contigs are also regrouped as the components of the assembly graph without the ATS contigs (`<set>:r<N>`): fewer groups mix vars, but a var is split over more groups.
- `domain_counts`: per domain model, the contigs that hit it, their reads split over each contig's domain hits by length (`num_reads`, `tpm`; reads outside any domain are not counted), and the whole reads of those contigs (`contig_num_reads`). Does not depend on the grouping.
- `contig_counts`: per contig, its PathWeaver group, the group it is counted in (`count_group`; the PathWeaver group unless it went to the ATS group), length, counts, domain hits (`model:start-end`, non-overlapping best hits of nhmmscan at score 50), the share of it covered by ATS hits (`ats_fraction`) and its best 3D7 gene match. `gene_3d7` is set when the contig matches one 3D7 gene at 99.5% identity over 90% of its length, and is `ambiguous` when several genes match equally well.
- `vsa_gene_counts`: per 3D7 gene of the sets, its reads in the filtered and joint quants plus the reads of the contigs labelled with it. For 3D7-like parasites this gives per-gene counts; for others most contigs stay unlabelled and are counted in their group.
