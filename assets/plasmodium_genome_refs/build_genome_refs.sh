#!/usr/bin/env bash
set -euo pipefail
# Fill a reference tree's core parts: the parasite genomes and annotations, the HMMs, the k-mer sets and the
# per-species tables, plus the unmasked host genomes as their own archive.
#
#   build_genome_refs.sh <reference tree root> [archive dir]
#
# The root is one tree that several archives populate -- see assets/reference_setup/build_common.sh.
# This builder writes four of them:
#   core          genomes/, info/ and the tables, with the README, provenance and setup script: 620 MB, and
#                 all that the primer design, amplicon and MIP clustering, nanopore and PathWeaver work
#                 needs. Every other archive sits on top of it
#   multigene     hmms/ and kmer_sets/multigene/: 100 MB, read by the multigene k-mer extraction workflow
#                 and the var/rifin/stevor work alone
#   rnaseq_kmers  kmer_sets/rnaseq/: 240 MB, read by the RNA-seq workflows alone
#   human         host/: the unmasked GRCh38.p14 and T2T-CHM13v2.0 with their annotations, 9 GB and needed
#                 only by the read QC, the residual host filter and the salmon gentrome
#
# core was all four until 2026-12-28. Splitting it means someone who only clusters amplicons downloads
# 620 MB instead of 960, and the k-mer sets -- which nothing but one workflow each reads -- are optional.
#
# The curated genomes -- host-contaminated contigs dropped and short host inserts masked
# (host_contamination.py), adapter sequence masked, organelles re-oriented onto the Pf3D7 origin, which
# rewrites the GFF too -- come from a frozen snapshot rather than being re-derived: that curation ran across
# several passes whose inputs have since moved on, so re-running it gives a different, defensible set rather
# than what v1 ships. The genomes not named below come straight from $PLASMODIUM, where they are unchanged.
# Every copy is checked against its source's md5. The source locations are njh's; override with the variables.

ROOT=${1:?usage: build_genome_refs.sh <reference tree root> [archive dir]}
ARCHIVE_DIR=${2:-}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
PLASMODIUM=${PLASMODIUM:-/tank/data/plasmodium/genomes/plasmodiumRefGenomesPlusOtherPf}
REFS=${REFS:-/tank/data/plasmodium/plasmodium_refs_sources/v1}
CURATED=${CURATED:-$REFS/curated_genomes}
CURATED_GENOMES=${CURATED_GENOMES:-PvP01 PvPAM PvW1 PmUG01 Poc221 Pow222 PkH}
HUMAN=${HUMAN:-/tank/data/genomes/human}
BEDS=${BEDS:-/tank/data/plasmodium/falciparum/beds}
KMER_TABLES=${KMER_TABLES:-$BEDS/kmerSets/2024_11_03}
# the output directory of elucidator findUniqKmersFromGenomeSubRegionsMultiple --dout
MULTIGENE_KMER_SET=${MULTIGENE_KMER_SET:-/tank/data/plasmodium/plasmodium_genome_refs/sources/multigene_kmer_set}

source "$REPO/assets/reference_setup/build_common.sh"

mkdir -p "$ROOT"
ROOT=$(cd "$ROOT" && pwd)

human_source() { # human genome, fasta or gff
  case $1.$2 in
    GRCh38.p14.fasta) echo "$HUMAN/GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.fna" ;;
    GRCh38.p14.gff) echo "$HUMAN/GRCh38.p14/info/gff/GRCh38.p14.gff" ;;
    T2T-CHM13v2.0.fasta) echo "$HUMAN/T2T-CHM13v2.0/genomes/T2T-CHM13v2.fasta" ;;
    T2T-CHM13v2.0.gff) echo "$HUMAN/T2T-CHM13v2.0/info/gff/GCF_009914755.1_T2T-CHM13v2.0_genomic.gff" ;;
    *) echo "no source for $1 $2" >&2; return 1 ;;
  esac
}


############################# the parasite genomes and annotations #############################
# The smallest useful download, and the one every workflow needs: the genomes, their GFFs, the Pf
# drug-resistance positions and the root's own README, provenance and setup script. Amplicon and MIP
# clustering, nanopore demultiplexing and PathWeaver need nothing else, so the HMMs and the k-mer sets --
# which only the multigene extraction and the RNA-seq workflows read, and which are a third of what core
# used to be -- are archives of their own below.
ARCHIVE=core
stage_init

while IFS=$'\t' read -r genome species _ _ fasta gff _; do
  [ "$species" = human ] && continue            # the human archive below
  case " $CURATED_GENOMES " in
    *" $genome "*) add "$CURATED/genomes/$genome.fasta" "$fasta"
                   add "$CURATED/gff/$genome.gff" "$gff" ;;
    *)             add "$PLASMODIUM/genomes/$genome.fasta" "$fasta"
                   add "$PLASMODIUM/info/gff/$genome.gff" "$gff" ;;
  esac
done < <(tail -n +2 "$HERE/genomes.tsv")

# prefixed on the way in: these are Pf-only, and this tree carries every species
for f in drug_resistant_aaPositions.tsv drug_resistant_aaPositions.bed drug_resistant_aaPositions_locs.tsv; do
  add "$PLASMODIUM/info/$f" "info/pf_$f"
done
add "$REPO/assets/rnaseq_pf3d7_vsa_gene_sets.tsv" info/pf_vsa_gene_sets.tsv

# host_contamination.py and reorient_organelles.py with its origins.tsv are the record of how the curated
# genomes were made, which a download cannot reconstruct from the genomes themselves
for f in README.md genomes.tsv genome_sources.tsv references.bib PROVENANCE.md \
         host_contamination.py reorient_organelles.py origins.tsv; do add "$HERE/$f" "$f"; done
# the one setup script, at the root where a download will look for it
add "$REPO/assets/reference_setup/setup_reference_tree.sh" setup_reference_tree.sh
while IFS= read -r f; do add "$REPO/assets/reference_setup/$f" "reference_setup/$f"; done \
  < <(cd "$REPO/assets/reference_setup" && find . -maxdepth 1 -type f ! -name '.*' -printf '%P\n' | sort)

param plasmodium_genomes_table         genomes.tsv
param pf_drug_resistant_positions_fnp  info/pf_drug_resistant_aaPositions.tsv
param rnaseq_joint_quant_gene_sets_fnp info/pf_vsa_gene_sets.tsv
# the RNA-seq joint quant's salmon decoys are the Pf3D7 genome; it reads the name up to the first space, so
# this tree's own copy serves and no second one ships
param rnaseq_pf_genome_fnp             genomes/Pf3D7.fasta

stage_commit


############################# the multigene HMMs and k-mer sets #############################
# What the multigene k-mer extraction workflow and the var/rifin/stevor work read, and nothing else does.
ARCHIVE=multigene
stage_init

for f in kmerSets.tsv.gz nonUniqueKmers_kmerSets.tsv.gz setInfo.tsv; do add "$MULTIGENE_KMER_SET/$f" "kmer_sets/multigene/$f"; done
for f in "$MULTIGENE_KMER_SET"/beds/*.bed "$MULTIGENE_KMER_SET"/refs/*.fasta; do add "$f" "kmer_sets/multigene/${f#"$MULTIGENE_KMER_SET"/}"; done
# the source paths in the region list mean nothing elsewhere, so it is rewritten here and staged from the
# rewrite, which is what its md5 is then compared against
awk -F'\t' -v OFS='\t' 'NR > 1 {sub(/.*\//, "", $3)} 1' "$MULTIGENE_KMER_SET/regions.tsv" > "$STAGE/.regions.tsv"
add "$STAGE/.regions.tsv" kmer_sets/multigene/regions.tsv

add "$BEDS/rifins/pfrifin_pexel_semiconserved_hypervariable_nuc_hmm.txt" hmms/hmm_rifins.txt
add "$BEDS/stevors/optimized/2024_03_06/hmm_pfstevors_final.txt" hmms/hmm_stevors.txt
add "$BEDS/surfins/hmm_pfsurfins.txt" hmms/hmm_surfins.txt
add "$BEDS/vars/allVarSuperHmmsVar2csaSubHmms.txt.gz" hmms/hmm_vars.txt.gz
add_gz "$BEDS/vars/allVarSubHmmsVar2csaSubHmms.txt" hmms/hmm_vars_subdomains.txt.gz
add_gz "$BEDS/vars/allVarSuperHmmsVar2csaSubHmmsIntron1From13Hmms.txt" hmms/hmm_vars_intron1.txt.gz
add_gz "$BEDS/vars/allVarSuperTranslatedHmmsVar2csaSubTranslatedHmms.txt" hmms/hmm_vars_protein.txt.gz
add_gz "$BEDS/vars/allVarSubTranslatedHmmsVar2csaSubTranslatedHmms.txt" hmms/hmm_vars_subdomains_protein.txt.gz

param multigene_kmer_sets_dir kmer_sets/multigene
for h in vars vars_intron1 vars_protein vars_subdomains vars_subdomains_protein; do param "hmm_$h" "hmms/hmm_$h.txt.gz"; done
for h in rifins stevors surfins; do param "hmm_$h" "hmms/hmm_$h.txt"; done

stage_commit


############################# the RNA-seq k-mer tables #############################
# Separate from both multigene above and rnaseq_resources/ below: these overlap the multigene sets in which
# genes they cover, but a k-mer's uniqueness is defined against its own collection, so the two cannot be
# merged -- and at 240 MB they are most of what core used to weigh. Only the RNA-seq workflows read them.
ARCHIVE=rnaseq_kmers
stage_init
for pre in "" nonUniqueKmers_; do
  add "$KMER_TABLES/${pre}pfrRNA_restOfGenomeAndMycoplasma.tsv.gz" "kmer_sets/rnaseq/${pre}kmer_filter_table.tsv.gz"
  add "$KMER_TABLES/${pre}multicopyGenesFullGenesOfInterestplusrRNAAndRestGenomeAndMycoplasma.tsv.gz" "kmer_sets/rnaseq/${pre}kmer_sort_table.tsv.gz"
done
param rnaseq_kmer_filter_table_fnp kmer_sets/rnaseq/kmer_filter_table.tsv.gz
param rnaseq_kmer_sort_table_fnp   kmer_sets/rnaseq/kmer_sort_table.tsv.gz
stage_commit


############################# the unmasked host genomes #############################
ARCHIVE=human
stage_init
while IFS=$'\t' read -r genome species _ _ fasta gff _; do
  [ "$species" = human ] || continue
  add "$(human_source "$genome" fasta)" "$fasta"
  add "$(human_source "$genome" gff)" "$gff"
done < <(tail -n +2 "$HERE/genomes.tsv")
param host_unmasked_grch38_fasta_fnp host/GRCh38.p14.fasta
param host_unmasked_t2t_fasta_fnp    host/T2T-CHM13v2.0.fasta
stage_commit

log "core parts of $ROOT built: $(du -sh --apparent-size "$ROOT" | cut -f1)"

if [ -n "$ARCHIVE_DIR" ]; then
  "$REPO/assets/reference_setup/make_archives.sh" -n "$(basename "$(dirname "$ROOT")")_$(basename "$ROOT")" \
    "$ROOT" "$ARCHIVE_DIR" core multigene rnaseq_kmers human
fi
