#!/usr/bin/env bash
set -euo pipefail
# Fill a reference tree's WGS parts: the host and reagent-contaminant filters, which the RNA-seq workflows
# share, and the WGS-only resources under wgs_resources/.
#
#   build_wgs_resources.sh <reference tree root> [archive dir]
#
# The root is one tree that several archives populate -- see assets/reference_setup/build_common.sh.
# This builder writes three of them:
#   host_filter           host_filter_genomes/ and contam_filter/, shared with the RNA-seq workflows
#   host_residual_filter  host_residual_filter/: used by the WGS workflows only, so it is not bundled with
#                         host_filter, which the RNA-seq workflows also download
#   wgs                   wgs_resources/: the separation genome, the species k-mer screen database, the Pf
#                         VQSR resources, and the bwa indexes of the six final references, which go beside
#                         the genomes themselves in the core archive's genomes/ rather than as a second copy
#
# Every copy is checked against the md5 recorded for its source. The source locations below are njh's;
# override them with the environment variables.

ROOT=${1:?usage: build_wgs_resources.sh <reference tree root> [archive dir]}
ARCHIVE_DIR=${2:-}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
# The filter genomes, the six final references and the separation genome are taken from a frozen snapshot of
# the bytes v1 ships, not re-derived: their curation ran across several passes whose inputs have since moved
# on, so re-deriving gives a different, defensible set rather than v1. See PROVENANCE.md.
REFS=${REFS:-/tank/data/plasmodium/plasmodium_refs_sources/v1}
KMER_DB=${KMER_DB:-/tank/data/plasmodium/wgs_species_pan_genomes/species_kmer_db/v5_contam}
PF_VQSR=${PF_VQSR:-/tank/data/genomes/plasmodium/genomes/pf/vqsr_resources}
SPECIES_LIST=${SPECIES_LIST:-pf:Pf3D7 pv:PvP01 pm:PmUG01 poc:Poc221 pow:Pow222 pk:PkH}
# make_host_residual_genome.sh names its output after the host genome given to it, so the manifest has to
# name the host a download is expected to use. A different host means rebuilding with RESIDUAL_HOST set.
RESIDUAL_HOST=${RESIDUAL_HOST:-T2T-CHM13v2.0}

source "$REPO/assets/reference_setup/build_common.sh"

mkdir -p "$ROOT"
ROOT=$(cd "$ROOT" && pwd)
SPECIES=allPfPvPmPocPowPk
HOST_DIR=host_filter_genomes       # the pan-genomes combined with a masked host genome, not plain host genomes
RESIDUAL_DIR=host_residual_filter


############################# the shared host and contaminant filters #############################
ARCHIVE=host_filter
stage_init

# Only host1 (T2T-CHM13v2.0). The GRCh38.p14 second pass was dropped on 2026-12-28: screened on 2026-12-22,
# it buys about 1 pair per million once the residual-host pass is on and costs 7 held-out P. falciparum pairs,
# a full minimap2 + bwa pass and 19.5 GB. Its files are kept outside the tree, in
# plasmodium_refs/archive/host2_grch38/, with a README. The GRCh38 sequence T2T genuinely lacks is still here,
# as the GRCh38only_* fragments appended to host1 below.
for ref in T2T-CHM13v2.0; do
  g=$REFS/host_genomes/${SPECIES}_maxcrossmasked-$ref
  add_bwa_genome "$g.fasta" "$HOST_DIR"
  add_mmi "$g.fasta" "$HOST_DIR"
  add "${g}_contig_labels.tsv" "$HOST_DIR/$(basename "${g}")_contig_labels.tsv"
  add "$REFS/host_genomes/${ref}_host_chroms.txt" "$HOST_DIR/${ref}_host_chroms.txt"
done
# the adapter mask and host1's own mask; the GRCh38 mask went with host2
for bed in "$REFS"/host_genomes/masks/*.bed; do
  case $(basename "$bed") in *GRCh38.p14*) continue ;; esac
  add "$bed" "$HOST_DIR/masks/$(basename "$bed")"
done

# The GRCh38-only gap set: the sequence present in GRCh38 and absent from T2T-CHM13v2.0, already appended to
# host1 above. It ships on its own as well so the appended pieces can be inspected, and because
# make_host_residual_genome.sh needs them to build the residual filter after download.
for f in GRCh38only_gap_regions.fasta GRCh38only_gap_regions.names.txt; do add "$REFS/gap/$f" "$HOST_DIR/$f"; done

c=$REFS/contam_filter/${SPECIES}_reagent_contaminants_mycoplasma
add_bwa_genome "$c.fasta" contam_filter
add_mmi "$c.fasta" contam_filter
add "$c.dict" "contam_filter/$(basename "$c").dict"
add "${c}_contig_labels.tsv" "contam_filter/$(basename "$c")_contig_labels.tsv"
add "$REFS/contam_filter/contam_myco_chroms.txt" contam_filter/contam_myco_chroms.txt

h1=$HOST_DIR/${SPECIES}_maxcrossmasked-T2T-CHM13v2.0.fasta
cf=contam_filter/$(basename "$c").fasta
param wgs_host1_filter_genome_fasta_fnp "$h1"
param wgs_host1_filter_contigs_fnp      "$HOST_DIR/T2T-CHM13v2.0_host_chroms.txt"
param wgs_contam_filter_genome_fasta_fnp "$cf"
param wgs_contam_filter_contigs_fnp      contam_filter/contam_myco_chroms.txt
# the RNA-seq workflows take the same two filters; one tree, so they are named, not copied
param rnaseq_host1_filter_genome_fasta_fnp  "$h1"
param rnaseq_host1_filter_contigs_fnp       "$HOST_DIR/T2T-CHM13v2.0_host_chroms.txt"
param rnaseq_contam_filter_genome_fasta_fnp "$cf"
param rnaseq_contam_filter_contigs_fnp      contam_filter/contam_myco_chroms.txt
cp "$HERE/make_host_residual_genome.sh" "$STAGE/"
recorded_by_source "$REFS"/host_genomes/*.md5 "$REFS"/gap/*.md5 "$REFS"/contam_filter/*.md5
stage_commit


############################# the residual-host filter #############################
# Its own archive, not part of host_filter: the RNA-seq workflows share host_filter but do not use this
# pass, so they would otherwise carry 3.4 GB they never read. It is shipped rather than built on arrival
# because make_host_residual_genome.sh needs the UNMASKED host genome, which lives in the `human` archive --
# so building it would cost a download of 2.1 GB to save 0.9, for every WGS user, since the pass is on by
# default. Its bwa index is not shipped: build_reference_indexes.py makes it, like host1's.
ARCHIVE=host_residual_filter
stage_init

rh=$REFS/$RESIDUAL_DIR/${SPECIES}_host-${RESIDUAL_HOST}
rh_name=$(basename "$rh")
add_bwa_genome "$rh.fasta" "$RESIDUAL_DIR"
add "${rh}_contig_labels.tsv" "$RESIDUAL_DIR/${rh_name}_contig_labels.tsv"
param wgs_host_residual_filter_genome_fasta_fnp  "$RESIDUAL_DIR/${rh_name}.fasta"
param wgs_host_residual_filter_contig_labels_fnp "$RESIDUAL_DIR/${rh_name}_contig_labels.tsv"

recorded_by_source "$REFS"/"$RESIDUAL_DIR"/*.md5
stage_commit


############################# the WGS-only resources #############################
ARCHIVE=wgs
stage_init
WGS_DIR=wgs_resources

# its .md5 holds the build paths, which mean nothing elsewhere; checksums/wgs.md5 covers these files
for f in "$REFS"/separation_genome/*; do
  case $f in *.md5) ;; *) add "$f" "$WGS_DIR/separation_genome/$(basename "$f")" ;; esac
done
for f in "$KMER_DB"/*; do
  case $(basename "$f") in md5sum.txt|manifest.json) ;; *) add "$f" "$WGS_DIR/species_kmer_db/$(basename "$f")" ;; esac
done

# The six final references are the core archive's genomes/, byte for byte, so only their bwa indexes are
# here; they land beside the genomes rather than as a second copy of 173 MB of FASTA.
printf 'species\tfinal_genome_fasta\n' > "$STAGE/.final_refs"
mkdir -p "$STAGE/$WGS_DIR"
for entry in $SPECIES_LIST; do
  sp=${entry%%:*}; genome=${entry#*:}
  for e in .fai .amb .ann .bwt .pac .sa; do add "$REFS/final_genomes/$genome.fasta$e" "genomes/$genome.fasta$e"; done
  printf '%s\t../genomes/%s.fasta\n' "$sp" "$genome" >> "$STAGE/.final_refs"
done
mv "$STAGE/.final_refs" "$STAGE/$WGS_DIR/final_refs.tsv"
param plasmodium_species_table "$WGS_DIR/final_refs.tsv"
param species_screen_db_dir    "$WGS_DIR/species_kmer_db"
param species_separation_genome_fasta_fnp  "$WGS_DIR/separation_genome/$SPECIES.fasta"
param species_separation_contig_labels_fnp "$WGS_DIR/separation_genome/${SPECIES}_contig_labels.tsv"

# Known Pf variants for wgs_pf_variant_calling_workflow's --vqsr_resource_dir.
(cd "$PF_VQSR" && sha256sum --quiet -c pf_vqsr_cache.sha256)
add "$PF_VQSR/pf_vqsr_cache.sha256" "$WGS_DIR/pf_vqsr_resources/pf_vqsr_cache.sha256"
while read -r _ f; do add "$PF_VQSR/$f" "$WGS_DIR/pf_vqsr_resources/$f"; done < "$PF_VQSR/pf_vqsr_cache.sha256"

# the build paths in the database's manifest mean nothing elsewhere
mkdir -p "$STAGE/$WGS_DIR/species_kmer_db"
sed -E 's#(": ?")/[^"]*/#\1#' "$KMER_DB/manifest.json" > "$STAGE/$WGS_DIR/species_kmer_db/manifest.json"
for f in README.md PROVENANCE.md genome_sources.tsv references.bib; do cp "$HERE/$f" "$STAGE/$WGS_DIR/$f"; done

recorded_by_source "$REFS"/final_genomes/*.md5 "$REFS"/separation_genome/*.md5 "$KMER_DB/md5sum.txt"
stage_commit

log "WGS parts of $ROOT built"

if [ -n "$ARCHIVE_DIR" ]; then
  "$REPO/assets/reference_setup/make_archives.sh" -n "$(basename "$(dirname "$ROOT")")_$(basename "$ROOT")" \
    "$ROOT" "$ARCHIVE_DIR" host_filter host_residual_filter wgs
fi
