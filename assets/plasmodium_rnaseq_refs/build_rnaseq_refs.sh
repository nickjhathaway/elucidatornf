#!/usr/bin/env bash
set -euo pipefail
# Fill a reference tree's RNA-seq parts, under rnaseq_resources/.
#
#   build_rnaseq_refs.sh <reference tree root> [archive dir]
#
# Only what is RNA-seq's own is here. host1, the reagent contaminant filter, the HMMs, the k-mer tables and
# the Pf3D7 genome the joint quant uses as salmon decoys are all in the same tree already, put there by
# build_wgs_resources.sh and build_genome_refs.sh, and the manifest names them where they lie instead of this
# build making second copies -- which is what used to put 20 GB of byte-identical host1 and contaminant filter
# in two packages at once. So this builder needs those two to have run, and its own archive carries:
#   host2       the transcriptome filter (Pf3D7 + human GENCODE transcripts), not a genome, and RNA-seq's alone
#   salmon      the index, under the version of salmon that built it, and the gentrome it is built from
#   single cell the Seurat reference
#
# The RNA-seq-only inputs were built on arwen, under a path njh does not mount, so they come from the frozen
# snapshot like the curated genomes. Override SRC and SALMON_SRC to build from arwen's copies instead.

ROOT=${1:?usage: build_rnaseq_refs.sh <reference tree root> [archive dir]}
ARCHIVE_DIR=${2:-}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
REFS=${REFS:-/tank/data/plasmodium/plasmodium_refs_sources/v1}
SRC=${SRC:-$REFS/rnaseq_sources}
SALMON_SRC=${SALMON_SRC:-$REFS/rnaseq_sources/salmon}
SALMON_INDEX=${SALMON_INDEX:-$SALMON_SRC/salmon_index}
# host2 stays RNA-seq's own: it is a transcriptome filter (Pf3D7 + human GENCODE transcripts), not a genome.
HOST2=${HOST2:-$SRC/host2_genome.fasta}
HOST2_CONTIGS=${HOST2_CONTIGS:-$SRC/host2_remove_contigs.txt}

source "$REPO/assets/reference_setup/build_common.sh"

mkdir -p "$ROOT"
ROOT=$(cd "$ROOT" && pwd)
RNA_DIR=rnaseq_resources

for p in manifests/core.tsv manifests/host_filter.tsv; do
  [ -f "$ROOT/$p" ] || die "$ROOT has no $p: run build_genome_refs.sh and build_wgs_resources.sh first"
done

ARCHIVE=rnaseq
stage_init

add_bwa_genome "$HOST2" "$RNA_DIR"
add_mmi "$HOST2" "$RNA_DIR"
add "$HOST2_CONTIGS" "$RNA_DIR/$(basename "$HOST2_CONTIGS")"
param rnaseq_host2_filter_genome_fasta_fnp "$RNA_DIR/$(basename "$HOST2")"
param rnaseq_host2_filter_contigs_fnp      "$RNA_DIR/$(basename "$HOST2_CONTIGS")"

# what the salmon index is built from, about 1.1 GB against the 9.6 GB index. Shipping these rather than only
# the index is what lets a different salmon be used at all: salmon refuses another version's index.
add "$SALMON_SRC/gentrome_dual.fa.gz" "$RNA_DIR/salmon_build/gentrome_dual.fa.gz"
add "$SALMON_SRC/decoys_dual.txt" "$RNA_DIR/salmon_build/decoys_dual.txt"
param rnaseq_salmon_gentrome_fnp "$RNA_DIR/salmon_build/gentrome_dual.fa.gz"
param rnaseq_salmon_decoys_fnp   "$RNA_DIR/salmon_build/decoys_dual.txt"

# the salmon index itself, under the version that built it, with salmon_index pointing at it
[ -f "$SALMON_INDEX/info.json" ] || die "no info.json in $SALMON_INDEX"
SALMON_VERSION=$(tr ',{}' '\n\n\n' < "$SALMON_INDEX/info.json" \
  | sed -n 's/.*"salmon_version"[[:space:]]*:[[:space:]]*"\([^"]*\)".*/\1/p' | head -1)
[ -n "$SALMON_VERSION" ] || die "no salmon_version in $SALMON_INDEX/info.json"
log "the salmon index was built by salmon $SALMON_VERSION"
while IFS= read -r f; do add "$SALMON_INDEX/$f" "$RNA_DIR/salmon_index_$SALMON_VERSION/$f"; done \
  < <(cd "$SALMON_INDEX" && find . -type f -printf '%P\n' | sort)
# a symlink, so the manifest names salmon_index and the version it points at can change without a manifest edit
param rnaseq_salmon_index "$RNA_DIR/salmon_index"

add "$SRC/single_cell_seurat.rds" "$RNA_DIR/single_cell_seurat.rds"
param single_cell_seurat_r_object_fnp "$RNA_DIR/single_cell_seurat.rds"

# the Pf transcripts default to the host2 sequences not listed in its contigs file, so no transcriptome ships;
# naming the param here would claim a file this archive does not carry

mkdir -p "$STAGE/$RNA_DIR"
for f in README.md PROVENANCE.md genome_sources.tsv references.bib; do cp "$HERE/$f" "$STAGE/$RNA_DIR/$f"; done

recorded_by_source "$SRC/rnaseq_sources.md5"
stage_commit

ln -sfn "salmon_index_$SALMON_VERSION" "$ROOT/$RNA_DIR/salmon_index"
log "RNA-seq parts of $ROOT built"

if [ -n "$ARCHIVE_DIR" ]; then
  "$REPO/assets/reference_setup/make_archives.sh" -n "$(basename "$(dirname "$ROOT")")_$(basename "$ROOT")" \
    "$ROOT" "$ARCHIVE_DIR" rnaseq
fi
