#!/usr/bin/env bash
# Assemble the residual-host filter genome from sequence the reference packages already ship, so nothing new has
# to be downloaded for it.
#
#   make_host_residual_genome.sh --separation FASTA --separation-labels TSV --host FASTA [options]
#
#   --separation FASTA        separation_genome/<species>.fasta from the WGS resource package: the cleaned
#                             parasite pan-genome (telomere-masked, PkH archived contigs dropped)
#   --separation-labels TSV   its contig<TAB>species table; every contig named in it becomes `parasite`
#   --host FASTA              the UNMASKED host genome. For human samples that is the genome reference package's
#                             host/T2T-CHM13v2.0.fasta -- unmasked on purpose: the masked host filter genomes
#                             cannot be used here, since masking is exactly what lets these reads through
#   --extra-host FASTA        more host sequence to include, repeatable. For human this is the WGS package's
#                             host_filter_genomes/GRCh38only_gap_regions.fasta: T2T-CHM13v2.0 is not a superset of
#                             GRCh38, so without it the sequence GRCh38 has and T2T does not goes unfiltered here
#                             as well. Anything given here is labelled host, like --host itself
#   --out-dir DIR             where <species>_host-<host>.fasta and its labels go (default host_residual_filter/
#                             beside the separation genome's parent); the host genome is named in the file so the
#                             filter cannot be confused with one built against a different host
#   --threads N               bwa index is single-threaded; this only sets samtools faidx threads (default 4)
#   --no-index                write the fasta and labels but skip `bwa index` (about an hour for a human-sized
#                             genome); build_reference_indexes.py can do it later
#
# Every contig gets exactly one label, `parasite` or `host`, which BamAssignPairsBySpecies requires. The labels
# come from the combined genome's own .fai, so a contig that is in the genome but not in the separation table is
# labelled host rather than silently dropped.
#
# The host does not have to be human -- mosquito midgut WGS would use a mosquito genome here -- which is why the
# label is `host`. See docs/design/plasmodium_species_screen.md (C4).
set -euo pipefail

SEP= ; SEP_LABELS= ; HOST= ; OUT_DIR= ; THREADS=4 ; DO_INDEX=1 ; EXTRA_HOST=()
while [ $# -gt 0 ]; do
  case $1 in
    --separation) SEP=$2; shift 2 ;;
    --separation-labels) SEP_LABELS=$2; shift 2 ;;
    --host) HOST=$2; shift 2 ;;
    --extra-host) EXTRA_HOST+=("$2"); shift 2 ;;
    --out-dir) OUT_DIR=$2; shift 2 ;;
    --threads) THREADS=$2; shift 2 ;;
    --no-index) DO_INDEX=0; shift ;;
    -h|--help) sed -n '2,29p' "$0"; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 1 ;;
  esac
done
for v in SEP SEP_LABELS HOST; do
  [ -n "${!v}" ] || { echo "missing required argument for $v; see --help" >&2; exit 1; }
done
for f in "$SEP" "$SEP_LABELS" "$HOST" ${EXTRA_HOST+"${EXTRA_HOST[@]}"}; do
  [ -s "$f" ] || { echo "missing or empty: $f" >&2; exit 1; }
done
[ -n "$OUT_DIR" ] || OUT_DIR=$(cd "$(dirname "$SEP")/.." && pwd)/host_residual_filter
species=$(basename "$SEP"); species=${species%.fasta}
# the host genome goes in the name: the host is not always human, and the filter is only valid for the one it was
# built against. The package manifest names the same file, so the two have to agree.
host_stem=$(basename "$HOST"); host_stem=${host_stem%.fasta}; host_stem=${host_stem%.fa}
out=$OUT_DIR/${species}_host-${host_stem}.fasta
labels=$OUT_DIR/${species}_host-${host_stem}_contig_labels.tsv

log() { echo "[$(date '+%F %T')] $*"; }
mkdir -p "$OUT_DIR"
log "writing $out"
cat "$SEP" "$HOST" ${EXTRA_HOST+"${EXTRA_HOST[@]}"} > "$out.part"
mv "$out.part" "$out"
samtools faidx -@ "$THREADS" "$out"
log "labelling $(wc -l < "$out.fai") contigs"
awk -F'\t' 'BEGIN { OFS = "\t" }
  NR == FNR { parasite[$1] = 1; next }
  { print $1, ($1 in parasite ? "parasite" : "host") }' \
  "$SEP_LABELS" "$out.fai" > "$labels.part"
mv "$labels.part" "$labels"
awk -F'\t' '{ n[$2]++ } END { for (k in n) printf "  %-9s %7d contigs\n", k, n[k] }' "$labels"
if [ "$DO_INDEX" = 1 ]; then
  log "bwa index (about an hour for a human-sized genome)"
  bwa index "$out" 2> "$OUT_DIR/bwa_index.log"
fi
log "done: $out"
