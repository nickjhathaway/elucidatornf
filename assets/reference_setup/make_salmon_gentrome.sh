#!/usr/bin/env bash
# Put together the salmon index's ingredients from the files the reference packages already ship.
#
#   make_salmon_gentrome.sh --host2 FASTA --host2-contigs FILE --pf-genome FASTA --human FASTA [options]
#
#   --host2 FASTA           host2_genome.fasta: the Pf3D7 cDNA followed by the GENCODE human transcripts
#   --host2-contigs FILE    host2_remove_contigs.txt: the names of the human half
#   --pf-genome FASTA       pf_genome.fasta[.gz]: the Pf3D7 genome, the Pf decoys
#   --human FASTA           a human GRCh38.p14 genome, the human decoys. Either GENCODE's GRCh38.p14.genome.fa.gz
#                           or the core reference package's host/GRCh38.p14.fasta with --iupac-to-n
#   --iupac-to-n            write N for every IUPAC ambiguity code in the human genome. NCBI's GRCh38.p14 uses
#                           them where GENCODE writes N; with this, 702 of its 706 decoy sequences are identical
#                           to GENCODE's (KI270825.1, KI270721.1, KI270734.1 and KI270752.1, 481 kb in all, differ)
#   --out-dir DIR           where gentrome_dual.fa.gz and decoys_dual.txt go (default salmon_build/ beside host2)
#   --threads N             gzip threads, if pigz is on the PATH (default 4)
#
# Writes gentrome_dual.fa.gz and decoys_dual.txt, which `salmon index -t ... -d ... -k 31` turns into the index.
#
# **The order matters.** salmon breaks ties between equally good transcripts by their order in the gentrome, so the
# human transcripts go first, which is the opposite of the order host2_genome.fasta holds them in: building it the
# other way round moved Pf counts on raw reads by 0.15-1.7% (arwen, 2 samples, December 2026). This script puts them
# in the right order; concatenating host2_genome.fasta as it stands does not.
set -euo pipefail

HOST2=
CONTIGS=
PF_GENOME=
HUMAN=
OUT_DIR=
IUPAC=0
THREADS=4

die() { echo "make_salmon_gentrome.sh: $*" >&2; exit 1; }

while [ $# -gt 0 ]; do
  case $1 in
    --host2) HOST2=$2; shift 2 ;;
    --host2-contigs) CONTIGS=$2; shift 2 ;;
    --pf-genome) PF_GENOME=$2; shift 2 ;;
    --human) HUMAN=$2; shift 2 ;;
    --out-dir) OUT_DIR=$2; shift 2 ;;
    --threads) THREADS=$2; shift 2 ;;
    --iupac-to-n) IUPAC=1; shift ;;
    -h|--help) sed -n '2,23s/^# \{0,1\}//p' "$0"; exit 0 ;;
    *) die "unknown argument: $1" ;;
  esac
done

[ -n "$HOST2" ] || die "--host2 is required (see --help)"
[ -n "$CONTIGS" ] || die "--host2-contigs is required"
[ -n "$PF_GENOME" ] || die "--pf-genome is required"
[ -n "$HUMAN" ] || die "--human is required"
for f in "$HOST2" "$CONTIGS" "$PF_GENOME" "$HUMAN"; do
  [ -f "$f" ] || die "no such file: $f"
done
[ -n "$OUT_DIR" ] || OUT_DIR="$(dirname "$HOST2")/salmon_build"
mkdir -p "$OUT_DIR"

GENTROME="$OUT_DIR/gentrome_dual.fa.gz"
DECOYS="$OUT_DIR/decoys_dual.txt"
TMP="$OUT_DIR/.gentrome.building.$$"
trap 'rm -rf "$TMP"' EXIT
mkdir -p "$TMP"

if command -v pigz > /dev/null; then
  ZIP=(pigz -p "$THREADS" -c)
else
  ZIP=(gzip -c)
fi

# host2 is one concatenation of two transcript sets; the contigs file names the human half, so each half comes
# out of it with its order and its headers intact
split_host2() {  # $1 = keep the named records (human) or the rest (Pf)
  awk -v want="$1" '
    NR == FNR { if ($1 != "") drop[$1] = 1; next }
    /^>/ { human = (substr($1, 2) in drop); keep = (want == "human") ? human : !human }
    keep' <(zcat -f "$CONTIGS") <(zcat -f "$HOST2")
}

echo "reading the human transcripts out of $(basename "$HOST2")"
split_host2 human > "$TMP/human_tx.fa"
echo "reading the Pf transcripts out of $(basename "$HOST2")"
split_host2 pf > "$TMP/pf_tx.fa"
for part in human_tx pf_tx; do
  grep -q '^>' "$TMP/$part.fa" || die "$part.fa has no sequences: do $HOST2 and $CONTIGS belong together?"
done

if [ "$IUPAC" = 1 ]; then
  echo "writing N for the IUPAC codes of $(basename "$HUMAN")"
  zcat -f "$HUMAN" | awk '/^>/ { print; next } { gsub(/[RYSWKMBDHVryswkmbdhv]/, "N"); print }' > "$TMP/human_genome.fa"
else
  zcat -f "$HUMAN" > "$TMP/human_genome.fa"
fi
zcat -f "$PF_GENOME" > "$TMP/pf_genome.fa"

# the decoys are every sequence of both genomes, by the name up to the first space
cat "$TMP/human_genome.fa" "$TMP/pf_genome.fa" | awk '/^>/ { print substr($1, 2) }' > "$TMP/decoys.txt"
[ -s "$TMP/decoys.txt" ] || die "neither genome has any sequences"
cat "$TMP/human_tx.fa" "$TMP/pf_tx.fa" | awk '/^>/ { print substr($1, 2) }' > "$TMP/tx_names.txt"
# salmon takes a decoy name that is also a transcript name as the transcript, and silently indexes a genome
# contig as something to quantify
if awk 'NR == FNR { d[$0] = 1; next } ($0 in d) { print; exit 1 }' "$TMP/decoys.txt" "$TMP/tx_names.txt"; then
  :
else
  die "a transcript and a decoy sequence have the same name"
fi

echo "writing the gentrome: human transcripts, Pf transcripts, human genome, Pf genome"
cat "$TMP/human_tx.fa" "$TMP/pf_tx.fa" "$TMP/human_genome.fa" "$TMP/pf_genome.fa" | "${ZIP[@]}" > "$TMP/gentrome.fa.gz"
mv "$TMP/decoys.txt" "$DECOYS"
mv "$TMP/gentrome.fa.gz" "$GENTROME"

printf 'done: %s\n  %s transcripts (%s human, %s Pf), %s decoys -> %s\n' \
  "$GENTROME" \
  "$(wc -l < "$TMP/tx_names.txt" | tr -d ' ')" \
  "$(grep -c '^>' "$TMP/human_tx.fa")" \
  "$(grep -c '^>' "$TMP/pf_tx.fa")" \
  "$(wc -l < "$DECOYS" | tr -d ' ')" \
  "$DECOYS"
echo "build the index with the salmon that will quantify:"
echo "  salmon index -t $GENTROME -d $DECOYS -i salmon_index_\$(salmon --version | awk '{print \$2}') -k 31 -p $THREADS"
