#!/usr/bin/env bash
# Package the reference files of the Plasmodium species workflows into one directory, for --plasmodium_resource_dir.
#
#   build_resource_dir.sh <out dir> [archive dir]
#
# The files are copied and the copies checked against the sources' recorded md5s (or the source files' own).
# The source locations below are njh's; override them with the environment variables.
# With an archive dir it also writes three zips to share, which unpack into the same plasmodium_wgs_resources_<out dir name>/:
#   plasmodium_wgs_resources_<name>.zip                     everything but the bwa and minimap2 indexes
#   plasmodium_wgs_resources_<name>_human_bwa_indexes.zip   the bwa indexes of the two human genomes, over an hour each to build
#   plasmodium_wgs_resources_<name>_human_minimap2_indexes.zip   their minimap2 indexes, quick to build but needing 22 GB of memory
# setup_resource_dir.sh builds whichever indexes a download doesn't have.
set -euo pipefail

OUT=${1:?usage: build_resource_dir.sh <out dir> [archive dir]}
ARCHIVE_DIR=${2:-}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
SRC=${SRC:-/tank/data/plasmodium/wgs_species_pan_genomes}
KMER_DB=${KMER_DB:-$SRC/species_kmer_db/v4_placed}
FINAL_REFS_TABLE=${FINAL_REFS_TABLE:-$SRC/plasmodium_species_final_refs.tsv}
JOBS=${JOBS:-6}

log() { echo "[$(date '+%F %T')] $*"; }
[ ! -e "$OUT" ] || { echo "$OUT already exists, not overwriting it" >&2; exit 1; }
TMP=$OUT.building
[ ! -e "$TMP" ] || { echo "$TMP is left from an earlier run, remove it first" >&2; exit 1; }
mkdir -p "$TMP"
TMP=$(cd "$TMP" && pwd)

copies=$TMP/.copies   # source<TAB>path in the package
: > "$copies"
add() { [ -s "$1" ] || { echo "missing or empty: $1" >&2; exit 1; }; printf '%s\t%s\n' "$1" "$2" >> "$copies"; }
add_bwa_genome() { local e; for e in "" .fai .amb .ann .bwt .pac .sa; do add "$1$e" "$2/$(basename "$1")$e"; done; }
add_mmi() { local m=${1%.fasta}.mmi; add "$m" "$2/$(basename "$m")"; }

SPECIES=allPfPvPmPocPowPk
# Where the host filter genomes go in the package. They are the species pan-genomes combined with a masked human
# genome and the mycoplasmas, not plain host genomes, and the genome reference package's host/ holds those, so the
# name says filter. The build tree they are copied from is still $SRC/host_genomes.
HOST_DIR=host_filter_genomes
HOST_RESIDUAL_DIR=host_residual_filter
manifest=$TMP/manifest.tsv
param() { printf '%s\t%s\n' "$1" "$2" >> "$manifest"; }
printf 'param\tpath\n' > "$manifest"

n=0
for ref in T2T-CHM13v2.0 GRCh38.p14; do
  n=$((n + 1))
  g=${SPECIES}_maxcrossmasked-${ref}_mycoplasma
  add_bwa_genome "$SRC/host_genomes/$g.fasta" "$HOST_DIR"
  add_mmi "$SRC/host_genomes/$g.fasta" "$HOST_DIR"
  add "$SRC/host_genomes/${g}_contig_labels.tsv" "$HOST_DIR/${g}_contig_labels.tsv"
  add "$SRC/host_genomes/${ref}_human_myco_chroms.txt" "$HOST_DIR/${ref}_human_myco_chroms.txt"
  param "wgs_host${n}_filter_genome_fasta_fnp" "$HOST_DIR/$g.fasta"
  param "wgs_host${n}_filter_contigs_fnp" "$HOST_DIR/${ref}_human_myco_chroms.txt"
done
for bed in "$SRC"/host_genomes/masks/*.bed; do add "$bed" "$HOST_DIR/masks/$(basename "$bed")"; done

g=${SPECIES}_reagent_contaminants_mycoplasma
add_bwa_genome "$SRC/contam_filter/$g.fasta" contam_filter
add_mmi "$SRC/contam_filter/$g.fasta" contam_filter
add "$SRC/contam_filter/${g}_contig_labels.tsv" "contam_filter/${g}_contig_labels.tsv"
add "$SRC/contam_filter/contam_myco_chroms.txt" contam_filter/contam_myco_chroms.txt
param wgs_contam_filter_genome_fasta_fnp "contam_filter/$g.fasta"
param wgs_contam_filter_contigs_fnp contam_filter/contam_myco_chroms.txt

# the separation genome is derived, not copied: clean_separation_genome.py drops the PkH archived contigs and
# masks telomere heptamer, so it is built into the package below rather than added to the copy list
param species_separation_genome_fasta_fnp "separation_genome/$SPECIES.fasta"
param species_separation_contig_labels_fnp "separation_genome/${SPECIES}_contig_labels.tsv"

# The residual-host filter genome is neither copied nor built here: it is the cleaned separation genome above
# concatenated with an UNMASKED host genome, and both halves already ship -- the parasite half in this package, the
# human half as the genome reference package's host/T2T-CHM13v2.0.fasta. Shipping the join would be a third copy of
# 3.4 GB, so make_host_residual_genome.sh (copied into the package) assembles it after download instead.
param wgs_host_residual_filter_genome_fasta_fnp "$HOST_RESIDUAL_DIR/${SPECIES}_host.fasta"
param wgs_host_residual_filter_contig_labels_fnp "$HOST_RESIDUAL_DIR/${SPECIES}_host_contig_labels.tsv"

for f in "$KMER_DB"/*; do
  case $(basename "$f") in md5sum.txt|manifest.json) ;; *) add "$f" "species_kmer_db/$(basename "$f")" ;; esac
done
param species_screen_db_dir species_kmer_db

printf 'species\tfinal_genome_fasta\n' > "$TMP/final_refs.tsv"
while IFS=$'\t' read -r sp fasta; do
  add_bwa_genome "$fasta" final_refs
  printf '%s\tfinal_refs/%s\n' "$sp" "$(basename "$fasta")" >> "$TMP/final_refs.tsv"
done < <(tail -n +2 "$FINAL_REFS_TABLE")
param plasmodium_species_table final_refs.tsv

log "copying $(wc -l < "$copies") files"
cut -f2 "$copies" | xargs -n1 dirname | sort -u | while read -r d; do mkdir -p "$TMP/$d"; done
tr '\t' '\n' < "$copies" | (cd "$TMP" && xargs -d '\n' -n2 -P "$JOBS" cp -L)
# the build paths in the database's manifest mean nothing elsewhere
sed -E 's#("(derivedFrom|subsetDir)" : ")[^"]*/#\1#' "$KMER_DB/manifest.json" > "$TMP/species_kmer_db/manifest.json"
cp "$HERE"/{README.md,PROVENANCE.md,genome_sources.tsv,references.bib,setup_resource_dir.sh} "$TMP"/
# the cross-package index builder, so a download has it too
mkdir -p "$TMP/reference_setup"
cp "$REPO/assets/reference_setup"/* "$TMP/reference_setup"/
# and the assembler for the residual-host filter genome, which is derived after download rather than shipped
cp "$HERE/make_host_residual_genome.sh" "$TMP/"
chmod -R u+w,a+rX "$TMP"

log "deriving the separation genome"
mkdir -p "$TMP/separation_genome"
"$HERE/clean_separation_genome.py" \
  --in-fasta "$SRC/separation_genome/$SPECIES.fasta" \
  --in-labels "$SRC/separation_genome/${SPECIES}_contig_labels.tsv" \
  --out-fasta "$TMP/separation_genome/$SPECIES.fasta" \
  --out-labels "$TMP/separation_genome/${SPECIES}_contig_labels.tsv" \
  --report "$TMP/separation_genome/${SPECIES}_cleaning_report.tsv"
samtools faidx "$TMP/separation_genome/$SPECIES.fasta"
log "bwa index of the separation genome"
bwa index "$TMP/separation_genome/$SPECIES.fasta" 2> "$TMP/separation_genome/bwa_index.log"


log "checksums of the copies"
# drop the copies from the page cache first, so the md5s are of what is on disk
(cd "$TMP" && find . -type f ! -name '.*' ! -name md5sum.txt -printf '%P\n' | sort > .files
  sync
  xargs -d '\n' -a .files -n1 sh -c 'dd if="$1" iflag=nocache count=0 status=none' _
  xargs -d '\n' -a .files -n1 -P "$JOBS" md5sum | sort -k2 > md5sum.txt
  rm .files)

log "comparing with the sources"
recorded=$TMP/.recorded   # md5<TAB>source directory name/file name, from the md5 lists made when the files were built
{ for d in "host_genomes:$HOST_DIR" contam_filter:contam_filter; do
    awk -v d="${d#*:}" '{n=$2; sub(/.*\//, "", n); print $1"\t"d"/"n}' "$SRC/${d%%:*}"/*.md5
  done
  awk '{print $1"\tspecies_kmer_db/"$2}' "$KMER_DB/md5sum.txt"; } > "$recorded"
# separation_genome/ is derived here, so it has no source to compare against; md5sum.txt still covers it.
# host_residual_filter/ is not built here at all -- make_host_residual_genome.sh assembles it after download
awk -F'\t' 'NR==FNR{r[$2]=1; next} !($2 in r){print $1"\n"$2}' "$recorded" "$copies" \
  | xargs -d '\n' -n2 -P "$JOBS" sh -c 'printf "%s\t%s\n" "$(md5sum < "$1" | cut -d" " -f1)" "$2"' _ > "$TMP/.source_md5s"
awk 'FILENAME==ARGV[1]{got[$2]=$1; next}
     FILENAME==ARGV[2]{split($0,a,"\t"); want[a[2]]=a[1]; next}
     FILENAME==ARGV[3]{if(!($2 in want)) want[$2]=$1; next}
     {n++; split($0,a,"\t"); p=a[2]; if(got[p]=="" || got[p]!=want[p]){print "does not match its source: "p; bad=1}}
     END{if(bad) exit 1; print n" copies match their sources"}' \
  "$TMP/md5sum.txt" "$recorded" "$TMP/.source_md5s" "$copies"
rm "$copies" "$recorded" "$TMP/.source_md5s"

mv "$TMP" "$OUT"
log "built $OUT: $(du -sh "$OUT" | cut -f1)"

if [ -n "$ARCHIVE_DIR" ]; then
  mkdir -p "$ARCHIVE_DIR"
  ARCHIVE_DIR=$(cd "$ARCHIVE_DIR" && pwd)
  name=plasmodium_wgs_resources_$(basename "$OUT")
  OUT=$(cd "$OUT" && pwd)
  links=$(mktemp -d)   # zip has no way to rename the top folder, so it is reached through a link with that name
  trap 'rm -rf "$links"' EXIT
  ln -s "$OUT" "$links/$name"
  cd "$links"
  find -L "$name" -type f | sort > all
  grep -vE '\.(bwt|sa|pac|amb|ann|mmi)$' all > core
  grep -E "/$HOST_DIR/.*\.(bwt|sa|pac|amb|ann)\$" all > human_bwa
  grep -E "/$HOST_DIR/.*\.mmi\$" all > human_minimap2
  log "writing the archives"
  zip -q -X -@ "$ARCHIVE_DIR/$name.zip" < core & core_pid=$!
  zip -q -X -@ "$ARCHIVE_DIR/${name}_human_bwa_indexes.zip" < human_bwa & bwa_pid=$!
  zip -q -X -@ "$ARCHIVE_DIR/${name}_human_minimap2_indexes.zip" < human_minimap2
  wait $core_pid
  wait $bwa_pid
  cd "$ARCHIVE_DIR"
  md5sum "$name.zip" "${name}_human_bwa_indexes.zip" "${name}_human_minimap2_indexes.zip" > "$name.md5"
  log "archives: $(du -h --apparent-size "$name"*.zip | tr '\t\n' '  ')"
fi
