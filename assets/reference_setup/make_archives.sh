#!/usr/bin/env bash
set -euo pipefail
# Write one zip per archive of a built reference tree.
#
#   make_archives.sh [-n name] [-i] <reference tree root> <archive dir> [archive ...]
#
#   -n  the name the zips are prefixed with and the top directory they unpack into (default: the root
#       directory's own name). The published archives use the tree's full name rather than its bare version
#       directory, so `plasmodium_refs/v1` is packed as plasmodium_refs_v1_core.zip and unpacks into
#       plasmodium_refs_v1/ -- a downloaded `v1/` says nothing about what it is.
#   -i  ingredients only, what the published record holds: don't write the index zips
#
# Every zip holds the same top directory -- that name -- so unzipping any subset of them in one
# parent assembles the tree, with no instructions to follow and nothing to put in the right place by hand.
# An archive's file list is its checksums/<archive>.md5, which is what the builder verified, plus that list
# and its manifests/<archive>.tsv.

usage="usage: make_archives.sh [-n name] [-i] <reference tree root> <archive dir> [archive ...]"
NAME=
INDEXES=1
while getopts "n:ih" opt; do
  case $opt in
    n) NAME=$OPTARG ;;
    i) INDEXES=0 ;;
    h) sed -n '4,16s/^# \{0,1\}//p' "$0"; exit 0 ;;
    *) echo "$usage" >&2; exit 1 ;;
  esac
done
shift $((OPTIND - 1))
ROOT=${1:?$usage}
ARCHIVE_DIR=${2:?$usage}
shift 2
ROOT=$(cd "$ROOT" && pwd)
mkdir -p "$ARCHIVE_DIR"
ARCHIVE_DIR=$(cd "$ARCHIVE_DIR" && pwd)
name=${NAME:-$(basename "$ROOT")}
archives=("$@")
[ ${#archives[@]} -gt 0 ] || archives=($(cd "$ROOT/checksums" && ls *.md5 | sed 's/\.md5$//'))

log() { echo "[$(date '+%F %T')] $*"; }

links=$(mktemp -d)   # zip cannot rename the top folder, so it is reached through a link with that name
trap 'rm -rf "$links"' EXIT
ln -s "$ROOT" "$links/$name"
cd "$links"

# bwa, minimap2 and salmon indexes go in their own zip per archive: they are most of the bytes (20 GB of
# host_filter's 38, 9.6 of rnaseq's 17) and are built after download instead, so the published record leaves
# them out.
#
# No two zips hold the same path. Each carries only its own manifests/<archive>.tsv and checksums/<archive>.md5,
# and the root README and setup script ride with core alone -- otherwise unzipping a second archive asks to
# overwrite, and unzipping an older one last would quietly replace a newer master manifest with a shorter one.
# The master manifest.tsv is therefore not shipped at all: setup_reference_tree.sh builds it from whichever
# manifests/*.tsv are present, so it always describes exactly what was unpacked.
written=()
for a in "${archives[@]}"; do
  list=$ROOT/checksums/$a.md5
  [ -f "$list" ] || { echo "no checksums/$a.md5 in $ROOT" >&2; exit 1; }
  awk -v n="$name" '{sub(/^[^ ]+  /, ""); print n"/"$0}' "$list" | sort -u > "$links/.all_$a"
  grep -E '\.(amb|ann|bwt|pac|sa|mmi)$|/salmon_index[^/]*/' "$links/.all_$a" > "$links/.idx_$a" || true
  { grep -vE '\.(amb|ann|bwt|pac|sa|mmi)$|/salmon_index[^/]*/' "$links/.all_$a" || true
    printf '%s\n' "$name/manifests/$a.tsv" "$name/checksums/$a.md5"
    if [ "$a" = core ]; then
      for f in README.md setup_reference_tree.sh; do [ -f "$ROOT/$f" ] && printf '%s\n' "$name/$f"; done
    fi
  } | sort -u > "$links/.list_$a"

  log "writing ${name}_$a.zip ($(wc -l < "$links/.list_$a") files)"
  zip -q -X -@ "$ARCHIVE_DIR/${name}_$a.zip" < "$links/.list_$a"
  written+=("${name}_$a.zip")
  if [ $INDEXES = 1 ] && [ -s "$links/.idx_$a" ]; then
    log "writing ${name}_${a}_indexes.zip ($(wc -l < "$links/.idx_$a") files)"
    zip -q -X -@ "$ARCHIVE_DIR/${name}_${a}_indexes.zip" < "$links/.idx_$a"
    written+=("${name}_${a}_indexes.zip")
  fi
done

cd "$ARCHIVE_DIR"
md5sum "${written[@]}" > "${name}_archives.md5"
log "archives: $(du -ch --apparent-size "${written[@]}" | tail -1 | cut -f1) in $ARCHIVE_DIR"
