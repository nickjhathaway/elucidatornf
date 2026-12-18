#!/usr/bin/env bash
# Check a downloaded copy of the Plasmodium WGS resource files and build the indexes it doesn't have yet.
#
#   setup_resource_dir.sh [-t threads] [-j jobs] [-w work dir] [resource dir]
#
#   -t  threads for minimap2 (default 4)
#   -j  bwa indexes to build at the same time, one thread each (default 2)
#   -w  build the indexes in this directory and move them into place when done (default: beside the genomes).
#       Use a local disk with 20 GB free when the resource dir is on a network filesystem (NFS), where building can be slower
#   The resource dir defaults to the one this script is in.
#
# Needs bwa and minimap2 on the PATH, best the ones the workflows map with, so run it in their container (see README.md).
# It can be rerun: indexes that are already there are only checked.
set -euo pipefail

# what the indexes in md5sum.txt were built with
BWA_VERSION=0.7.19-r1273
MINIMAP2_VERSION=2.31-r1302

THREADS=4
JOBS=2
WORK=
while getopts "t:j:w:h" opt; do
  case $opt in
    t) THREADS=$OPTARG ;;
    j) JOBS=$OPTARG ;;
    w) WORK=$OPTARG ;;
    h) sed -n '2,14s/^# \{0,1\}//p' "$0"; exit 0 ;;
    *) exit 1 ;;
  esac
done
shift $((OPTIND - 1))
if [ -n "$WORK" ]; then
  mkdir -p "$WORK"
  WORK=$(mktemp -d "$(cd "$WORK" && pwd)/index_build.XXXXXX")
  trap 'rm -rf "$WORK"' EXIT
fi
cd "${1:-$(dirname "${BASH_SOURCE[0]}")}"
[ -s md5sum.txt ] || { echo "$PWD has no md5sum.txt, is it the resource directory?" >&2; exit 1; }

log() { echo "[$(date '+%F %T')] $*"; }
if command -v md5sum > /dev/null; then md5() { md5sum < "$1" | cut -d' ' -f1; }
else md5() { command md5 -q "$1"; }; fi
expected() { awk -v f="$1" '$2 == f {print $1}' md5sum.txt; }
is_index() { case $1 in *.bwt|*.sa|*.pac|*.amb|*.ann|*.mmi) true ;; *) false ;; esac; }

log "checking the files in $PWD"
bad=0
to_build=()
while read -r sum f; do
  if [ ! -s "$f" ]; then
    if is_index "$f"; then to_build+=("$f"); else echo "missing: $f" >&2; bad=1; fi
  elif [ "$(md5 "$f")" != "$sum" ]; then
    echo "damaged (does not match md5sum.txt): $f" >&2; bad=1
  fi
done < md5sum.txt
[ $bad = 0 ] || { echo "download or unzip these again (delete a damaged index to have it rebuilt)" >&2; exit 1; }
[ ${#to_build[@]} -gt 0 ] || { log "complete, nothing to build"; exit 0; }

# the fastas to index, biggest first
bwa_fastas=$(printf '%s\n' "${to_build[@]}" | sed -nE 's/\.(bwt|sa|pac|amb|ann)$//p' | sort -u | while read -r f; do du -k "$f"; done | sort -rn | cut -f2)
mmis=$(printf '%s\n' "${to_build[@]}" | grep '\.mmi$' || true)
bwa_now= minimap2_now=
if [ -n "$bwa_fastas" ]; then
  command -v bwa > /dev/null || { echo "bwa is not on the PATH" >&2; exit 1; }
  bwa_now=$({ bwa 2>&1 || true; } | sed -n 's/^Version: //p')
fi
if [ -n "$mmis" ]; then
  command -v minimap2 > /dev/null || { echo "minimap2 is not on the PATH" >&2; exit 1; }
  minimap2_now=$(minimap2 --version)
fi

# indexes get their final names only once they are complete
build_path() { if [ -n "$WORK" ]; then echo "$WORK/$(basename "$1")"; else echo "$1.building"; fi; }
install_index() { # built file, final name
  [ "$1" = "$2.building" ] || mv "$1" "$2.building"
  mv "$2.building" "$2"
}
for mmi in $mmis; do
  log "minimap2 $mmi"
  minimap2 -t "$THREADS" -x sr -d "$(build_path "$mmi")" "${mmi%.mmi}.fasta" 2> "$mmi.log" || {
    cat "$mmi.log" >&2
    echo "minimap2 failed on $mmi. The human genomes need 22 GB of memory; their indexes can be downloaded instead (see README.md)" >&2
    exit 1
  }
  install_index "$(build_path "$mmi")" "$mmi"
  rm "$mmi.log"
done
build_bwa() {
  local e prefix
  prefix=$(build_path "$1")
  echo "[$(date '+%F %T')] bwa $1"
  bwa index -p "$prefix" "$1" 2> "$1.bwa_index.log" || { cat "$1.bwa_index.log" >&2; exit 255; }
  for e in amb ann pac sa bwt; do
    if [ -n "$WORK" ]; then install_index "$prefix.$e" "$1.$e"; else mv "$prefix.$e" "$1.$e"; fi
  done
  rm "$1.bwa_index.log"
  echo "[$(date '+%F %T')] done: bwa $1"
}
export WORK
export -f build_path install_index build_bwa
[ -z "$bwa_fastas" ] || printf '%s\n' "$bwa_fastas" | xargs -n 1 -P "$JOBS" bash -c 'build_bwa "$1"' _

log "checking the new indexes"
for f in "${to_build[@]}"; do
  sum=$(md5 "$f")
  [ "$sum" = "$(expected "$f")" ] && continue
  case $f in *.mmi) now=$minimap2_now; was=$MINIMAP2_VERSION ;; *) now=$bwa_now; was=$BWA_VERSION ;; esac
  if [ "$now" = "$was" ]; then
    echo "built with the same version ($now) but different from the original: $f. Delete it and run this again" >&2; bad=1
  else
    echo "note: $f differs from the original, which was built with $was instead of $now; updating md5sum.txt"
    awk -v f="$f" -v s="$sum" '{if($2 == f) $1 = s; print $1"  "$2}' md5sum.txt > md5sum.txt.new && mv md5sum.txt.new md5sum.txt
  fi
done
[ $bad = 0 ] || exit 1
log "complete: ${#to_build[@]} index files built"
