#!/usr/bin/env bash
# Check a downloaded reference tree and build the indexes it does not have yet.
#
#   setup_reference_tree.sh [-t threads] [-j jobs] [-w work dir] [-p] [-g] [tree root]
#
#   -t  threads for minimap2 and the genome indexing (default 4)
#   -j  bwa indexes to build at the same time, one thread each (default 2)
#   -w  build the indexes in this directory and move them into place when done (default: beside the
#       genomes). Use a local disk with 20 GB free when the tree is on a network filesystem (NFS),
#       where building in place can be much slower
#   -p  parasite genomes only: don't index host/, the unmasked host genomes
#   -g  skip the genome indexing (2bit, bowtie2, blast, fai) and only build bwa and minimap2 indexes
#   The tree root defaults to the directory this script is in.
#
# Every archive of the tree carries its own checksums/<archive>.md5, so this checks whatever was
# unpacked and leaves out what was not -- a download of just the core archive is not reported as a
# tree with files missing. Index files listed but absent are built rather than complained about; the
# exception is the salmon index, which is reported at the end for build_reference_indexes.py to make.
#
# Needs bwa and minimap2 on the PATH, and for the genome indexing also elucidator, makeblastdb,
# bowtie2-build and samtools; best the versions the workflows map with, so run it in their container
# (see README.md). It can be rerun: indexes already there are only checked.
set -euo pipefail

# what the indexes in the checksum lists were built with
BWA_VERSION=0.7.19-r1273
MINIMAP2_VERSION=2.31-r1302

THREADS=4
JOBS=2
WORK=
HOST=1
GENOME_INDEX=1
while getopts "t:j:w:pgh" opt; do
  case $opt in
    t) THREADS=$OPTARG ;;
    j) JOBS=$OPTARG ;;
    w) WORK=$OPTARG ;;
    p) HOST=0 ;;
    g) GENOME_INDEX=0 ;;
    h) sed -n '2,21s/^# \{0,1\}//p' "$0"; exit 0 ;;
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
lists=(checksums/*.md5)
[ -e "${lists[0]}" ] || { echo "$PWD has no checksums/*.md5, is it the reference tree root?" >&2; exit 1; }
manifests=(manifests/*.tsv)
[ -e "${manifests[0]}" ] || { echo "$PWD has no manifests/*.tsv, is it the reference tree root?" >&2; exit 1; }

log() { echo "[$(date '+%F %T')] $*"; }

# The master manifest is built here, not shipped: an archive carries only its own manifests/<archive>.tsv,
# so this describes exactly what was unpacked and unzipping one archive cannot shorten another's rows.
dup=$(awk 'FNR > 1 {print $1}' "${manifests[@]}" | sort | uniq -d)   # FNR>1 drops each list's header
[ -z "$dup" ] || { echo "more than one archive claims: $(echo "$dup" | tr '\n' ' ')" >&2; exit 1; }
{ printf 'param\tpath\tarchive\n'; awk 'FNR > 1' "${manifests[@]}" | sort; } > manifest.tsv
log "manifest.tsv: $(($(wc -l < manifest.tsv) - 1)) params from ${#manifests[@]} archives"

if command -v md5sum > /dev/null; then md5() { md5sum < "$1" | cut -d' ' -f1; }
else md5() { command md5 -q "$1"; }; fi
is_index() { case $1 in *.bwt|*.sa|*.pac|*.amb|*.ann|*.mmi) true ;; *) false ;; esac; }
# The salmon index is also an index -- make_archives.sh puts it in the same <tree>_rnaseq_indexes.zip --
# but this script does not build it: salmon writes it into a version-named directory, so a rebuild with a
# different salmon changes the paths and every checksum row for it, which build_reference_indexes.py knows
# how to do and this does not. Missing, it is reported at the end instead of failing the check.
is_salmon_index() { case $1 in */salmon_index*/*) true ;; *) false ;; esac; }
# the list a file is checksummed in, so a rebuilt index is recorded where it belongs
list_of() { grep -l "  $1\$" "${lists[@]}" | head -1; }

log "checking $PWD: $(basename -a "${lists[@]}" | sed 's/\.md5$//' | tr '\n' ' ')"
bad=0
to_build=()
needs_builder=()
while read -r sum f; do
  if [ ! -s "$f" ]; then
    if is_index "$f"; then to_build+=("$f")
    elif is_salmon_index "$f"; then needs_builder+=("$f")
    else echo "missing: $f" >&2; bad=1; fi
  elif [ "$(md5 "$f")" != "$sum" ]; then
    echo "damaged (does not match its checksum list): $f" >&2; bad=1
  fi
done < <(cat "${lists[@]}")
[ $bad = 0 ] || { echo "download or unzip these again (delete a damaged index to have it rebuilt)" >&2; exit 1; }

# the fastas to index, biggest first
bwa_fastas=$(printf '%s\n' ${to_build[@]+"${to_build[@]}"} | sed -nE 's/\.(bwt|sa|pac|amb|ann)$//p' | sort -u \
  | while read -r f; do [ -s "$f" ] && du -k "$f"; done | sort -rn | cut -f2)
mmis=$(printf '%s\n' ${to_build[@]+"${to_build[@]}"} | grep '\.mmi$' || true)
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
    echo "minimap2 failed on $mmi. The host filter genomes need 22 GB of memory; their indexes can be downloaded instead, in the <tree>_host_filter_indexes.zip archive (see README.md)" >&2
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

if [ ${#to_build[@]} -gt 0 ]; then
  log "checking the new indexes"
  for f in "${to_build[@]}"; do
    sum=$(md5 "$f")
    list=$(list_of "$f")
    [ "$sum" = "$(awk -v f="$f" '$2 == f {print $1}' "$list")" ] && continue
    case $f in *.mmi) now=$minimap2_now; was=$MINIMAP2_VERSION ;; *) now=$bwa_now; was=$BWA_VERSION ;; esac
    if [ "$now" = "$was" ]; then
      echo "built with the same version ($now) but different from the original: $f. Delete it and run this again" >&2; bad=1
    else
      echo "note: $f differs from the original, which was built with $was instead of $now; updating $list"
      awk -v f="$f" -v s="$sum" '{if($2 == f) $1 = s; print $1"  "$2}' "$list" > "$list.new" && mv "$list.new" "$list"
    fi
  done
  [ $bad = 0 ] || exit 1
fi

# The genomes' own indexes: 2bit, bowtie2, blast and fai, which the primer design, amplicon and read
# QC work use. elucidator bioIndexGenomes builds the set in one pass and skips what is there.
if [ $GENOME_INDEX = 1 ] && [ -d genomes ]; then
  for tool in elucidator makeblastdb bowtie2-build samtools; do
    command -v $tool > /dev/null || { echo "$tool is not on the PATH (give -g to skip the genome indexing)" >&2; exit 1; }
  done
  log "indexing the parasite genomes"
  elucidator bioIndexGenomes --genomeDir genomes --numThreads "$THREADS" > index_genomes.log 2>&1 \
    || { cat index_genomes.log >&2; exit 1; }
  rm index_genomes.log
  for g in genomes/*.fasta; do
    for e in .2bit .1.bt2 .fasta.bwt .fasta.fai _blastdb.ndb; do
      [ -s "${g%.fasta}$e" ] || { echo "not built: ${g%.fasta}$e" >&2; bad=1; }
    done
  done
  [ $bad = 0 ] || exit 1

  log "the 2bit, bowtie2, bwa, blast and fai indexes of $(ls genomes/*.fasta | wc -l | tr -d ' ') genomes are ready"

  # the unmasked host genomes need only what read QC and primer design use: a blast database and a .2bit
  index_host() {
    local g=${1%.fasta} name
    name=$(basename "$g")
    {
      [ -s "$g.2bit" ] || { elucidator faToTwoBit --in "$1" --out "$g.building.2bit" --overWrite && mv "$g.building.2bit" "$g.2bit"; }
      # the .ndb is what the tools look for, so it is only there once the database is complete
      [ -s "${g}_blastdb.ndb" ] || makeblastdb -in "$1" -dbtype nucl -out "${g}_blastdb" -title "$name"
    } > "$g.index.log" 2>&1 || { cat "$g.index.log" >&2; return 1; }
    rm "$g.index.log"
  }
  export -f index_host
  if [ $HOST = 1 ] && compgen -G 'host/*.fasta' > /dev/null; then
    log "indexing the host genomes: $(basename -a host/*.fasta | tr '\n' ' ')"
    pids=()
    for h in host/*.fasta; do index_host "$h" & pids+=($!); done
    for p in "${pids[@]}"; do wait "$p" || bad=1; done
    [ $bad = 0 ] || exit 1
  fi
fi

if [ ${#needs_builder[@]} -gt 0 ]; then
  log "not built here: ${#needs_builder[@]} salmon index files. Either unpack <tree>_rnaseq_indexes.zip, or
  build them with the salmon that will quantify:
    reference_setup/build_reference_indexes.py --only plasmodium_refs/salmon_index $PWD"
fi
log "complete: ${#to_build[@]} other index files built"
