#!/usr/bin/env bash
# Check a downloaded copy of the Plasmodium genome references and build the indexes it doesn't have yet.
#
#   setup_genome_refs.sh [-t threads] [-p] [reference dir]
#
#   -t  threads (default 4)
#   -p  Plasmodium genomes only, don't index the human genomes
#   The reference dir defaults to the one this script is in.
#
# Needs elucidator, makeblastdb, bowtie2, bwa, samtools and minimap2 on the PATH, so run it in the workflows' container (see README.md).
# It can be rerun: indexes that are already there are kept.
set -euo pipefail

THREADS=4
HUMAN=1
while getopts "t:ph" opt; do
  case $opt in
    t) THREADS=$OPTARG ;;
    p) HUMAN=0 ;;
    h) sed -n '2,11s/^# \{0,1\}//p' "$0"; exit 0 ;;
    *) exit 1 ;;
  esac
done
shift $((OPTIND - 1))
cd "${1:-$(dirname "${BASH_SOURCE[0]}")}"
[ -s md5sum.txt ] || { echo "$PWD has no md5sum.txt, is it the reference directory?" >&2; exit 1; }

log() { echo "[$(date '+%F %T')] $*"; }
if command -v md5sum > /dev/null; then md5() { md5sum < "$1" | cut -d' ' -f1; }
else md5() { command md5 -q "$1"; }; fi
check_one() {
  local sum=${1%% *} f=${1#*  }
  if [ ! -s "$f" ]; then echo "missing: $f" >&2; return 1; fi
  [ "$(md5 "$f")" = "$sum" ] || { echo "damaged (does not match its md5): $f" >&2; return 1; }
}
export -f md5 check_one

lists=(md5sum.txt)
hosts=()
for l in host/*.md5; do [ -e "$l" ] && { lists+=("$l"); l=${l#host/}; hosts+=("${l%.md5}"); }; done
log "checking the files in $PWD"
cat "${lists[@]}" | tr '\n' '\0' | xargs -0 -n1 -P "$THREADS" bash -c 'check_one "$1"' _ || { echo "download or unzip these again" >&2; exit 1; }

for tool in elucidator makeblastdb bowtie2-build bwa samtools minimap2; do
  command -v $tool > /dev/null || { echo "$tool is not on the PATH" >&2; exit 1; }
done

log "indexing the Plasmodium genomes"
elucidator bioIndexGenomes --genomeDir genomes --numThreads "$THREADS" > index_genomes.log 2>&1 || { cat index_genomes.log >&2; exit 1; }
rm index_genomes.log
bad=0
for g in genomes/*.fasta; do
  for e in .2bit .1.bt2 .fasta.bwt .fasta.fai _blastdb.ndb; do
    [ -s "${g%.fasta}$e" ] || { echo "not built: ${g%.fasta}$e" >&2; bad=1; }
  done
done
[ $bad = 0 ] || exit 1

# the human genomes only need what read QC and primer design use: a blast database and a .2bit
index_host() {
  local g=host/$1 log=host/$1.index.log
  {
    [ -s "$g.2bit" ] || { elucidator faToTwoBit --in "$g.fasta" --out "$g.building.2bit" --overWrite && mv "$g.building.2bit" "$g.2bit"; }
    # the .ndb is what the tools look for, so it is only there once the database is complete
    [ -s "${g}_blastdb.ndb" ] || makeblastdb -in "$g.fasta" -dbtype nucl -out "${g}_blastdb" -title "$1"
  } > "$log" 2>&1 || { cat "$log" >&2; return 1; }
  rm "$log"
}
if [ $HUMAN = 1 ] && [ ${#hosts[@]} -gt 0 ]; then
  log "indexing the human genomes: ${hosts[*]}"
  pids=()
  for h in "${hosts[@]}"; do index_host "$h" & pids+=($!); done
  for p in "${pids[@]}"; do wait "$p" || bad=1; done
  [ $bad = 0 ] || exit 1
fi
log "complete: $(ls genomes/*.fasta | wc -l | tr -d ' ') Plasmodium genomes${hosts[*]:+, human: ${hosts[*]}}"
