#!/usr/bin/env bash
# Package the core Plasmodium and human reference genomes, annotations, drug resistance positions, k-mer sets and HMMs into one directory.
#
#   build_genome_refs.sh <out dir> [archive dir]
#
# The genomes come from genomes.tsv. Every copy is checked against its source's md5.
# The source locations below are njh's; override them with the environment variables.
# With an archive dir it also writes three zips to share, which unpack into the same plasmodium_genome_refs_<out dir name>/:
#   plasmodium_genome_refs_<name>.zip                       the Plasmodium genomes and everything else but the human genomes
#   plasmodium_genome_refs_<name>_human_<human genome>.zip  one for each human genome
set -euo pipefail

OUT=${1:?usage: build_genome_refs.sh <out dir> [archive dir]}
ARCHIVE_DIR=${2:-}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
PLASMODIUM=${PLASMODIUM:-/tank/data/plasmodium/genomes/plasmodiumRefGenomesPlusOtherPf}
# PvP01 and Pow222 with human-like and adapter sequence masked
MASKED=${MASKED:-/tank/data/plasmodium/plasmodium_wgs_resources/v1/final_refs}
MASKED_GENOMES=${MASKED_GENOMES:-PvP01 Pow222}
HUMAN=${HUMAN:-/tank/data/genomes/human}
BEDS=${BEDS:-/tank/data/plasmodium/falciparum/beds}
KMER_TABLES=${KMER_TABLES:-$BEDS/kmerSets/2024_11_03}
# the output directory of elucidator findUniqKmersFromGenomeSubRegionsMultiple --dout
MULTIGENE_KMER_SET=${MULTIGENE_KMER_SET:-/tank/data/plasmodium/plasmodium_genome_refs/sources/multigene_kmer_set}
JOBS=${JOBS:-6}

log() { echo "[$(date '+%F %T')] $*"; }
[ ! -e "$OUT" ] || { echo "$OUT already exists, not overwriting it" >&2; exit 1; }
TMP=$OUT.building
[ ! -e "$TMP" ] || { echo "$TMP is left from an earlier run, remove it first" >&2; exit 1; }
mkdir -p "$TMP"
TMP=$(cd "$TMP" && pwd)

copies=$TMP/.copies   # source<TAB>path in the package
compress=$TMP/.compress   # the same, for files that are gzipped into the package
: > "$copies"
: > "$compress"
add() { [ -s "$1" ] || { echo "missing or empty: $1" >&2; exit 1; }; printf '%s\t%s\n' "$1" "$2" >> "$copies"; }
add_gz() { [ -s "$1" ] || { echo "missing or empty: $1" >&2; exit 1; }; printf '%s\t%s\n' "$1" "$2" >> "$compress"; }

human_source() { # human genome, fasta or gff
  case $1.$2 in
    GRCh38.p14.fasta) echo "$HUMAN/GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.fna" ;;
    GRCh38.p14.gff) echo "$HUMAN/GRCh38.p14/info/gff/GRCh38.p14.gff" ;;
    T2T-CHM13v2.0.fasta) echo "$HUMAN/T2T-CHM13v2.0/genomes/T2T-CHM13v2.fasta" ;;
    T2T-CHM13v2.0.gff) echo "$HUMAN/T2T-CHM13v2.0/info/gff/GCF_009914755.1_T2T-CHM13v2.0_genomic.gff" ;;
    *) echo "no source for $1 $2" >&2; return 1 ;;
  esac
}

hosts=()
while IFS=$'\t' read -r genome species _ _ fasta gff _; do
  if [ "$species" = human ]; then
    hosts+=("$genome")
    src=$(human_source "$genome" fasta); add "$src" "$fasta"
    src=$(human_source "$genome" gff); add "$src" "$gff"
  else
    case " $MASKED_GENOMES " in *" $genome "*) dir=$MASKED ;; *) dir=$PLASMODIUM/genomes ;; esac
    add "$dir/$genome.fasta" "$fasta"
    add "$PLASMODIUM/info/gff/$genome.gff" "$gff"
  fi
done < <(tail -n +2 "$HERE/genomes.tsv")
# prefixed on the way in: these are Pf-only, and this directory now carries every species
for f in drug_resistant_aaPositions.tsv drug_resistant_aaPositions.bed drug_resistant_aaPositions_locs.tsv; do add "$PLASMODIUM/info/$f" "info/pf_$f"; done

for f in kmerSets.tsv.gz nonUniqueKmers_kmerSets.tsv.gz setInfo.tsv; do add "$MULTIGENE_KMER_SET/$f" "kmer_sets/multigene/$f"; done
for f in "$MULTIGENE_KMER_SET"/beds/*.bed "$MULTIGENE_KMER_SET"/refs/*.fasta; do add "$f" "kmer_sets/multigene/${f#"$MULTIGENE_KMER_SET"/}"; done
for pre in "" nonUniqueKmers_; do
  add "$KMER_TABLES/${pre}pfrRNA_restOfGenomeAndMycoplasma.tsv.gz" "kmer_sets/rnaseq/${pre}kmer_filter_table.tsv.gz"
  add "$KMER_TABLES/${pre}multicopyGenesFullGenesOfInterestplusrRNAAndRestGenomeAndMycoplasma.tsv.gz" "kmer_sets/rnaseq/${pre}kmer_sort_table.tsv.gz"
done
add "$BEDS/rifins/pfrifin_pexel_semiconserved_hypervariable_nuc_hmm.txt" hmms/hmm_rifins.txt
add "$BEDS/stevors/optimized/2024_03_06/hmm_pfstevors_final.txt" hmms/hmm_stevors.txt
add "$BEDS/surfins/hmm_pfsurfins.txt" hmms/hmm_surfins.txt
add "$BEDS/vars/allVarSuperHmmsVar2csaSubHmms.txt.gz" hmms/hmm_vars.txt.gz
add_gz "$BEDS/vars/allVarSubHmmsVar2csaSubHmms.txt" hmms/hmm_vars_subdomains.txt.gz
add_gz "$BEDS/vars/allVarSuperHmmsVar2csaSubHmmsIntron1From13Hmms.txt" hmms/hmm_vars_intron1.txt.gz
add_gz "$BEDS/vars/allVarSuperTranslatedHmmsVar2csaSubTranslatedHmms.txt" hmms/hmm_vars_protein.txt.gz
add_gz "$BEDS/vars/allVarSubTranslatedHmmsVar2csaSubTranslatedHmms.txt" hmms/hmm_vars_subdomains_protein.txt.gz

for f in README.md genomes.tsv genome_sources.tsv references.bib PROVENANCE.md setup_genome_refs.sh \
         host_contamination.py; do add "$HERE/$f" "$f"; done
# the cross-package index builder, so a download has it too
while IFS= read -r f; do add "$REPO/assets/reference_setup/$f" "reference_setup/$f"; done \
  < <(cd "$REPO/assets/reference_setup" && find . -maxdepth 1 -type f ! -name '.*' -printf '%P\n' | sort)

log "copying $(wc -l < "$copies") files"
cut -f2 "$copies" | xargs -n1 dirname | sort -u | while read -r d; do mkdir -p "$TMP/$d"; done
tr '\t' '\n' < "$copies" | (cd "$TMP" && xargs -d '\n' -n2 -P "$JOBS" cp -L)
chmod -R u+w,a+rX "$TMP"

log "checksums of the copies and their sources"
# drop the copies from the page cache first, so the md5s are of what is on disk
(cd "$TMP"
  sync
  cut -f2 .copies | xargs -d '\n' -n1 sh -c 'dd if="$1" iflag=nocache count=0 status=none' _
  cut -f2 .copies | xargs -d '\n' -n1 -P "$JOBS" md5sum | sort -k2 > .copy_md5s) & copy_pid=$!
tr '\t' '\n' < "$copies" | xargs -d '\n' -n2 -P "$JOBS" sh -c 'printf "%s  %s\n" "$(md5sum < "$1" | cut -d" " -f1)" "$2"' _ | sort -k2 > "$TMP/.source_md5s"
wait $copy_pid
diff "$TMP/.source_md5s" "$TMP/.copy_md5s" || { echo "copies differ from their sources" >&2; exit 1; }
log "all $(wc -l < "$TMP/.copy_md5s") copies match their sources"

log "compressing $(wc -l < "$compress") files"
while IFS=$'\t' read -r src f; do
  mkdir -p "$(dirname "$TMP/$f")"
  gzip -9nc "$src" > "$TMP/$f"
  [ "$(gzip -dc "$TMP/$f" | md5sum)" = "$(md5sum < "$src")" ] || { echo "$f differs from its source" >&2; exit 1; }
  (cd "$TMP" && md5sum "$f" >> .copy_md5s)
done < "$compress"

# the source paths in the k-mer set's region list mean nothing elsewhere
awk -F'\t' -v OFS='\t' 'NR > 1 {sub(/.*\//, "", $3)} 1' "$MULTIGENE_KMER_SET/regions.tsv" > "$TMP/kmer_sets/multigene/regions.tsv"
(cd "$TMP" && md5sum kmer_sets/multigene/regions.tsv >> .copy_md5s && sort -k2 -o .copy_md5s .copy_md5s)

# the human genomes have their own lists, since they are downloaded separately
grep -v '  host/' "$TMP/.copy_md5s" > "$TMP/md5sum.txt"
for h in "${hosts[@]}"; do awk -v p="host/$h." 'index($2, p) == 1' "$TMP/.copy_md5s" > "$TMP/host/$h.md5"; done
rm "$copies" "$compress" "$TMP/.copy_md5s" "$TMP/.source_md5s"
mv "$TMP" "$OUT"
log "built $OUT: $(du -sh --apparent-size "$OUT" | cut -f1)"

if [ -n "$ARCHIVE_DIR" ]; then
  mkdir -p "$ARCHIVE_DIR"
  ARCHIVE_DIR=$(cd "$ARCHIVE_DIR" && pwd)
  name=plasmodium_genome_refs_$(basename "$OUT")
  OUT=$(cd "$OUT" && pwd)
  links=$(mktemp -d)   # zip has no way to rename the top folder, so it is reached through a link with that name
  trap 'rm -rf "$links"' EXIT
  ln -s "$OUT" "$links/$name"
  cd "$links"
  log "writing the archives"
  zips=("$name.zip")
  pids=()
  find -L "$name" -type f ! -path "$name/host/*" | sort | zip -q -X -@ "$ARCHIVE_DIR/$name.zip" & pids+=($!)
  # One archive per human genome, published with the WGS resource record rather than this one: WGS work needs the
  # unmasked human genomes anyway, and this way a download of just the Plasmodium references does not carry them.
  # They still unpack into this package's host/, which is where genomes.tsv points.
  for h in "${hosts[@]}"; do
    zips+=("${name}_human_$h.zip")
    printf '%s\n' "$name/host/$h".{fasta,gff,md5} | zip -q -X -@ "$ARCHIVE_DIR/${name}_human_$h.zip" & pids+=($!)
  done
  for p in "${pids[@]}"; do wait "$p"; done
  cd "$ARCHIVE_DIR"
  printf '%s\n' "${zips[@]}" | xargs -n1 -P 3 md5sum | sort -k2 > "$name.md5"
  log "archives: $(du -h --apparent-size "${zips[@]}" | tr '\t\n' '  ')"
fi
