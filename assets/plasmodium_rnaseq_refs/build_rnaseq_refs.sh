#!/usr/bin/env bash
# Package the reference files of the P. falciparum RNA-seq workflow into one directory, for --rnaseq_ref_files_dir.
#
#   build_rnaseq_refs.sh <out dir> [archive dir]
#
# The files are copied and every copy is checked against its source's md5. The source locations below are arwen's,
# except the k-mer tables and HMMs, which are taken from the core genome reference package so that the two packages
# cannot drift apart; override any of them with the environment variables.
# With an archive dir it also writes four zips, which unpack into the same plasmodium_rnaseq_refs_<out dir name>/:
#   plasmodium_rnaseq_refs_<name>.zip                        everything but the indexes; always needed
#   plasmodium_rnaseq_refs_<name>_host_bwa_indexes.zip       the bwa indexes of the two host filter genomes
#   plasmodium_rnaseq_refs_<name>_host_minimap2_indexes.zip  their minimap2 indexes; host1's needs 21.5 GB to build
#   plasmodium_rnaseq_refs_<name>_salmon_index.zip           the salmon index, which the setup can build instead
# Each zip has its own md5 list, so a download can be checked on its own: md5sum -c md5sum.txt, and
# bwa_indexes.md5, minimap2_indexes.md5 or salmon_index.md5 for whichever of the others were taken.
# assets/reference_setup/ goes into the package and builds whatever a download does not have.
set -euo pipefail

OUT=${1:?usage: build_rnaseq_refs.sh <out dir> [archive dir]}
ARCHIVE_DIR=${2:-}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
SRC=${SRC:-/data/general/nhathaway/projects/rna_seq_var_2025_10_21/illumina/refs/pf_rnaseq_ref_files}
# gentrome_dual.fa.gz, decoys_dual.txt and the index built from them
SALMON_SRC=${SALMON_SRC:-/data/general/nhathaway/projects/rna_seq_var_2025_10_21/illumina/refs/dual_hs38_pf3d7}
SALMON_INDEX=${SALMON_INDEX:-$SALMON_SRC/salmon_dual_hs38_pf3d7_sa}
# the k-mer tables and HMMs are the core package's, not this tree's older copies
CORE=${CORE:-/tank/data/plasmodium/plasmodium_genome_refs/v1}
# The host filters go in by path and keep their own names; manifest.tsv says which is which, as the WGS resource
# package does it, so nothing has to be renamed to host1_genome.fasta. To share one host build with the WGS
# package, point these at its host_genomes/ instead -- the names in the package follow whatever is given here.
HOST1=${HOST1:-$SRC/host1_genome.fasta}
HOST1_CONTIGS=${HOST1_CONTIGS:-$SRC/host1_remove_contigs.txt}
HOST2=${HOST2:-$SRC/host2_genome.fasta}
HOST2_CONTIGS=${HOST2_CONTIGS:-$SRC/host2_remove_contigs.txt}
JOBS=${JOBS:-6}

log() { echo "[$(date '+%F %T')] $*"; }
[ ! -e "$OUT" ] || { echo "$OUT already exists, not overwriting it" >&2; exit 1; }
TMP=$OUT.building
[ ! -e "$TMP" ] || { echo "$TMP is left from an earlier run, remove it first" >&2; exit 1; }
mkdir -p "$TMP"
TMP=$(cd "$TMP" && pwd)

copies=$TMP/.copies   # source<TAB>path in the package
: > "$copies"
manifest=$TMP/.manifest   # param<TAB>path in the package, written out as manifest.tsv
: > "$manifest"
map_param() { printf '%s\t%s\n' "$1" "$2" >> "$manifest"; }
add() { [ -s "$1" ] || { echo "missing or empty: $1" >&2; exit 1; }; printf '%s\t%s\n' "$1" "$2" >> "$copies"; }
add_bwa_genome() { local e; for e in "" .fai .amb .ann .bwt .pac .sa; do add "$1$e" "$(basename "$1")$e"; done; }
add_mmi() { local m=${1%.fasta}.mmi; add "$m" "$(basename "$m")"; }

# the two host filters: the Pf pan-genome + masked human, then the transcripts
for spec in "host1:$HOST1:$HOST1_CONTIGS" "host2:$HOST2:$HOST2_CONTIGS"; do
  which=${spec%%:*}; rest=${spec#*:}; genome=${rest%%:*}; contigs=${rest#*:}
  add_bwa_genome "$genome"
  add_mmi "$genome"
  add "$contigs" "$(basename "$contigs")"
  map_param "rnaseq_${which}_filter_genome_fasta_fnp" "$(basename "$genome")"
  map_param "rnaseq_${which}_filter_contigs_fnp" "$(basename "$contigs")"
done

# the Pf genome: the joint quant's salmon decoys, and what the gentrome is rebuilt with
add "$SRC/pf_genome.fasta.gz" pf_genome.fasta.gz

# what the salmon index is built from, about 1.1 GB against the 9.6 GB index. Shipping these rather than only the
# index is what lets a different salmon be used at all: salmon refuses another version's index.
add "$SALMON_SRC/gentrome_dual.fa.gz" salmon_build/gentrome_dual.fa.gz
add "$SALMON_SRC/decoys_dual.txt" salmon_build/decoys_dual.txt

# the salmon index itself, under the version that built it, with salmon_index pointing at it
[ -f "$SALMON_INDEX/info.json" ] || { echo "no info.json in $SALMON_INDEX" >&2; exit 1; }
SALMON_VERSION=$(tr ',{}' '\n\n\n' < "$SALMON_INDEX/info.json" \
  | sed -n 's/.*"salmon_version"[[:space:]]*:[[:space:]]*"\([^"]*\)".*/\1/p' | head -1)
[ -n "$SALMON_VERSION" ] || { echo "no salmon_version in $SALMON_INDEX/info.json" >&2; exit 1; }
log "the salmon index was built by salmon $SALMON_VERSION"
while IFS= read -r f; do
  add "$SALMON_INDEX/$f" "salmon_index_$SALMON_VERSION/$f"
done < <(cd "$SALMON_INDEX" && find . -type f -printf '%P\n' | sort)

# the k-mer tables and HMMs, from the core package so that the two hold the same bytes
for pre in "" nonUniqueKmers_; do
  for table in kmer_filter_table kmer_sort_table; do
    add "$CORE/kmer_sets/rnaseq/${pre}${table}.tsv.gz" "${pre}${table}.tsv.gz"
  done
done
for hmm in hmm_rifins.txt hmm_stevors.txt hmm_surfins.txt hmm_vars.txt.gz; do
  add "$CORE/hmms/$hmm" "$hmm"
done

# the single-cell reference the stage composition is estimated against
add "$SRC/single_cell_seurat.rds" single_cell_seurat.rds

# the inputs whose names this script sets stay in the manifest too, so it is the whole param -> file map
map_param rnaseq_salmon_gentrome_fnp salmon_build/gentrome_dual.fa.gz
map_param rnaseq_salmon_decoys_fnp salmon_build/decoys_dual.txt
map_param rnaseq_pf_genome_fnp pf_genome.fasta.gz
map_param single_cell_seurat_r_object_fnp single_cell_seurat.rds
map_param rnaseq_kmer_filter_table_fnp kmer_filter_table.tsv.gz
map_param rnaseq_kmer_sort_table_fnp kmer_sort_table.tsv.gz

# the package's own documents, and the setup that builds the indexes a download does not have
for f in README.md PROVENANCE.md genome_sources.tsv references.bib; do add "$HERE/$f" "$f"; done
while IFS= read -r f; do
  add "$REPO/assets/reference_setup/$f" "reference_setup/$f"
done < <(cd "$REPO/assets/reference_setup" && find . -maxdepth 1 -type f ! -name '.*' -printf '%P\n' | sort)

log "copying $(wc -l < "$copies") files"
cut -f2 "$copies" | xargs -n1 dirname | sort -u | while read -r d; do mkdir -p "$TMP/$d"; done
tr '\t' '\n' < "$copies" | (cd "$TMP" && xargs -d '\n' -n2 -P "$JOBS" cp -L)
chmod -R u+w,a+rX "$TMP"
ln -s "salmon_index_$SALMON_VERSION" "$TMP/salmon_index"

log "checksums of the copies and their sources"
# drop the copies from the page cache first, so the md5s are of what is on disk
(cd "$TMP"
  sync
  cut -f2 .copies | xargs -d '\n' -n1 sh -c 'dd if="$1" iflag=nocache count=0 status=none' _
  cut -f2 .copies | xargs -d '\n' -n1 -P "$JOBS" md5sum | sort -k2 > .copy_md5s) & copy_pid=$!
tr '\t' '\n' < "$copies" | xargs -d '\n' -n2 -P "$JOBS" \
  sh -c 'printf "%s  %s\n" "$(md5sum < "$1" | cut -d" " -f1)" "$2"' _ | sort -k2 > "$TMP/.source_md5s"
wait $copy_pid
diff "$TMP/.source_md5s" "$TMP/.copy_md5s" || { echo "copies differ from their sources" >&2; exit 1; }
log "all $(wc -l < "$TMP/.copy_md5s") copies match their sources"

# one md5 list per archive, so a download that left the optional parts out still checks out
bwa_re='\.fasta\.(amb|ann|bwt|pac|sa)$'
mmi_re='\.mmi$'
(cd "$TMP"
  grep -E "$bwa_re" .copy_md5s > bwa_indexes.md5 || true
  grep -E "$mmi_re" .copy_md5s > minimap2_indexes.md5 || true
  grep -F "  salmon_index_$SALMON_VERSION/" .copy_md5s > salmon_index.md5 || true
  for f in bwa_indexes.md5 minimap2_indexes.md5 salmon_index.md5; do
    [ -s "$f" ] || { echo "no file in the package belongs in $f" >&2; exit 1; }
  done
  cat bwa_indexes.md5 minimap2_indexes.md5 salmon_index.md5 > .optional_md5s
  grep -vxF -f .optional_md5s .copy_md5s > md5sum.txt
  rm .optional_md5s)

# the salmon index is a symlink to the versioned directory, so it is named here rather than by path
{ printf 'param\tpath\n'; printf 'rnaseq_salmon_index\tsalmon_index\n'; sort "$manifest"; } > "$TMP/manifest.tsv"
(cd "$TMP" && md5sum manifest.tsv >> md5sum.txt && sort -k2 -o md5sum.txt md5sum.txt)
log "manifest.tsv maps $(( $(wc -l < "$TMP/manifest.tsv") - 1 )) params to their files"

rm "$copies" "$manifest" "$TMP/.copy_md5s" "$TMP/.source_md5s"
mv "$TMP" "$OUT"
log "built $OUT: $(du -sh --apparent-size "$OUT" | cut -f1)"

if [ -n "$ARCHIVE_DIR" ]; then
  mkdir -p "$ARCHIVE_DIR"
  ARCHIVE_DIR=$(cd "$ARCHIVE_DIR" && pwd)
  name=plasmodium_rnaseq_refs_$(basename "$OUT")
  OUT=$(cd "$OUT" && pwd)
  links=$(mktemp -d)   # zip has no way to rename the top folder, so it is reached through a link with that name
  trap 'rm -rf "$links"' EXIT
  ln -s "$OUT" "$links/$name"
  cd "$links"
  # -y on the salmon archive keeps salmon_index a symlink to the version it points at
  find "$name/" -type f | sort > all
  find "$name/" -type l | sort > symlinks
  grep -E "$bwa_re" all > host_bwa || true
  grep -E "$mmi_re" all > host_minimap2 || true
  grep -F "/salmon_index_$SALMON_VERSION/" all > salmon_index || true
  for f in host_bwa host_minimap2 salmon_index symlinks; do
    [ -s "$f" ] || { echo "nothing to put in the $f archive" >&2; exit 1; }
  done
  cat salmon_index symlinks > salmon_index_with_link
  cat host_bwa host_minimap2 salmon_index > optional
  grep -vxF -f optional all > core
  log "writing the archives"
  zip -q -X -@ "$ARCHIVE_DIR/$name.zip" < core & core_pid=$!
  zip -q -X -@ "$ARCHIVE_DIR/${name}_host_bwa_indexes.zip" < host_bwa & bwa_pid=$!
  zip -q -X -@ "$ARCHIVE_DIR/${name}_host_minimap2_indexes.zip" < host_minimap2 & mmi_pid=$!
  zip -q -X -y -@ "$ARCHIVE_DIR/${name}_salmon_index.zip" < salmon_index_with_link
  wait $core_pid
  wait $bwa_pid
  wait $mmi_pid
  cd "$ARCHIVE_DIR"
  zips=("$name.zip" "${name}_host_bwa_indexes.zip" "${name}_host_minimap2_indexes.zip" "${name}_salmon_index.zip")
  printf '%s\n' "${zips[@]}" | xargs -n1 -P 4 md5sum | sort -k2 > "$name.md5"
  log "archives: $(du -h --apparent-size "${zips[@]}" | tr '\t\n' '  ')"
fi
