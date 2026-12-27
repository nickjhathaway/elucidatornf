# Shared machinery for the reference-tree builders (build_genome_refs.sh, build_wgs_resources.sh,
# build_rnaseq_refs.sh). Source it; it is not run on its own.
#
# The three builders fill one tree -- the root holds the parasite genomes, and the host/contaminant
# filters, the WGS resources and the RNA-seq resources sit beside or beneath them. Each builder owns one
# archive's worth of that tree: it stages its files, checks every copy against the md5 recorded for its
# source, and only then moves them into the root. So a builder can be re-run without disturbing another's
# files, and a half-finished build never lands.
#
# Each builder sets ARCHIVE (core, host_filter, wgs, rnaseq or human) and ROOT, then calls
#   stage_init            make the staging area
#   add SRC DEST          copy SRC to DEST (root-relative); DEST keeps SRC's descriptive name
#   add_bwa_genome F D    F and its .fai/.amb/.ann/.bwt/.pac/.sa into directory D
#   add_mmi F D           F's .mmi into directory D
#   param NAME PATH       a manifest row: this param is served by PATH (root-relative)
#   recorded_md5s ...     md5<TAB>root-relative path lines for sources whose md5 was recorded at build time
#   stage_commit          copy, checksum, compare with the sources, and move into the root
#
# Paths in both the manifest and the checksum list are relative to the ROOT, never to a subdirectory, so
# any resource can name a file any other resource owns -- which is the point of one tree.

log() { echo "[$(date '+%F %T')] $*"; }
die() { echo "$*" >&2; exit 1; }

JOBS=${JOBS:-6}

stage_init() {
  [ -n "${ROOT:-}" ]    || die "ROOT is not set"
  [ -n "${ARCHIVE:-}" ] || die "ARCHIVE is not set"
  STAGE=$ROOT/.building_$ARCHIVE
  rm -rf "$STAGE"
  mkdir -p "$STAGE"
  STAGE=$(cd "$STAGE" && pwd)
  copies=$STAGE/.copies            # source<TAB>root-relative destination
  compress=$STAGE/.compress        # the same, for sources gzipped on the way in
  manifest_rows=$STAGE/.manifest   # param<TAB>path<TAB>archive
  : > "$copies"
  : > "$compress"
  : > "$manifest_rows"
}

add() {
  [ -s "$1" ] || die "missing or empty: $1"
  printf '%s\t%s\n' "$1" "$2" >> "$copies"
}

# gzip SRC into DEST, for a source kept uncompressed where it was built. Verified by decompressing the
# result, so what lands is the source's bytes whatever gzip did.
add_gz() {
  [ -s "$1" ] || die "missing or empty: $1"
  printf '%s\t%s\n' "$1" "$2" >> "$compress"
}

add_dir() {
  local f
  for f in "$1"/*; do [ -e "$f" ] && add "$f" "$2/$(basename "$f")"; done
}

add_bwa_genome() {
  local e
  for e in "" .fai .amb .ann .bwt .pac .sa; do add "$1$e" "$2/$(basename "$1")$e"; done
}

add_mmi() {
  local m=${1%.fasta}.mmi
  add "$m" "$2/$(basename "$m")"
}

param() {
  printf '%s\t%s\t%s\n' "$1" "$2" "$ARCHIVE" >> "$manifest_rows"
}

# md5<TAB>root-relative path for every source whose md5 was recorded when it was built; anything not
# listed is md5'd from the source itself at compare time.
recorded_md5s() { cat > "$STAGE/.recorded"; }

# The same, read from the md5 lists written beside the sources. Entries are matched by the source path --
# the one `add` was given -- so a source that lands under a different name, or in a nested directory, still
# finds its recorded md5. A relative entry is resolved against its own list's directory, since some lists
# record bare names and others absolute paths.
recorded_by_source() {
  awk -v copies="$copies" '
    FILENAME == copies { split($0, a, "\t"); if (a[1] in m) print m[a[1]] "\t" a[2]; next }
    { p = $2; sub(/^\*/, "", p)
      if (p !~ /^\//) { d = FILENAME; sub(/\/[^\/]*$/, "", d); p = d "/" p }
      m[p] = $1 }
  ' "$@" "$copies" > "$STAGE/.recorded"
  log "$ARCHIVE: $(wc -l < "$STAGE/.recorded") of $(wc -l < "$copies") sources have a recorded md5"
}

stage_commit() {
  [ -s "$copies" ] || die "$ARCHIVE: nothing to copy"
  log "$ARCHIVE: copying $(wc -l < "$copies") files"
  cut -f2 "$copies" | xargs -n1 dirname | sort -u | while read -r d; do mkdir -p "$STAGE/$d"; done
  tr '\t' '\n' < "$copies" | (cd "$STAGE" && xargs -d '\n' -n2 -P "$JOBS" cp -L)

  if [ -s "$compress" ]; then
    log "$ARCHIVE: compressing $(wc -l < "$compress") files"
    while IFS=$'\t' read -r src f; do
      mkdir -p "$(dirname "$STAGE/$f")"
      gzip -9nc "$src" > "$STAGE/$f"
      [ "$(gzip -dc "$STAGE/$f" | md5sum)" = "$(md5sum < "$src")" ] || die "$f differs from its source"
    done < "$compress"
  fi
  chmod -R u+w,a+rX "$STAGE"

  log "$ARCHIVE: checksums of the copies"
  # drop the copies from the page cache first, so the md5s are of what is on disk
  (cd "$STAGE" && find . -type f ! -name '.*' -printf '%P\n' | sort > .files
    sync
    xargs -d '\n' -a .files -n1 sh -c 'dd if="$1" iflag=nocache count=0 status=none' _
    xargs -d '\n' -a .files -n1 -P "$JOBS" md5sum | sort -k2 > .md5s
    rm .files)

  log "$ARCHIVE: comparing with the sources"
  [ -f "$STAGE/.recorded" ] || : > "$STAGE/.recorded"
  # FILENAME, not NR==FNR: an empty .recorded would otherwise make the copies themselves look like the
  # recorded list, leaving every file with no source md5 to compare against
  awk -F'\t' -v rec="$STAGE/.recorded" 'FILENAME==rec{r[$2]=1; next} !($2 in r){print $1"\n"$2}' \
      "$STAGE/.recorded" "$copies" \
    | xargs -r -d '\n' -n2 -P "$JOBS" sh -c 'printf "%s\t%s\n" "$(md5sum < "$1" | cut -d" " -f1)" "$2"' _ \
    > "$STAGE/.source_md5s"
  awk 'FILENAME==ARGV[1]{got[$2]=$1; next}
       FILENAME==ARGV[2]{split($0,a,"\t"); want[a[2]]=a[1]; next}
       FILENAME==ARGV[3]{if(!($2 in want)) want[$2]=$1; next}
       {n++; split($0,a,"\t"); p=a[2]; if(got[p]=="" || got[p]!=want[p]){print "does not match its source: "p; bad=1}}
       END{if(bad) exit 1; print n" copies match their sources"}' \
    "$STAGE/.md5s" "$STAGE/.recorded" "$STAGE/.source_md5s" "$copies" || die "$ARCHIVE: a copy does not match its source"

  log "$ARCHIVE: installing into $ROOT"
  mkdir -p "$ROOT/manifests" "$ROOT/checksums"
  cp "$STAGE/.md5s" "$ROOT/checksums/$ARCHIVE.md5"
  { printf 'param\tpath\tarchive\n'; sort "$manifest_rows"; } > "$ROOT/manifests/$ARCHIVE.tsv"
  # move this archive's files in, replacing only its own and leaving every other archive's alone
  (cd "$STAGE" && find . -type f ! -name '.*' -printf '%P\n') | while read -r f; do
    mkdir -p "$ROOT/$(dirname "$f")"
    mv -f "$STAGE/$f" "$ROOT/$f"
  done
  rm -rf "$STAGE"
  write_master_manifest
  log "$ARCHIVE: done ($(wc -l < "$ROOT/checksums/$ARCHIVE.md5") files)"
}

# The root's master manifest: every archive's rows together, so a workflow reads one file and a param that
# belongs to an archive nobody unpacked is still named, with the archive that carries it. Regenerated after
# every stage, so it never lags the manifests it is made of. Two archives claiming one param is a build error.
write_master_manifest() {
  local m=$ROOT/manifest.tsv
  local dup
  # FNR>1 drops each list's own header row; a grep for it would need a literal tab
  dup=$(awk 'FNR > 1 {print $1}' "$ROOT"/manifests/*.tsv | sort | uniq -d)
  [ -z "$dup" ] || die "more than one archive claims: $(echo "$dup" | tr '\n' ' ')"
  { printf 'param\tpath\tarchive\n'
    awk 'FNR > 1' "$ROOT"/manifests/*.tsv | sort
  } > "$m"
  log "manifest.tsv: $(($(wc -l < "$m") - 1)) params from $(ls "$ROOT"/manifests/*.tsv | wc -l) archives"
}
