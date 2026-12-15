#!/usr/bin/env bash
# Write <dir>/cache_outputs.tsv: every file under <dir> (relative path<TAB>size in bytes), then a
# "#files<TAB>N" line, so a reader can tell a complete listing from a truncated one.
# The cache sidecars themselves (cache_key.json*, cache_outputs.tsv*) are not listed.
set -euo pipefail
dir="$1"
cd "$dir"
tmp=cache_outputs.tsv.tmp
rm -f "$tmp"
find . -type f ! -name 'cache_key.json*' ! -name 'cache_outputs.tsv*' | sed 's|^\./||' | LC_ALL=C sort |
    while IFS= read -r f; do
        printf '%s\t%s\n' "$f" "$(wc -c < "$f" | tr -d ' ')"
    done > "$tmp"
printf '#files\t%s\n' "$(wc -l < "$tmp" | tr -d ' ')" >> "$tmp"
mv -f "$tmp" cache_outputs.tsv
