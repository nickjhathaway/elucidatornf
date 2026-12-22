#!/usr/bin/env bash
# Rebuilds tests/fixtures/ : the smallest inputs a -stub run of the WGS workflows will accept.
#
# Nothing here is real sequence or a real index. A stub writes its declared outputs without
# reading its inputs, so these files only have to exist, be non-empty and be named the way the
# resolvers and the fastq pairing expect. The names are short on purpose - the published package
# calls them allPf_maxcrossmasked-ref1_mycoplasma.fasta and so on, and nothing in a test depends
# on that.
#
# Usage: tests/fixtures/make_fixture.sh   (run from anywhere; writes beside this script)
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
cd "$HERE"

rm -rf fastq resource_dir_stub
mkdir -p fastq resource_dir_stub/host_filter_genomes resource_dir_stub/final_refs

# two samples, so a test sees the per-sample fan-out rather than a single task
for s in samp_a samp_b; do
    for m in 1 2; do
        printf '@%s.1/%s\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n' "$s" "$m" \
            | gzip -n > "fastq/${s}_R${m}.fastq.gz"
    done
done

cd resource_dir_stub

# the two host filter passes: a one-contig fasta, its bwa and minimap2 indexes, and the contig
# list naming what counts as host
for h in host1 host2; do
    printf '>%s_contig\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n' "$h" \
        > "host_filter_genomes/${h}.fasta"
    for e in amb ann bwt pac sa; do
        printf 'not a real bwa %s index\n' "$e" > "host_filter_genomes/${h}.fasta.${e}"
    done
    printf 'not a real minimap2 index\n' > "host_filter_genomes/${h}.mmi"
    printf '%s_contig\n' "$h" > "host_filter_genomes/${h}_contigs.txt"
done

# one species' final reference, for the workflows that map after depletion
printf '>Pf3D7_01_v3\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n' > final_refs/Pf.fasta
for e in amb ann bwt pac sa; do
    printf 'not a real bwa %s index\n' "$e" > "final_refs/Pf.fasta.${e}"
done
# deliberately capitalised: the species lookup ignores case, and a fixture that only ever agreed
# with --species would never show that
printf 'species\tfinal_genome_fasta\nPf\tfinal_refs/Pf.fasta\n' > final_refs.tsv

# the separation genome the species-aware workflow splits a mixed sample against, labelled by
# species the way the real contig_labels.tsv is
mkdir -p separation_genome
printf '>pf_contig\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n>pv_contig\nTGCATGCATGCATGCATGCATGCATGCATGCATGCATGCA\n' \
    > separation_genome/separation.fasta
for e in amb ann bwt pac sa; do
    printf 'not a real bwa %s index\n' "$e" > "separation_genome/separation.fasta.${e}"
done
printf 'pf_contig\tpf\npv_contig\tpv\n' > separation_genome/separation_contig_labels.tsv

# the k-mer database the screen counts against; the workflows check these four names exist
mkdir -p species_kmer_db
printf 'species\tsize\npf\t23000000\npv\t29000000\n' > species_kmer_db/genomeSizes.tsv
printf 'species\tpf\tpv\npf\t1.0\t0.0\npv\t0.0\t1.0\n' > species_kmer_db/matrix.tsv
printf 'not a real k-mer table\n' | gzip -n > species_kmer_db/uniqueKmers.tsv.gz
printf 'not a real k-mer table\n' | gzip -n > species_kmer_db/breadthKmers_core.tsv.gz

{
    printf 'param\tpath\n'
    printf 'wgs_host1_filter_genome_fasta_fnp\thost_filter_genomes/host1.fasta\n'
    printf 'wgs_host1_filter_contigs_fnp\thost_filter_genomes/host1_contigs.txt\n'
    printf 'wgs_host2_filter_genome_fasta_fnp\thost_filter_genomes/host2.fasta\n'
    printf 'wgs_host2_filter_contigs_fnp\thost_filter_genomes/host2_contigs.txt\n'
    printf 'plasmodium_species_table\tfinal_refs.tsv\n'
    printf 'species_separation_genome_fasta_fnp\tseparation_genome/separation.fasta\n'
    printf 'species_separation_contig_labels_fnp\tseparation_genome/separation_contig_labels.tsv\n'
    printf 'species_screen_db_dir\tspecies_kmer_db\n'
} > manifest.tsv

# the resolver reads md5sum.txt to tell a missing index from a missing reference, so every file
# in the directory has to be listed
find . -type f ! -name md5sum.txt | sed 's|^\./||' | sort | while read -r f; do
    printf '%s  %s\n' "$(md5 -q "$f" 2>/dev/null || md5sum "$f" | cut -d' ' -f1)" "$f"
done > md5sum.txt

echo "fixture rebuilt: $(find "$HERE/fastq" "$HERE/resource_dir_stub" -type f | wc -l | tr -d ' ') files, $(du -sh "$HERE" | cut -f1)"
