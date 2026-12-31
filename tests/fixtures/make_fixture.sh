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

rm -rf fastq fastq_lanes fastq_unreadable resource_dir_stub resource_dir_wgs_archive_only resource_dir_files_gone
mkdir -p fastq fastq_lanes fastq_unreadable resource_dir_stub/host_filter_genomes resource_dir_stub/genomes

# two samples, so a test sees the per-sample fan-out rather than a single task
for s in samp_a samp_b; do
    for m in 1 2; do
        printf '@%s.1/%s\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n' "$s" "$m" \
            | gzip -n > "fastq/${s}_R${m}.fastq.gz"
    done
done

# a second input dir for --wgs_merge_same_sample_inputs: one library split over two lanes, written the
# way bcl-convert does (a different sample index per lane), beside a sample that has the one pair, so a
# test covers both branches of the grouping at once
for m in 1 2; do
    printf '@samp_a.1/%s\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n' "$m" \
        | gzip -n > "fastq_lanes/samp_a_R${m}.fastq.gz"
done
for lane in S1_L001 S3_L002; do
    for m in 1 2; do
        printf '@samp_c.%s/%s\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n' "$lane" "$m" \
            | gzip -n > "fastq_lanes/samp_c_${lane}_R${m}_001.fastq.gz"
    done
done

# a readable sample beside one whose files are cut short, which FASTP_TRIM's stub fails on as fastp would
for m in 1 2; do
    cp "fastq/samp_a_R${m}.fastq.gz" fastq_unreadable/
    head -c 30 "fastq/samp_b_R${m}.fastq.gz" > "fastq_unreadable/samp_bad_R${m}.fastq.gz"
done
echo samp_bad > fastq_unreadable/only_samp_bad.txt

cd resource_dir_stub

# The stub has the shape of a real reference tree: one root that several archives fill, with the shared
# host and contaminant filters at the top, the WGS-only resources under wgs_resources/, a master
# manifest.tsv of param<TAB>path<TAB>archive, and a checksum list per archive. The resolvers read nothing
# by an expected filename, so these names are deliberately not the real ones.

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

# one species' final reference. It lives in genomes/ with every other genome, and only its bwa indexes
# belong to the wgs archive -- in the real tree the six final references are the core archive's genomes,
# byte for byte, so a second copy of them was dropped.
printf '>Pf3D7_01_v3\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n' > genomes/Pf.fasta
for e in amb ann bwt pac sa; do
    printf 'not a real bwa %s index\n' "$e" > "genomes/Pf.fasta.${e}"
done
# deliberately capitalised: the species lookup ignores case, and a fixture that only ever agreed
# with --species would never show that. The path is relative to the table, which sits a level down.
mkdir -p wgs_resources
printf 'species\tfinal_genome_fasta\nPf\t../genomes/Pf.fasta\n' > wgs_resources/final_refs.tsv

# the contaminant filter, and the residual-host filter genome with its parasite/host labels
mkdir -p contam_filter host_residual_filter
printf '>pf_contig\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n>myco_contig\nTTGCATTGCATTGCATTGCATTGCATTGCATTGCATTGCA\n' \
    > contam_filter/contam.fasta
printf 'myco_contig\n' > contam_filter/contam_contigs.txt
printf 'not a real minimap2 index\n' > contam_filter/contam.mmi
printf '>pf_contig\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n>host_contig\nGGCATGGCATGGCATGGCATGGCATGGCATGGCATGGCAT\n' \
    > host_residual_filter/host_residual.fasta
printf 'pf_contig\tparasite\nhost_contig\thost\n' > host_residual_filter/host_residual_contig_labels.tsv
for g in contam_filter/contam host_residual_filter/host_residual; do
    for e in amb ann bwt pac sa; do
        printf 'not a real bwa %s index\n' "$e" > "${g}.fasta.${e}"
    done
done

# the separation genome the species-aware workflow splits a mixed sample against, labelled by
# species the way the real contig_labels.tsv is
mkdir -p wgs_resources/separation_genome
printf '>pf_contig\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n>pv_contig\nTGCATGCATGCATGCATGCATGCATGCATGCATGCATGCA\n' \
    > wgs_resources/separation_genome/separation.fasta
for e in amb ann bwt pac sa; do
    printf 'not a real bwa %s index\n' "$e" > "wgs_resources/separation_genome/separation.fasta.${e}"
done
printf 'pf_contig\tpf\npv_contig\tpv\n' > wgs_resources/separation_genome/separation_contig_labels.tsv

# the k-mer database the screen counts against; the workflows check these four names exist
mkdir -p wgs_resources/species_kmer_db
printf 'species\tsize\npf\t23000000\npv\t29000000\n' > wgs_resources/species_kmer_db/genomeSizes.tsv
printf 'species\tpf\tpv\npf\t1.0\t0.0\npv\t0.0\t1.0\n' > wgs_resources/species_kmer_db/matrix.tsv
printf 'not a real k-mer table\n' | gzip -n > wgs_resources/species_kmer_db/uniqueKmers.tsv.gz
printf 'not a real k-mer table\n' | gzip -n > wgs_resources/species_kmer_db/breadthKmers_core.tsv.gz

# one manifest per archive, and the master the resolvers read. The residual filter is built after
# download rather than shipped, so its rows name host_filter, the archive its halves come from.
mkdir -p manifests checksums
{
    printf 'param\tpath\tarchive\n'
    printf 'wgs_host1_filter_genome_fasta_fnp\thost_filter_genomes/host1.fasta\thost_filter\n'
    printf 'wgs_host1_filter_contigs_fnp\thost_filter_genomes/host1_contigs.txt\thost_filter\n'
    printf 'wgs_host2_filter_genome_fasta_fnp\thost_filter_genomes/host2.fasta\thost_filter\n'
    printf 'wgs_host2_filter_contigs_fnp\thost_filter_genomes/host2_contigs.txt\thost_filter\n'
    printf 'wgs_contam_filter_genome_fasta_fnp\tcontam_filter/contam.fasta\thost_filter\n'
    printf 'wgs_contam_filter_contigs_fnp\tcontam_filter/contam_contigs.txt\thost_filter\n'
    printf 'wgs_host_residual_filter_genome_fasta_fnp\thost_residual_filter/host_residual.fasta\thost_filter\n'
    printf 'wgs_host_residual_filter_contig_labels_fnp\thost_residual_filter/host_residual_contig_labels.tsv\thost_filter\n'
} > manifests/host_filter.tsv
{
    printf 'param\tpath\tarchive\n'
    printf 'plasmodium_species_table\twgs_resources/final_refs.tsv\twgs\n'
    printf 'species_separation_genome_fasta_fnp\twgs_resources/separation_genome/separation.fasta\twgs\n'
    printf 'species_separation_contig_labels_fnp\twgs_resources/separation_genome/separation_contig_labels.tsv\twgs\n'
    printf 'species_screen_db_dir\twgs_resources/species_kmer_db\twgs\n'
} > manifests/wgs.tsv
{ printf 'param\tpath\tarchive\n'; awk 'FNR > 1' manifests/*.tsv | sort; } > manifest.tsv

# the per-archive checksum lists of the real tree: every file an archive carries, in its own list
md5_of() { md5 -q "$1" 2>/dev/null || md5sum "$1" | cut -d' ' -f1; }
list_archive() { # archive, then the directories and files it owns
    local a=$1; shift
    find "$@" -type f | sed 's|^\./||' | sort | while read -r f; do
        printf '%s  %s\n' "$(md5_of "$f")" "$f"
    done > "checksums/$a.md5"
}
list_archive core genomes/Pf.fasta
list_archive host_filter host_filter_genomes contam_filter host_residual_filter
list_archive wgs wgs_resources genomes/Pf.fasta.amb genomes/Pf.fasta.ann genomes/Pf.fasta.bwt genomes/Pf.fasta.pac genomes/Pf.fasta.sa

# a tree where only the wgs archive was unpacked, so its manifest has no rows for the others: enough for
# the species screen, and what a host filter run has to name the missing archive for
cd ..
mkdir -p resource_dir_wgs_archive_only/{manifests,checksums}
cp -R resource_dir_stub/wgs_resources resource_dir_wgs_archive_only/
cp resource_dir_stub/manifests/wgs.tsv resource_dir_wgs_archive_only/manifests/
cp resource_dir_stub/checksums/wgs.md5 resource_dir_wgs_archive_only/checksums/
cp resource_dir_stub/manifests/wgs.tsv resource_dir_wgs_archive_only/manifest.tsv

# a tree whose manifest lists files that are gone, from an archive under a name the pipeline's own list doesn't have
mkdir -p resource_dir_files_gone
{
    printf 'param\tpath\tarchive\n'
    printf 'wgs_host_residual_filter_genome_fasta_fnp\thost_residual_filter/host_residual.fasta\trenamed_residual\n'
    printf 'wgs_host_residual_filter_contig_labels_fnp\thost_residual_filter/host_residual_contig_labels.tsv\trenamed_residual\n'
    printf 'multigene_kmer_sets_dir\tkmer_sets/elsewhere\tmultigene\n'
} > resource_dir_files_gone/manifest.tsv

echo "fixture rebuilt: $(find "$HERE/fastq" "$HERE/resource_dir_stub" -type f | wc -l | tr -d ' ') files, $(du -sh "$HERE" | cut -f1)"
