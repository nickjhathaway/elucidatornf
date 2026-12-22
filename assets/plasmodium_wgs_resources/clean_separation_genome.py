#!/usr/bin/env python3
"""Derive the species separation genome from the parasite pan-genome.

Two corrections, both aimed at telomeric repeat, which carries no species information but which
`BamAssignPairsBySpecies` will happily score:

  1. drop contigs matching --drop-pattern. The PkH assembly's archived/unplaced bin
     (`PKNH_00_v2_archived_contig_*`, 139 contigs / 0.41 Mb) is 13.7% telomere heptamer and supplied the
     winning `pk` alignment for 72% of mis-assigned pairs in a held-out Pf read set.
  2. mask telomere-heptamer tracts, GGGTT(T/C)A and its reverse complement, in whatever is left. The
     heptamer is conserved across the genus (36-48% GGGTTCA in every species here) but sits at very
     different densities per assembly -- 9,115 ppm in pk against 667-3,056 elsewhere -- so the richest
     assembly wins pure-repeat reads by curation accident rather than by homology.

A read that is part unique sequence and part heptamer still aligns by its unique anchor, so telomere
healing events stay visible; see docs/design/plasmodium_species_screen.md.

Usage:
  clean_separation_genome.py --in-fasta IN.fasta --in-labels IN_contig_labels.tsv \
      --out-fasta OUT.fasta --out-labels OUT_contig_labels.tsv [--report report.tsv]
"""

import argparse
import re
import sys
from collections import Counter

HEP_F = re.compile(r"GGGTT[TC]A")
HEP_R = re.compile(r"T[GA]AACCC")


def heptamer_bases(seq):
    return 7 * (len(HEP_F.findall(seq)) + len(HEP_R.findall(seq)))


def mask_tracts(seq, window, threshold):
    """N out every window that is at least `threshold` telomere heptamer. Returns (seq, bases_masked)."""
    out = None
    masked = 0
    for i in range(0, len(seq), window):
        chunk = seq[i : i + window]
        if len(chunk) < 20:
            break
        if heptamer_bases(chunk) / len(chunk) >= threshold:
            if out is None:
                out = list(seq)
            for j in range(i, min(i + window, len(seq))):
                out[j] = "N"
            masked += min(window, len(seq) - i)
    return ("".join(out) if out is not None else seq), masked


def read_labels(path):
    labels = {}
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                labels[parts[0]] = parts[1]
    return labels


def fasta_records(path):
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].rstrip("\n")
                chunks = []
            else:
                chunks.append(line.strip().upper())
    if name is not None:
        yield name, "".join(chunks)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in-fasta", required=True)
    ap.add_argument("--in-labels", required=True)
    ap.add_argument("--out-fasta", required=True)
    ap.add_argument("--out-labels", required=True)
    ap.add_argument(
        "--drop-pattern",
        default="^PKNH_00_v2_archived",
        help="contigs whose name matches this regex are left out (default: %(default)s); '' keeps every contig",
    )
    ap.add_argument("--mask-window", type=int, default=100)
    ap.add_argument("--mask-threshold", type=float, default=0.8)
    ap.add_argument("--no-mask", action="store_true", help="drop contigs only, do not mask heptamer tracts")
    ap.add_argument("--report", help="per-species before/after table")
    ap.add_argument("--wrap", type=int, default=0,
                    help="FASTA line width; 0 (the default) writes one line per record, as these references ship")
    args = ap.parse_args()

    labels = read_labels(args.in_labels)
    drop = re.compile(args.drop_pattern) if args.drop_pattern else None

    kept_names = []
    dropped = Counter()
    dropped_bases = Counter()
    before_seq = Counter()
    before_hep = Counter()
    after_seq = Counter()
    after_hep = Counter()
    masked_bases = Counter()
    unlabelled = []

    with open(args.out_fasta, "w") as out:
        for header, seq in fasta_records(args.in_fasta):
            name = header.split()[0]
            species = labels.get(name)
            if species is None:
                unlabelled.append(name)
                species = "?"
            before_seq[species] += len(seq)
            before_hep[species] += heptamer_bases(seq)
            if drop is not None and drop.search(name):
                dropped[species] += 1
                dropped_bases[species] += len(seq)
                continue
            if not args.no_mask:
                seq, n_masked = mask_tracts(seq, args.mask_window, args.mask_threshold)
                masked_bases[species] += n_masked
            kept_names.append(name)
            after_seq[species] += len(seq)
            after_hep[species] += heptamer_bases(seq)
            out.write(">" + header + "\n")
            if args.wrap > 0:
                for i in range(0, len(seq), args.wrap):
                    out.write(seq[i : i + args.wrap] + "\n")
            else:
                out.write(seq + "\n")

    with open(args.out_labels, "w") as out:
        for name in kept_names:
            if name in labels:
                out.write(f"{name}\t{labels[name]}\n")

    if unlabelled:
        print(
            f"warning: {len(unlabelled)} contigs have no row in {args.in_labels}, "
            f"first: {', '.join(unlabelled[:3])}",
            file=sys.stderr,
        )

    header = [
        "species",
        "contigs_dropped",
        "bases_dropped",
        "bases_masked",
        "seq_before",
        "seq_after",
        "hep_ppm_before",
        "hep_ppm_after",
    ]
    rows = []
    for species in sorted(before_seq, key=lambda s: -before_seq[s]):
        rows.append(
            [
                species,
                dropped[species],
                dropped_bases[species],
                masked_bases[species],
                before_seq[species],
                after_seq[species],
                round(1e6 * before_hep[species] / before_seq[species]) if before_seq[species] else 0,
                round(1e6 * after_hep[species] / after_seq[species]) if after_seq[species] else 0,
            ]
        )
    out_report = open(args.report, "w") if args.report else sys.stderr
    print("\t".join(header), file=out_report)
    for row in rows:
        print("\t".join(str(c) for c in row), file=out_report)
    if args.report:
        out_report.close()

    print(
        f"kept {len(kept_names)} contigs, dropped {sum(dropped.values())}, "
        f"masked {sum(masked_bases.values())} bases",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
