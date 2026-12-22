#!/usr/bin/env python3
"""Re-orient Plasmodium organelle contigs onto a common origin and strand.

Mitochondrion and apicoplast assemblies differ between species in both where they start and
which strand they are stored on, which makes cross-species comparison of organelle loci
(primer placement, shared regions) needlessly awkward. This rewrites each organelle so it
begins at the position homologous to the Pf3D7 origin, on the same strand, leaving Pf3D7
itself untouched as the reference.

Origins come from a table (see origins.tsv) with columns genome, contig, organelle, rc, origin:
`rc` reverse-complements first, then the sequence is rotated so 1-based `origin` becomes
position 1. The GFF is transformed to match.

Rotation and reverse-complement both preserve every base, so the checks here are strict:
length, base composition and a round-trip back to the original must all hold, and a feature
that would straddle the new origin aborts the run rather than being silently split.
"""
import argparse
import collections
import csv
import pathlib
import sys

COMP = str.maketrans("ACGTacgtNnRrYyKkMmSsWwBbVvDdHh", "TGCAtgcaNnYyRrMmKkSsWwVvBbHhDd")
FEATURE_COLS = 9


def read_fasta(path):
    """Yield (name, description, sequence) preserving the defline exactly."""
    name = desc = None
    chunks = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, desc, "".join(chunks)
                head = line[1:].rstrip("\n")
                name, _, desc = head.partition(" ")
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, desc, "".join(chunks)


def write_fasta(path, records):
    """One line per record, matching how these references are shipped.

    Wrapping would add millions of newlines to no purpose: nothing downstream reads these by eye,
    and samtools/bwa/minimap2 are indifferent to line length.
    """
    with open(path, "w") as fh:
        for name, desc, seq in records:
            fh.write(f">{name} {desc}\n" if desc else f">{name}\n")
            fh.write(seq + "\n")


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def rotate(seq, k):
    return seq[k:] + seq[:k]


def transform_seq(seq, rc, origin):
    """Reverse-complement if asked, then rotate so 1-based `origin` becomes position 1."""
    if rc:
        seq = revcomp(seq)
    return rotate(seq, origin - 1)


def map_interval(start, end, strand, length, rc, origin):
    """Map a 1-based inclusive interval through the same transform as the sequence.

    A feature covering the whole contig (an assembly's own `contig` record) stays 1..length:
    rotating it would otherwise look like a straddle, and its strand carries no meaning.
    """
    if start == 1 and end == length:
        return start, end, strand
    if rc:
        start, end = length - end + 1, length - start + 1
        if strand == "+":
            strand = "-"
        elif strand == "-":
            strand = "+"
    k = origin - 1
    new_start = (start - 1 - k) % length + 1
    new_end = (end - 1 - k) % length + 1
    return new_start, new_end, strand


def check_roundtrip(original, new, rc, origin):
    """Undo the transform and require the original back, byte for byte."""
    back = rotate(new, len(new) - (origin - 1))
    if rc:
        back = revcomp(back)
    return back == original


def composition(seq):
    return collections.Counter(seq.upper())


def load_origins(path):
    out = {}
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            out.setdefault(row["genome"], {})[row["contig"]] = {
                "organelle": row["organelle"],
                "rc": row["rc"] == "1",
                "origin": int(row["origin"]),
            }
    return out


def plan_genome(genome, spec, fasta, gff):
    """Report what would change, and whether any feature straddles the new origin."""
    lengths = {}
    for name, _desc, seq in read_fasta(fasta):
        if name in spec:
            lengths[name] = len(seq)
    problems = []
    rows = []
    for contig, s in spec.items():
        if contig not in lengths:
            problems.append(f"{genome}: {contig} not in {fasta.name}")
            continue
        L = lengths[contig]
        if not 1 <= s["origin"] <= L:
            problems.append(f"{genome}: {contig} origin {s['origin']} outside 1..{L}")
            continue
        split = []
        if gff and gff.exists():
            with open(gff) as fh:
                for line in fh:
                    if line.startswith("#"):
                        continue
                    f = line.rstrip("\n").split("\t")
                    if len(f) < FEATURE_COLS or f[0] != contig:
                        continue
                    ns, ne, _ = map_interval(int(f[3]), int(f[4]), f[6], L, s["rc"], s["origin"])
                    if ns > ne:
                        split.append(f"{f[2]} {f[3]}-{f[4]}")
        rows.append((contig, s["organelle"], L, s["rc"], s["origin"], len(split)))
        if split:
            problems.append(
                f"{genome}: {contig} origin {s['origin']} would split {len(split)} feature(s): "
                + "; ".join(split[:3])
            )
    return rows, problems


def apply_genome(genome, spec, fasta, gff, dest):
    dest.mkdir(parents=True, exist_ok=True)
    records = list(read_fasta(fasta))
    lengths = {n: len(s) for n, _d, s in records}
    out = []
    for name, desc, seq in records:
        if name not in spec:
            out.append((name, desc, seq))
            continue
        s = spec[name]
        new = transform_seq(seq, s["rc"], s["origin"])
        # nothing may be lost or doubled: length, composition and a full round-trip
        assert len(new) == len(seq), f"{name}: length changed {len(seq)} -> {len(new)}"
        exp = composition(revcomp(seq) if s["rc"] else seq)
        assert composition(new) == exp, f"{name}: base composition changed"
        assert check_roundtrip(seq, new, s["rc"], s["origin"]), f"{name}: round-trip failed"
        out.append((name, desc, new))
        print(f"  {name}: {'revcomp + ' if s['rc'] else ''}origin {s['origin']} -> 1  "
              f"({len(seq)} bp, verified)")
    fdest = dest / fasta.name
    write_fasta(fdest, out)

    if gff and gff.exists():
        kept = moved = 0
        lines = []
        with open(gff) as fh:
            for line in fh:
                if line.startswith("#"):
                    lines.append(line)
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < FEATURE_COLS or f[0] not in spec:
                    lines.append(line)
                    kept += 1
                    continue
                s = spec[f[0]]
                L = lengths[f[0]]
                ns, ne, strand = map_interval(int(f[3]), int(f[4]), f[6], L, s["rc"], s["origin"])
                assert ns <= ne, f"{f[0]}: feature {f[3]}-{f[4]} straddles the new origin"
                f[3], f[4], f[6] = str(ns), str(ne), strand
                lines.append("\t".join(f) + "\n")
                moved += 1
        gdest = dest / gff.name
        gdest.write_text("".join(lines))
        print(f"  {gff.name}: {moved} records moved, {kept} untouched")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["plan", "apply"])
    ap.add_argument("--origins", required=True, type=pathlib.Path)
    ap.add_argument("--genomes-dir", required=True, type=pathlib.Path)
    ap.add_argument("--gff-dir", type=pathlib.Path)
    ap.add_argument("--dest", type=pathlib.Path)
    a = ap.parse_args()

    origins = load_origins(a.origins)
    if a.mode == "apply" and not a.dest:
        ap.error("--dest is required for apply")

    problems = []
    for genome, spec in sorted(origins.items()):
        fasta = a.genomes_dir / f"{genome}.fasta"
        gff = (a.gff_dir / f"{genome}.gff") if a.gff_dir else None
        if not fasta.exists():
            problems.append(f"{genome}: {fasta} missing")
            continue
        if a.mode == "plan":
            rows, probs = plan_genome(genome, spec, fasta, gff)
            problems += probs
            for contig, org, L, rc, origin, nsplit in rows:
                print(f"  {genome:<10} {contig:<18} {org:<5} {L:>7} bp  "
                      f"{'revcomp ' if rc else '        '}origin {origin:>6}  "
                      f"{'SPLITS ' + str(nsplit) if nsplit else 'clean'}")
        else:
            print(f"{genome}:")
            apply_genome(genome, spec, fasta, gff, a.dest)

    if problems:
        print("\nproblems:", file=sys.stderr)
        for p in problems:
            print(f"  {p}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
