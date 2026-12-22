#!/usr/bin/env python3
"""Find and remove host sequence that has been assembled into a Plasmodium reference.

Plasmodium and its vertebrate hosts last shared an ancestor well over a billion years ago. Even the
most conserved genes sit near 70-80% nucleotide identity, so a long, highly identical match to a host
genome is contamination from the blood or the passage animal, not homology. Such a contig is useless
as a parasite reference and actively harmful in a host filter: host reads map to it, are labelled
parasite, and so are never removed.

Two kinds turn up, and they need different treatment:

  drop   a whole contig that is substantially host sequence (>= --drop-fraction of it). These are
         small unplaced contigs; dropping them loses nothing. Their annotation records go too.
  mask   a short host insert inside otherwise genuine sequence, including inside real chromosomes.
         The contig has to stay, so the interval is replaced with N, which keeps every coordinate
         and so leaves the annotation valid.

    scan   --query REF.fasta [...] --host HOST.fasta [...] --out-dir DIR
    apply  --query REF.fasta [...] --out-dir DIR [--gff REF.gff ...] [--suffix _clean]

Scan writes contamination_report.tsv, drop_contigs.txt and mask_regions.bed to --out-dir; apply reads
those back and writes cleaned copies beside the originals (or into --dest). Keeping them apart means
the flagged list can be reviewed, and checked into the package, before anything is rewritten.

Needs minimap2 and samtools on PATH (the workflows' container has both; locally, the run_biotools env).
"""
import argparse, collections, gzip, pathlib, subprocess, sys


def merge(intervals):
    out = []
    for a, b in sorted(intervals):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def read_fai(fasta):
    fai = pathlib.Path(f"{fasta}.fai")
    if not fai.exists():
        subprocess.run(["samtools", "faidx", str(fasta)], check=True)
    return {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai)}


def paf_hits(paf_gz):
    """query -> [(qstart, qend, identity, target)], identity gap-compressed from minimap2's de tag."""
    hits = collections.defaultdict(list)
    with gzip.open(paf_gz, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            de = next((float(t[5:]) for t in f[12:] if t.startswith("de:f:")), None)
            ident = (1.0 - de) if de is not None else (int(f[9]) / int(f[10]) if int(f[10]) else 0.0)
            hits[f[0]].append((int(f[2]), int(f[3]), ident, f[5]))
    return hits


def cmd_scan(args):
    out = pathlib.Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    # one de-duplicated query fasta: the same contig often appears in several shipped files
    lengths, where, first_source = {}, collections.defaultdict(set), {}
    for q in args.query:
        src = pathlib.Path(q).name
        for name, ln in read_fai(q).items():
            where[name].add(src)
            lengths[name] = ln
            first_source.setdefault(name, q)
    by_file = collections.defaultdict(list)
    for name, q in first_source.items():
        by_file[q].append(name)
    combined = out / "all_queries.fasta"
    with open(combined, "w") as fh:
        for q, names in by_file.items():
            lst = out / "names.tmp"
            lst.write_text("\n".join(names) + "\n")
            subprocess.run(["samtools", "faidx", str(q), "-r", str(lst)], stdout=fh, check=True)
            lst.unlink()
    print(f"{len(lengths)} unique contigs, "
          f"{sum(lengths.values())/1e6:.1f} Mb, from {len(args.query)} file(s)", file=sys.stderr)

    hits = collections.defaultdict(list)
    for host in args.host:
        tag = pathlib.Path(host).name.replace(".fasta", "").replace(".fna", "")
        paf = out / f"vs_{tag}.paf.gz"
        if not paf.exists() or args.force:
            print(f"  aligning to {tag}", file=sys.stderr)
            with open(out / f"minimap2_{tag}.log", "w") as log, gzip.open(paf, "wt") as gz:
                p = subprocess.run(["minimap2", "-cx", "asm20", "-t", str(args.threads), "-I", "8G",
                                    str(host), str(combined)], stdout=subprocess.PIPE, stderr=log,
                                   text=True, check=True)
                gz.write(p.stdout)
        for q, v in paf_hits(paf).items():
            hits[q] += [(s, e, i, f"{tag}:{t}") for s, e, i, t in v]

    drops, masks = [], []
    for c, v in hits.items():
        ln = lengths[c]
        bulk = merge([[s, e] for s, e, i, _t in v if i >= args.bulk_identity])
        frac = sum(b - a for a, b in bulk) / ln
        best = max(v, key=lambda x: x[2])
        if frac >= args.drop_fraction:
            drops.append((c, ln, frac, best[2], best[3]))
        else:
            for a, b in merge([[s, e] for s, e, i, _t in v if i >= args.mask_identity]):
                if b - a >= args.mask_min:
                    masks.append((c, a, b, ln, best[2], best[3]))

    (out / "drop_contigs.txt").write_text("".join(f"{c}\n" for c, *_ in sorted(drops)))
    (out / "mask_regions.bed").write_text("".join(f"{c}\t{a}\t{b}\n" for c, a, b, *_ in sorted(masks)))
    with open(out / "contamination_report.tsv", "w") as fh:
        fh.write("contig\tlength\taction\tstart\tend\thost_fraction\tbest_identity\tbest_host_hit\tfiles\n")
        for c, ln, frac, ident, hit in sorted(drops):
            fh.write(f"{c}\t{ln}\tdrop\t\t\t{frac:.4f}\t{ident:.4f}\t{hit}\t{';'.join(sorted(where[c]))}\n")
        for c, a, b, ln, ident, hit in sorted(masks):
            fh.write(f"{c}\t{ln}\tmask\t{a}\t{b}\t\t{ident:.4f}\t{hit}\t{';'.join(sorted(where[c]))}\n")

    print(f"drop: {len(drops)} contigs, {sum(r[1] for r in drops):,} bp")
    print(f"mask: {len(masks)} intervals, {sum(b - a for _c, a, b, *_ in masks):,} bp "
          f"in {len({r[0] for r in masks})} contigs")
    longest = sorted(drops, key=lambda r: -r[1])[:3]
    if longest:
        print("longest contigs to drop (none should be a real chromosome):")
        for c, ln, frac, ident, _hit in longest:
            print(f"  {c:<44}{ln:>9} bp  {frac:>5.0%} host  {ident:>6.1%}")
    return 0


def cmd_apply(args):
    out = pathlib.Path(args.out_dir)
    drop = {l.strip() for l in open(out / "drop_contigs.txt") if l.strip()}
    masks = collections.defaultdict(list)
    for line in open(out / "mask_regions.bed"):
        c, a, b = line.split("\t")[:3]
        masks[c].append((int(a), int(b)))

    for q in args.query:
        src = pathlib.Path(q)
        dest = pathlib.Path(args.dest or src.parent) / f"{src.stem}{args.suffix}{src.suffix}"
        kept = dropped = masked_bp = 0
        with open(src) as fh, open(dest, "w") as outfh:
            name, buf = None, []

            def flush():
                nonlocal kept, dropped, masked_bp
                if name is None:
                    return
                if name in drop:
                    dropped += 1
                    return
                seq = "".join(buf)
                for a, b in merge([list(x) for x in masks.get(name, [])]):
                    a, b = max(0, a), min(len(seq), b)
                    if b > a:
                        seq = seq[:a] + ("N" * (b - a)) + seq[b:]
                        masked_bp += b - a
                # one line per record, as these references are shipped: wrapping would add
                # millions of newlines that nothing downstream needs
                outfh.write(f">{header}\n{seq}\n")
                kept += 1

            header = None
            for line in fh:
                if line.startswith(">"):
                    flush()
                    header = line[1:].rstrip("\n")
                    name = header.split()[0]
                    buf = []
                else:
                    buf.append(line.strip())
            flush()
        print(f"{src.name}: kept {kept}, dropped {dropped}, masked {masked_bp:,} bp -> {dest}")
        # indexing is a convenience, not part of the cleaning: a missing samtools must not lose the
        # annotation pass that runs after this loop
        try:
            subprocess.run(["samtools", "faidx", str(dest)], check=True)
        except (FileNotFoundError, subprocess.CalledProcessError) as exc:
            print(f"  could not index {dest.name} ({exc}); run samtools faidx on it later", file=sys.stderr)

    for g in args.gff:
        src = pathlib.Path(g)
        dest = pathlib.Path(args.dest or src.parent) / f"{src.stem}{args.suffix}{src.suffix}"
        kept = removed = 0
        opener = gzip.open if src.suffix == ".gz" else open
        with opener(src, "rt") as fh, open(dest, "w") as outfh:
            for line in fh:
                if line.startswith("#"):
                    # a ##sequence-region line for a dropped contig goes with it
                    parts = line.split()
                    if len(parts) >= 2 and parts[0] == "##sequence-region" and parts[1] in drop:
                        removed += 1
                        continue
                    outfh.write(line)
                    continue
                if line.split("\t", 1)[0] in drop:
                    removed += 1
                    continue
                outfh.write(line)
                kept += 1
        print(f"{src.name}: kept {kept} records, removed {removed} -> {dest}")
    return 0


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="mode", required=True)

    s = sub.add_parser("scan", help="align references to host genomes and flag contamination")
    s.add_argument("--query", nargs="+", required=True, help="Plasmodium reference fasta(s)")
    s.add_argument("--host", nargs="+", required=True, help="host genome fasta(s): human, passage animals")
    s.add_argument("--out-dir", required=True)
    s.add_argument("--threads", type=int, default=16)
    s.add_argument("--drop-fraction", type=float, default=0.30,
                   help="drop a contig when at least this fraction of it is host sequence (default 0.30)")
    s.add_argument("--bulk-identity", type=float, default=0.80,
                   help="identity floor for the drop rule (default 0.80, catches passage-animal sequence)")
    s.add_argument("--mask-identity", type=float, default=0.95,
                   help="identity floor for masking an insert (default 0.95)")
    s.add_argument("--mask-min", type=int, default=200,
                   help="shortest insert to mask, bp (default 200)")
    s.add_argument("--force", action="store_true", help="realign even if a PAF is already there")
    s.set_defaults(func=cmd_scan)

    a = sub.add_parser("apply", help="write cleaned fasta and annotation using a scan's output")
    a.add_argument("--query", nargs="+", required=True)
    a.add_argument("--gff", nargs="*", default=[], help="annotation to filter alongside")
    a.add_argument("--out-dir", required=True, help="the scan's output directory")
    a.add_argument("--dest", help="where to write (default: beside each input)")
    a.add_argument("--suffix", default="_clean")
    a.set_defaults(func=cmd_apply)

    args = p.parse_args()
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
