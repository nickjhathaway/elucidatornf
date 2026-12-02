#!/usr/bin/env python3
"""Tables from one sample's joint salmon quant of the Pf transcripts plus its PathWeaver contigs.

Writes <out_prefix>_{contig_counts,pathweaver_group_counts,domain_counts,set_counts,vsa_gene_counts}.tsv.

Read counts are salmon NumReads (fragments), except kmer_sort_reads, which counts reads (each
mate) as extractByCountingUniqKmersFromSets does. A contig is labelled with a 3D7 gene when its
best alignment to that gene's transcripts reaches --label_min_identity over --label_min_coverage
of the contig and no other gene aligns as well; otherwise it is "ambiguous" (ties) or left blank.
With --ats_bucket, contigs mostly covered by ATS domain hits are counted in one <set>:ATS group
instead of their PathWeaver group, since the conserved ATS joins otherwise unrelated vars.
--ats_regroup also regroups the other contigs: the assembly graph's edges are rebuilt as exact
klen - 1 end overlaps between contigs and, without the ATS contigs, each connected component is a
<set>:r<N> group. domain_counts splits each contig's reads over its domain hits by length.
Standard library only, since the pipeline image has no conda python.
"""

import argparse
import collections
import csv
import gzip
import sys


def open_text(fnp):
    return gzip.open(fnp, "rt") if str(fnp).endswith(".gz") else open(fnp)


def read_quant(fnp):
    """name -> (effective length, TPM, NumReads); extra columns (e.g. sample) are ignored."""
    out = {}
    with open_text(fnp) as fh:
        header = next(fh).rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(header):
                continue
            out[f[idx["Name"]]] = (float(f[idx["EffectiveLength"]]), float(f[idx["TPM"]]), float(f[idx["NumReads"]]))
    return out


def read_contig_key(fnp):
    """name -> dict(set, pathweaver header fields)"""
    out = {}
    with open(fnp) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            header = row["pw_header"]
            meta = {}
            if "[" in header and "]" in header:
                for kv in header.split("[", 1)[1].split("]", 1)[0].split(";"):
                    if "=" in kv:
                        k, v = kv.split("=", 1)
                        meta[k] = v
            out[row["name"]] = {"set": row["set"], "group": meta.get("group", ""),
                                "coverage": meta.get("estimatedPerBaseCoverage", ""), "length": int(row["length"])}
    return out


def read_kmer_sort(fnp):
    """target -> reads, from the last iteration of an extractionCounts table"""
    if not fnp:
        return {}
    with open_text(fnp) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        return {}
    last = "final" if any(r["iteration"] == "final" for r in rows) else "initial"
    return {r["target"]: int(float(r["count"])) for r in rows if r["iteration"] == last}


def read_domains(fnps):
    """contig -> non-overlapping best nhmmscan hits [(start, end, strand, model)] sorted by start"""
    hits = collections.defaultdict(list)
    for fnp in fnps:
        with open(fnp) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                f = line.split()
                a, b = int(f[6]), int(f[7])
                hits[f[2]].append((float(f[13]), min(a, b), max(a, b), f[11], f[0]))
    out = {}
    for contig, hs in hits.items():
        chosen = []
        for score, a, b, strand, model in sorted(hs, reverse=True):
            if all(b < ca or a > cb for _s, ca, cb, _st, _m in chosen):
                chosen.append((score, a, b, strand, model))
        out[contig] = sorted((a, b, strand, model) for _s, a, b, strand, model in chosen)
    return out


def read_labels(fnp, tx_gene, min_identity, min_coverage):
    """contig -> (best gene, identity, coverage, label) from a minimap2 -c PAF of contigs vs 3D7 transcripts"""
    hits = collections.defaultdict(list)
    if fnp:
        with open(fnp) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 12:
                    continue
                qlen, qs, qe, matches, block = int(f[1]), int(f[2]), int(f[3]), int(f[9]), int(f[10])
                nm = next((int(x[5:]) for x in f[12:] if x.startswith("NM:i:")), block - matches)
                identity = 1 - nm / block if block else 0.0
                hits[f[0]].append((matches, identity, (qe - qs) / qlen, tx_gene.get(f[5], f[5])))
    out = {}
    for contig, hs in hits.items():
        hs.sort(reverse=True)
        matches, identity, coverage, gene = hs[0]
        label = ""
        if identity >= min_identity and coverage >= min_coverage:
            rivals = {g for m, i, _c, g in hs if g != gene and m >= matches and i >= identity}
            label = "ambiguous" if rivals else gene
        out[contig] = (gene, identity, coverage, label)
    return out


def covered_fraction(doms, length, prefix):
    """share of the contig covered by domain hits whose model starts with prefix"""
    covered = set()
    for a, b, _st, model in doms:
        if model.startswith(prefix):
            covered.update(range(a, b + 1))
    return len(covered) / length if length else 0.0


def read_fasta(fnp):
    seqs, name = {}, None
    with open_text(fnp) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name is not None:
                seqs[name].append(line.upper())
    return {n: "".join(s) for n, s in seqs.items()}


COMP = str.maketrans("ACGTN", "TGCAN")


def overlap_edges(seqs, min_len=20, max_len=63):
    """PathWeaver graph edges between contigs: exact end overlaps on either strand, at the overlap length
    (klen - 1) most edges share"""
    rc = {n: s.translate(COMP)[::-1] for n, s in seqs.items()}

    def at(olen):
        starts = collections.defaultdict(list)  # a contig's first olen bases, or the reverse complement of its last
        for n, s in seqs.items():
            if len(s) > olen:
                starts[s[:olen]].append(n)
                starts[rc[n][:olen]].append(n)
        edges = set()
        for a, s in seqs.items():
            if len(s) > olen:
                for end in (s[-olen:], rc[a][-olen:]):
                    edges.update(tuple(sorted((a, b))) for b in starts.get(end, []) if b != a)
        return edges
    best = set()
    for olen in range(min_len, max_len + 1):
        edges = at(olen)
        if len(edges) > len(best):
            best = edges
    return best


def components(nodes, edges):
    parent = {n: n for n in nodes}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for a, b in edges:
        parent[find(a)] = find(b)
    members = collections.defaultdict(list)
    for n in nodes:
        members[find(n)].append(n)
    return sorted(sorted(m) for m in members.values())


def write_table(fnp, header, rows):
    with open(fnp, "w") as out:
        out.write("\t".join(header) + "\n")
        for r in rows:
            out.write("\t".join(str(x) for x in r) + "\n")


def fmt(x, digits=3):
    return f"{x:.{digits}f}"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sample", required=True)
    p.add_argument("--sets", required=True, help="comma-separated PathWeaver sets of this sample")
    p.add_argument("--contig_key", required=True, help="name, set, length, pw_header of each contig")
    p.add_argument("--quant", required=True, help="joint quant.sf")
    p.add_argument("--filtered_quant", required=True, help="the pipeline's quant of the same reads")
    p.add_argument("--kmer_sort_counts", default="", help="extractionCounts of the k-mer sort pass")
    p.add_argument("--tx2gene", required=True, help="Pf transcript -> gene")
    p.add_argument("--gene_sets", required=True, help="gene -> set, with a header")
    p.add_argument("--hmm_hits", nargs="*", default=[], help="nhmmscan --tblout files")
    p.add_argument("--paf", default="", help="minimap2 -c PAF of the contigs vs the 3D7 transcripts of the sets")
    p.add_argument("--label_min_identity", type=float, default=0.995)
    p.add_argument("--label_min_coverage", type=float, default=0.9)
    p.add_argument("--ats_bucket", action="store_true",
                   help="count contigs with ATS hits over >= --ats_min_fraction of their length in a <set>:ATS group")
    p.add_argument("--ats_min_fraction", type=float, default=0.5)
    p.add_argument("--ats_model_prefix", default="ATS", help="domain models that mark ATS")
    p.add_argument("--ats_regroup", action="store_true",
                   help="with the ATS contigs bucketed (implies --ats_bucket), regroup the rest by the assembly graph's end overlaps")
    p.add_argument("--contigs", default="", help="the contigs, named as in --contig_key; needed by --ats_regroup")
    p.add_argument("--out_prefix", required=True)
    args = p.parse_args()
    if args.ats_regroup:
        args.ats_bucket = True
        if not args.contigs:
            p.error("--ats_regroup needs --contigs")

    sets = [s for s in args.sets.split(",") if s]
    tx_gene = {}
    with open(args.tx2gene) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2:
                tx_gene[f[0]] = f[1]
    gene_set = {}
    with open(args.gene_sets) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            gene_set[row["gene"]] = row["set"]

    contigs = read_contig_key(args.contig_key)
    joint = read_quant(args.quant)
    filtered = read_quant(args.filtered_quant)
    kmer = read_kmer_sort(args.kmer_sort_counts)
    domains = read_domains(args.hmm_hits)
    labels = read_labels(args.paf, tx_gene, args.label_min_identity, args.label_min_coverage)

    # Pf gene reads in each quant (the filtered quant also holds host transcripts, which are skipped)
    def gene_reads(quant):
        out = collections.defaultdict(float)
        for name, (_el, _tpm, nr) in quant.items():
            if name in tx_gene:
                out[tx_gene[name]] += nr
        return out
    joint_gene, filtered_gene = gene_reads(joint), gene_reads(filtered)

    missing = [n for n in contigs if n not in joint]
    if missing:
        sys.exit(f"{len(missing)} contigs are missing from {args.quant}, e.g. {missing[0]}")

    ats = {n: covered_fraction(domains.get(n, []), c["length"], args.ats_model_prefix) for n, c in contigs.items()}
    count_group_of = {}
    for n, c in contigs.items():
        in_bucket = args.ats_bucket and ats[n] >= args.ats_min_fraction
        count_group_of[n] = f"{c['set']}:ATS" if in_bucket else f"{c['set']}:{c['group']}"
    if args.ats_regroup:
        seqs = read_fasta(args.contigs)
        for s in sets:
            kept = {n: seqs[n] for n, c in contigs.items() if c["set"] == s and not count_group_of[n].endswith(":ATS")}
            for i, members in enumerate(components(list(kept), overlap_edges(kept))):
                for n in members:
                    count_group_of[n] = f"{s}:r{i}"

    contig_rows, groups = [], collections.defaultdict(lambda: {"contigs": 0, "bp": 0, "reads": 0.0, "tpm": 0.0,
                                                                "domains": collections.Counter(), "genes": collections.Counter()})
    domain_totals = collections.defaultdict(lambda: {"contigs": 0, "reads": 0.0, "tpm": 0.0, "contig_reads": 0.0})
    labelled = collections.defaultdict(lambda: [0, 0.0])
    for name in sorted(contigs, key=lambda n: (contigs[n]["set"], n)):
        c = contigs[name]
        el, tpm, nr = joint[name]
        doms = domains.get(name, [])
        gene, identity, coverage, label = labels.get(name, ("", 0.0, 0.0, ""))
        group_id = f"{c['set']}:{c['group']}"
        count_group = count_group_of[name]
        for model in {m for _a, _b, _st, m in doms}:
            d = domain_totals[(c["set"], model)]
            d["contigs"] += 1
            d["contig_reads"] += nr
        for a, b, _st, model in doms:
            share = (b - a + 1) / c["length"] if c["length"] else 0.0
            domain_totals[(c["set"], model)]["reads"] += nr * share
            domain_totals[(c["set"], model)]["tpm"] += tpm * share
        contig_rows.append([args.sample, name, c["set"], group_id, count_group, c["length"], c["coverage"], fmt(el), fmt(nr), fmt(tpm, 4),
                            ";".join(f"{m}{'(-)' if st == '-' else ''}:{a}-{b}" for a, b, st, m in doms), fmt(ats[name]),
                            gene, fmt(identity, 4) if gene else "", fmt(coverage, 4) if gene else "", label])
        g = groups[(c["set"], count_group)]
        g["contigs"] += 1
        g["bp"] += c["length"]
        g["reads"] += nr
        g["tpm"] += tpm
        g["domains"].update(m for _a, _b, _st, m in doms)
        if label:
            g["genes"][label] += 1
        if label and label != "ambiguous":
            labelled[label][0] += 1
            labelled[label][1] += nr

    write_table(f"{args.out_prefix}_contig_counts.tsv",
                ["sample", "contig", "set", "pathweaver_group", "count_group", "length", "pathweaver_coverage", "effective_length",
                 "num_reads", "tpm", "domains", "ats_fraction", "best_3d7_gene", "best_3d7_identity", "best_3d7_contig_coverage", "gene_3d7"],
                contig_rows)

    write_table(f"{args.out_prefix}_pathweaver_group_counts.tsv",
                ["sample", "set", "pathweaver_group", "contigs", "contig_bp", "num_reads", "tpm", "domains", "genes_3d7"],
                [[args.sample, s, gid, g["contigs"], g["bp"], fmt(g["reads"]), fmt(g["tpm"], 4),
                  ";".join(f"{m}:{n}" for m, n in sorted(g["domains"].items(), key=lambda kv: (-kv[1], kv[0]))),
                  ";".join(f"{m}:{n}" for m, n in sorted(g["genes"].items(), key=lambda kv: (-kv[1], kv[0])))]
                 for (s, gid), g in sorted(groups.items(), key=lambda kv: (kv[0][0], -kv[1]["reads"], kv[0][1]))])

    write_table(f"{args.out_prefix}_domain_counts.tsv",
                ["sample", "set", "domain", "contigs", "num_reads", "tpm", "contig_num_reads"],
                [[args.sample, s, m, d["contigs"], fmt(d["reads"]), fmt(d["tpm"], 4), fmt(d["contig_reads"])]
                 for (s, m), d in sorted(domain_totals.items(), key=lambda kv: (kv[0][0], -kv[1]["reads"], kv[0][1]))])

    set_rows = []
    for s in sets:
        set_contigs = [n for n in contigs if contigs[n]["set"] == s]
        contig_reads = sum(joint[n][2] for n in set_contigs)
        j3 = sum(v for g, v in joint_gene.items() if gene_set.get(g) == s)
        lab = [n for n in set_contigs if labels.get(n, ("", 0, 0, ""))[3] not in ("", "ambiguous")]
        set_rows.append([args.sample, s, kmer.get(s, 0),
                         fmt(sum(v for g, v in filtered_gene.items() if gene_set.get(g) == s)),
                         fmt(j3), fmt(contig_reads), fmt(j3 + contig_reads), len(set_contigs),
                         len({contigs[n]["group"] for n in set_contigs}), len(lab), fmt(sum(joint[n][2] for n in lab))])
    write_table(f"{args.out_prefix}_set_counts.tsv",
                ["sample", "set", "kmer_sort_reads", "filtered_3d7_reads", "joint_3d7_reads", "joint_contig_reads",
                 "joint_total_reads", "contigs", "pathweaver_groups", "contigs_3d7_labelled", "contig_reads_3d7_labelled"],
                set_rows)

    write_table(f"{args.out_prefix}_vsa_gene_counts.tsv",
                ["sample", "set", "gene", "filtered_3d7_reads", "joint_3d7_reads", "labelled_contigs",
                 "labelled_contig_reads", "joint_total_reads"],
                [[args.sample, s, g, fmt(filtered_gene.get(g, 0.0)), fmt(joint_gene.get(g, 0.0)), labelled[g][0],
                  fmt(labelled[g][1]), fmt(joint_gene.get(g, 0.0) + labelled[g][1])]
                 for g, s in sorted(gene_set.items(), key=lambda kv: (kv[1], kv[0])) if s in sets])


if __name__ == "__main__":
    main()
