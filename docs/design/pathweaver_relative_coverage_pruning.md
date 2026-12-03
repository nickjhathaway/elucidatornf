# PathWeaver: coverage-relative pruning for mixed-depth inputs

Status: design, nothing implemented. Written 2026-11-29 from the per-group re-optimization prototype
(scratch `pw_reopt/`, results summarized below). Code references are PathWeaver `develop` at `fd5ff14`.

## Goal and scope

- **The end goal is better VSA quants from RNA-seq** (var, rifin, stevor), each of which has a
  dominant transcript. This pruning change is the first step: clean assemblies of the dominant
  transcript without losing the minor ones. The second step is a read-supported group assignment
  for the joint salmon quant and `group=`-level counts (see the last open question).
- **Primarily an RNA-seq option.** sWGA field samples showed little depth spread, so this is opt-in
  rather than a default. The other case that needs it is a mixed infection with one dominant strain.
- **In both cases the hard requirement is to not remove real sequence:** minor transcripts, and
  minor strains.

## Problem

PathWeaver picks one k-mer occurrence cutoff (`kcut`) per sample and applies it everywhere. Var
RNA-seq mixes a dominant var at 300-800x with other vars at 3-30x, and sWGA has milder spreads of the
same kind. No single cutoff fits:

- **Low kcut (2-3), which the optimizer picks because it keeps the most input:** the deep var's error
  k-mers (seen 5-20 times at 500x) survive, so the deep var's graph is full of error branches and
  fragments. ERR3196800: the dominant var PF3D7_0712600 came out in 46 contigs.
- **High kcut (18 in the per-group run of the same reads):** the deep var assembles cleanly, but the
  low-expression vars that share the group lose their k-mers.

## What the prototype showed

The prototype bins reads to the global groups, re-runs PathWeaver per group (which lets the optimizer
choose a kcut per group), and merges. It ran on 24 3D7 RNA-seq samples (PRJEB31535, with truth), 6
field RNA-seq samples (PRJNA679547) and 24 immrse sWGA var extractions. Sequence loss is measured with
exact 21-mers. 3D7 results:

| Acceptance rule | N50 | best single contig / var gene | genes losing > 5% of k-mers (samples) |
|---|---|---|---|
| global | 351 | 0.41 | - |
| fewer dead ends only | 403 | 0.47 | 108 (18) |
| keep 99% of the group's mapped reads | 393 | 0.46 | 23 (10) |
| keep 98% of the group's k-mers | 356 | 0.42 | 0 |
| replace, then add back uncovered stretches >= 30 bp | 403 | 0.49 | 28 (14) |

- **No rule gets the contiguity without the loss.** Adding back every uncovered stretch, at any
  length, removes the losses, but the stretches are short. They are paralog-specific bases that the
  high-kcut run folded into the dominant var's path, and adding them back as fragments raised dead
  ends from 423 to 700 in ERR3196821.
- **One cutoff per group is still one cutoff per mix of depths.** The largest groups join several vars
  through shared conserved k-mers.
- **The gain tracks depth spread:** large for RNA-seq with a dominant var, small for sWGA and for
  field samples with low spread.

So binning reads and re-assembling is the wrong level. The cutoff has to depend on local coverage,
inside one graph.

## Where the absolute cutoff is used

Everything below keys off `KmerPathwayGraphDev::occurenceCutOff_`, set per kcut iteration in
`PathFinders_dev.cpp:671`:

| Step | Where | Rule today |
|---|---|---|
| node pruning | `KmerPathwayGraphDev.cpp:1142` `turnOffNodesBelowCutOff` | node `cnt_ <= kcut` off |
| edge pruning | `KmerPathwayGraphDev.cpp:1152` `turnOffEdgesBelowCutOff` | edge `cnt_ <= kcut` off |
| read-threading breaks | `KmerPathwayGraphDev.cpp:120` `breakSingleHeadSingleTailNodesLowCoverage`, and the same test inside `collapseSingleLinkedPaths` (`:946`) | split, or don't join, when reads passing through `<= kcut` |
| disentangle | `KmerPathwayGraphDev_disentangleInternalNodes.cpp:60, 568, 718-724` (and the edge-count twin at `:1819`) | connector and tail support `> kcut` |
| short tips | `KmerPathwayGraphDev.cpp:1271` `removeShortTips` | length only with `--trimAllShortTips` (tipCutOff = max); otherwise read count `< max(0.4 * nodeCountForAutoCutOff, kcut + 2)` |
| bubbles | `KmerPathwayGraphDev_collapseBubbles.cpp:195` `collapseBubbleNodesWithError` | already relative: arm coverage ratio `>= freqMultiCutOff`, arms within 20 bp of each other |

Bubble collapse is the model to follow: it compares an arm with its sibling, not with a global number.

## Design: relative pruning of error-sized structures

The key distinction is not coverage alone. At a junction where a 5x var leaves a shared 500x
segment, its branch is 1% of its sibling, the same ratio as a sequencing error. What separates them is
**shape**:

- an error makes a short structure: a tip of at most about k bp, or a bubble whose arms rejoin within
  about k + 1 bp;
- a paralog divergence makes a long branch.

So relative pruning applies only to short structures, and everything long stays under the existing
low absolute cutoff.

### 1. Relative branch pruning (new): `turnOffLowRelativeBranches(ratio, maxBranchLen)`

At every node with more than one on tail edge (and, mirrored, head edge), let `maxSib` be the largest
sibling edge `cnt_`. Turn off a branch edge when:

- `edge.cnt_ < ratio * maxSib`, and
- the branch is error-sized: following it, it dead-ends or rejoins a sibling's path within
  `maxBranchLen` bp (default `2 * klen_`).

Run it on `firstGraph` right after the absolute `turnOffEdgesBelowCutOff` / `removeOffEdges`
(`PathFinders_dev.cpp:678-679`), then `removeOffNodes` to drop orphaned nodes. The walk is bounded by
`maxBranchLen`, so the cost is linear in the number of branch points.

This is MEGAHIT's local low-depth pruning (`--low-local-ratio`, default 0.2), restricted to
error-sized branches. The restriction protects low-expression paralogs, which MEGAHIT doesn't need to
care about.

### 2. Relative tips (extend `removeShortTips`)

For a short tip (`k_.size() - klen_ < shortNumber`), also require `tip support < ratio * support of
the node it hangs off`. This only matters without `--trimAllShortTips`, which currently removes every
short tip whatever its coverage. With relative tips on, `trimAllShortTips` could become the fallback
rather than the default.

### 3. Relative read-support thresholds (`breakSingleHeadSingleTailNodesLowCoverage`, disentangle)

Replace `x <= occurenceCutOff_` with `x <= max(occurenceCutOff_, ratio * flow)`. Here `flow` is the
number of reads entering the node: `min(entering, leaving)` for the break test, and the node's total
entering reads for the disentangle connector and tail tests. At 500x this stops a handful of chimeric
or error reads from holding two paths together. At 5x it reduces to today's rule.

### 4. Optimizer

Leave the search as it is: klen x kcut x shortTip, scored on global dead ends with
`percentOfInputUsed_ > 0.95`. With relative pruning on, the deep var no longer needs a high kcut to
be clean, so the optimizer's existing preference for the lowest kcut stops trading the deep var
against the shallow ones.

`ratio` is a new parameter (`--relativePruneRatio`, off by default). Start fixed at about 0.05-0.1,
since per-base error rates put error branches at about 1-3% of their sibling. Add it to the search
only if a fixed value turns out not to work across datasets.

## Validation plan

Reuse the prototype harness (`pw_reopt/rules_cmp.py`, `truth_kmers.py`) and the same 54 samples:

- **3D7 RNA-seq:** run vars, rifins and stevors; all three have a dominant transcript.
  - the best-contig score should approach the 0.49 of the add-back rule;
  - genes losing sequence should stay near 0, like the containment rule;
  - check the dominant var PF3D7_0712600 directly: it is 46 contigs in ERR3196800 today, and the
    target is 1-2.
- **Field RNA-seq and sWGA:** no regression in sequence kept (≥ 0.999 of global 21-mers) or in reads
  mapping back. N50 should not fall.
- **Lab strains 7G8, DD2, GB4 and HB3 (njh, sWGA, so some depth spread is possible):** these test that pruning doesn't create false
  assemblies, using the strains' genome assemblies as truth. Inputs:
  - `/tank/cauldron/data/plasmodium/falciparum/ucsf/all_samples/extractionByKmerSets/<strain>c_kept_extraction_onfiltering`;
  - BAMs in `.../all_samples/bams/<strain>c.sorted.bam`;
  - genomes in `/tank/data/genomes/plasmodium/genomes/pf/genomes/Pf<strain>.fasta`.

  Metrics:
  - **precision:** contigs or contig segments that don't align to the strain's genome at ≥ 99%
    identity, which flags chimeras and false joins;
  - **recall:** the strain's vars recovered.

  Caveats:
  - The extractions predate the strand-bias correction, so re-extracting would help, but they are
    usable as they are.
  - Lab strains drift in culture, especially in subtelomeres, so a mismatch near a chromosome end is
    weaker evidence of a false assembly than one in a central var.
- **Strain mixtures (minor-strain sensitivity):** controlled mixtures with known proportions, from
  `pfdata/metadata/mixtureInfo` (local `~/Documents/tank/...`, njh `/tank/...`). BAMs are in njh
  `/tank/data/plasmodium/falciparum/pfdata/bams`.
  - `allControlMixtures.tab.txt` gives MixName → strain → relative_abundance.
  - `*SampNameToMixName.tab.txt` maps samples to mixes.
  - `metaForControlsBenching.tab.txt` marks the 43 sWGA samples (`region` = SWGA).

  Most useful mixes:
  - the HB3/7G8 series from 1:99 to 99:1;
  - 3D7/DD2 from 10:90 to 90:10;
  - the 3-strain DD2/HB3/7G8 mixes and the COI 3/5/7 sets.

  Every component strain has a genome assembly, so the metrics are:
  - recall of each strain's vars and rifins/stevors as a function of its abundance;
  - false contigs that match none of the components.

  Pass condition: minor-strain recall doesn't drop compared with today at any abundance.
- **Ratio sweep:** run 0.02 / 0.05 / 0.1 / 0.2 on a few samples first (ERR3196800, ERR3196805,
  ERR3196815, SRR13197317, 8078137852).

## Open questions

- **Point differences between paralogs look like errors.**
  - Two vars that share a stretch but differ there by one base form a bubble with arms of about 2k bp
    (one arm per allele), the same shape as an error. With a 500x and a 5x var, the coverage ratio is
    also the same. Shape and ratio alone would delete the 5x var's base, which is the loss seen in the
    prototype.
  - The protection has to come from reads. An error arm's reads, and their mates, continue on the
    dominant path on both sides. A paralog arm's reads lead into the minor var's own branch.
  - So before pruning a low arm, check `inReadNamesIdx_` on the arm against the branches beyond the
    bubble, the way `disentangleInternalNodes` already threads reads. Prune only when the arm's reads
    don't single out a different path.
  - Strand balance could be a second signal: an arm seen on one strand only is more likely an
    artifact, the same idea as the strand-bias k-mer correction.
- **Bubble width:** should relative pruning also cover wider bubbles (homopolymer or multi-base indels;
  `collapseBubbleNodesWithError` handles arms within 20 bp of each other), or stop at a rejoin
  within `maxBranchLen` (about 2k, the shape of a single-base difference)? Wider means more errors
  removed, and also more real small indels between paralogs at risk, which the read test above would
  then also have to cover.
- **Edge count or read support for the ratio:** decided: `cnt_` screen, then read support (below).
  - **Edge `cnt_`** counts every occurrence of the k+1-mer transition, so overlapping mates,
    duplicates and repeats within a read all inflate it. It is cheap, a single number.
  - **`inReadNamesIdx_`** counts distinct reads and supports set operations, which the read test
    above needs anyway.
  - Use `cnt_` for the cheap ratio screen (is the arm under `ratio` x its sibling?) and read support
    for the decision on the arms that pass, which keeps set operations off most of the graph.
- **Shared conserved segments:**
  - Real shared sequence (exon 2 / ATS, conserved DBL blocks) joins vars into one connected component.
    It is correct to keep, so pruning shouldn't break it. Vars are then cut at the shared segment
    unless reads or pairs span it.
  - Relative pruning should still shrink the giant groups: some of today's joins are bridges through
    the deep var's error k-mers. That can be measured by group size before and after.
  - The rest is the grouping assignment, which is the end goal for RNA-seq VSA quants, for example
    groups defined by read-supported paths instead of connected components. It is a follow-up design.
