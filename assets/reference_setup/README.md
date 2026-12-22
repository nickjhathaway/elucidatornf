# Building the reference indexes after downloading

The reference packages are published as ingredients: the sequence, annotations, k-mer sets, HMMs and tables that
cannot be made again from anything else. The indexes the tools read — minimap2 `.mmi`, bwa, bowtie2, 2bit, blast —
are not published with them, because they are quicker to build than to download. `build_reference_indexes.py`
builds the ones a download is missing, from `reference_artifacts.tsv`, which says what every file in every package
is and what making it costs.

Of the 68 GB the three packages took when every index was shipped, 53 GB was index. A minimap2 index builds in a
twentieth of the time it takes to download, and a bwa index is close to the crossover — but the minimap2 index of a
human-sized genome needs more than 20 GB of memory to build, and a bwa index of one takes an hour. Those are the
ones still offered as an optional archive; the plan says which, and which this machine cannot build.

Each package carries a copy of this directory as `reference_setup/`, so a download has the builder in it. Run the
copy in the package, or this one with the packages as arguments — they are the same files.

## Running it

Always look first. `--plan` needs none of the tools and runs anywhere, including on a laptop before downloading:

```bash
python3 assets/reference_setup/build_reference_indexes.py --plan plasmodium_genome_refs_v1 plasmodium_wgs_resources_v1
```

It prints, per tool, how many artifacts are missing, how large they will be, how much memory the largest needs, how
many will run at once on this machine and how long it should take, then the total. Nothing is built. Times and sizes
marked `~` are estimated from the size of what is being indexed; the rest come from timed builds on njh, which
`estimate_basis` in the manifest names.

Then build, with the tools the workflows use, which means in their container:

```bash
apptainer exec oras://ghcr.io/nickjhathaway/elucidator-sif:develop \
    python3 assets/reference_setup/build_reference_indexes.py plasmodium_genome_refs_v1 plasmodium_wgs_resources_v1
```

```bash
docker run --rm -u $(id -u):$(id -g) -v "$PWD":"$PWD" -w "$PWD" nickjhathaway/elucidator:develop \
    python3 assets/reference_setup/build_reference_indexes.py plasmodium_genome_refs_v1 plasmodium_wgs_resources_v1
```

Give every package you downloaded at once. Each is recognised by a file only it has, so the order does not matter,
and giving the genome reference package together with the WGS one saves building six indexes twice (below).

| option | |
|---|---|
| `--plan` | print the plan and exit; builds nothing |
| `--verbose` | with `--plan`, list every artifact instead of the largest few per tool |
| `--threads N` | cores to use. Default: what the machine, or the container's CPU limit, allows |
| `--mem-gb N` | memory to build within. Default: what is free now, less `--reserve-gb` |
| `--reserve-gb N` | memory to leave for everything else, default 2 |
| `--work-dir DIR` | build here and move each finished index into place. Use a local disk when the package is on NFS |
| `--only PKG/ARTIFACT` | build just these, e.g. `--only wgs_resources/host_filter_bwa`; repeatable |
| `--force` | rebuild even when an index is there and newer than its source |
| `--skip-blocked` | build what fits instead of refusing to start when something needs more memory |
| `--pointer-mode` | `symlink` (default), `copy` or `pointer-file`; see *final_refs*, below |

It can be rerun as often as you like. An index that is there and newer than what it was built from is left alone, so
after an interrupted run the same command picks up where it stopped.

## Memory, and the machine that cannot build an index

Every artifact carries what building it peaks at, so the script works out for itself how many to run at once:
roughly the memory budget divided by what each job needs, never more than the cores allow. The jobs in one group
differ in size, so a group of one human genome and twenty *Plasmodium* ones runs the twenty alongside the one rather
than behind it.

A human minimap2 index peaks at 20-22 GB. On a machine with less, the plan says so before anything starts:

```
OUT OF MEMORY: 2 artifact(s) need more than the 14.0 GB this machine has free
  wgs_resources:host_filter_genomes/..._maxcrossmasked-GRCh38.p14_mycoplasma.mmi needs 25.5 GB to build
  wgs_resources:host_filter_genomes/..._maxcrossmasked-T2T-CHM13v2.0_mycoplasma.mmi needs 22.5 GB to build
  -> download plasmodium_wgs_resources_v1_human_minimap2_indexes.zip instead of building these
```

and a build refuses to start rather than failing twenty minutes in. `--skip-blocked` builds everything else and
still reports these at the end; the exit status is non-zero while anything is left unbuilt.

## What is not built here

- **k-mer sets, HMMs, masks, contig tables and the single-cell reference** are ingredients. They are either other
  groups' work or the output of a long analysis, not an index.
- **The joint quant's salmon index** is built inside the workflow on every run
  (`modules/local/rnaseq_joint_quant/main.nf`), per sample, from the Pf transcripts plus that sample's PathWeaver
  contigs. Nothing here builds it, and no salmon version can stale it.

## final_refs, which is the genome package's genomes

The six per-species mapping references of the WGS package (`final_refs/`) are byte-identical, by md5, to the same
six genomes in the genome reference package. They are not shipped twice. Given both packages, the script links
`final_refs/<genome>.fasta` to `genomes/<genome>.fasta` — a relative symlink, so the two packages can be moved
together — and then links their bwa indexes to the ones the genome package builds anyway, rather than building six
more. The names come from `final_refs.tsv`, which is what the `link-from-table` command in the manifest means.

`--pointer-mode copy` makes real copies instead, and `--pointer-mode pointer-file` writes
`final_refs/<genome>.fasta.from` holding the path, for a filesystem that has no symlinks. In both of those cases
the bwa indexes are built rather than linked.

## The salmon index, which is named after the salmon that built it

salmon refuses to read an index built by another version — not only another major version: 2.11.0 rejects a 2.8.0
index, because the index format went from v2 to v3. Shipping the finished 9.6 GB index therefore pins the whole
package to one salmon. So the RNA-seq package ships its **ingredients** instead, about 1.1 GB:

| file | what |
|---|---|
| `salmon_build/gentrome_dual.fa.gz` | the human transcripts, the *P. falciparum* transcripts and both genomes, in that order |
| `salmon_build/decoys_dual.txt` | the 722 genome sequence names, the decoys |

and this script builds the index from them in about 11 minutes at 16 threads (16.4 GB of memory, 9.6 GB of
index). Two things follow:

- **Build it with the salmon that will quantify.** In practice that means running this script inside the
  pipeline image, where salmon is pinned.
- **The index goes to `salmon_index_<version>`, and `salmon_index` is a symlink to it.** `--rnaseq_salmon_index`
  and the reference directory both resolve `salmon_index`, so the workflow sees whichever one is current, and a
  salmon change costs one 11-minute rebuild rather than a failed run with a dead-end error. Old versions stay
  where they are until someone deletes them. An index that was downloaded under the plain name is moved aside to
  `salmon_index_<the version in its info.json>` rather than overwritten.

`plasmodium_rnaseq_refs_v1_salmon_index.zip` is still there for anyone who would rather download 9.6 GB than
spend the 11 minutes, and the plan points at it when a machine has under 16.4 GB free.

### When the package has no `salmon_build/`

Version 1 of the package shipped the index and not its ingredients, so the plan reports the index as *not
buildable here* — its source is not in the package. `make_salmon_gentrome.sh` makes that source out of files the
packages do ship:

```bash
assets/reference_setup/make_salmon_gentrome.sh \
      --host2 rnaseq_refs/host2_genome.fasta \
      --host2-contigs rnaseq_refs/host2_remove_contigs.txt \
      --pf-genome rnaseq_refs/pf_genome.fasta.gz \
      --human genome_refs/host/GRCh38.p14.fasta --iupac-to-n
```

`host2_genome.fasta` holds both transcript sets — `host2_remove_contigs.txt` names the human half — so the only
thing from outside is a human genome. GENCODE's `GRCh38.p14.genome.fa.gz` is what the shipped index used; the
core package's NCBI copy works in its place with `--iupac-to-n`, which was checked on arwen in December 2026: 702
of its 706 decoy sequences are then identical to GENCODE's (`KI270825.1`, `KI270721.1`, `KI270734.1` and
`KI270752.1` differ, 481 kb in all), and two samples quantified against an index built this way gave the same Pf
counts as the shipped index.

**The order is the thing to get right.** salmon breaks ties between equally good transcripts by their order in
the gentrome, so the human transcripts go first — the opposite of the order `host2_genome.fasta` holds them in.
Built the other way round, Pf counts on raw reads moved by 0.15-1.7%. The script puts them in the right order;
concatenating `host2_genome.fasta` as it stands does not.

## The manifest

`reference_artifacts.tsv` is the list of everything the packages hold. One row per artifact or group of artifacts,
with globs relative to the package root.

| column | |
|---|---|
| `package` | `genome_refs`, `rnaseq_refs` or `wgs_resources` |
| `artifact` | its name here; `package/artifact` is what `--only` takes |
| `kind` | `marker` (the file that identifies the package), `ingredient` (shipped, not derivable), `derived` (built here) or `pointer` (the same file in another package) |
| `tool`, `threading` | what builds it, and whether that tool uses one core or many |
| `source` | what it is built from, as globs relative to the package root |
| `outputs` | the files it writes, as templates on the source: `{path}` the source, `{stem}` the source without its fasta extension, `{name}` just the genome name. **The first one is the file the tools look for**, and it is the last to get its final name |
| `out_gb`, `ram_gb`, `ram_gb_floor`, `minutes` | what it costs. A value ending in `x` is a multiple — of the source for a size or a memory figure, of the output for a time — so an estimate follows the size of what is being indexed. A plain number is that number |
| `estimate_basis` | `measured ...`, with the run it came from, or `estimated` |
| `version_cmd` | set only where the tool refuses another version's index: the command that prints its version, e.g. `salmon --version`. The index is then built as `<name>_<version>`, with `<name>` a symlink to it |
| `fallback_archive` | the optional download to point at when a machine cannot build it, or when its source is not in the package |
| `command` | the command line, with `{source}`, `{out}`, `{out_prefix}`, `{threads}`, `{name}` and `{root}` (the package directory, for a second input) filled in |
| `notes` | anything a reader of the row needs |

To add a genome, put its fasta in `genomes/` and its annotation in `info/gff/`, add a row to `genomes.tsv` and run
this again: the globs pick it up and only its indexes are built. A new *kind* of index needs a new row, and the
tests check that the row is complete and that its command only uses placeholders the script fills.

### Why a build never leaves a half-finished index

Every tool is pointed at a temporary name, and the files are renamed only once it exits cleanly, the one the tools
look for last of all. So a build that is killed leaves nothing that a later run would mistake for finished, and
anything a tool writes beyond what the row lists — `makeblastdb` adds a `.njs`, and which extras a tool writes
depends on its version — is moved along with the rest.

## Tests

```bash
python -m pytest assets/reference_setup/
```

They check the manifest (every package has a marker, every derived row is complete, the commands use only
placeholders the script fills, and the measured factors still reproduce the builds they were fitted to), the
scheduling under a memory budget, the pointer handling, and that a failed build leaves nothing at a final name.
Four of them run the manifest's own command lines for real on a 200 bp synthetic fasta, and skip when the tool is
not on the PATH; nothing here builds a real index.

## The per-package scripts this came from

`plasmodium_genome_refs/setup_genome_refs.sh` and `plasmodium_wgs_resources/setup_resource_dir.sh` do the same job
for one package each, with the md5 check of a download that this script does not do. They stay for now. This one
covers all three packages, the RNA-seq one included, which had no setup script, and is what the plan, the memory
budget and the `final_refs` linking are in.
