#!/usr/bin/env python3
"""Build the indexes a downloaded elucidatornf reference package doesn't ship, from reference_artifacts.tsv.

  build_reference_indexes.py [options] <package dir> [<package dir> ...]

  --plan                 print what would be built, with its size, memory and wall time, and do nothing else
  --threads N            cores to plan against (default: what this machine or container allows)
  --mem-gb N             memory to plan against, in GB (default: what is free now, less --reserve-gb)
  --reserve-gb N         memory to leave for everything else (default 2)
  --work-dir DIR         build in this directory and move the finished index into place. Use a local disk when
                         the package is on NFS, where building in place is slower
  --only PKG/ARTIFACT    build only these artifacts, e.g. wgs_resources/host_filter_bwa; repeatable
  --pointer-mode MODE    how final_refs points into the genome reference package: symlink (default), copy, or
                         pointer-file (writes <name>.fasta.from, for filesystems with no symlinks)
  --force                rebuild even when the index is there and newer than its source
  --skip-blocked         build what fits instead of refusing to start when something needs more memory
  --verbose              list every artifact in the plan instead of the largest few
  --manifest FILE        default: reference_artifacts.tsv beside this script
  -h, --help             this message

Each package directory is recognised by a marker file (`marker` rows of the manifest), so the directories can be
given in any order and only the packages present are planned. Give the genome reference package together with the
WGS one to have `final_refs/` linked into it instead of built.

A build goes to a temporary name and is renamed only once the tool succeeds, so an interrupted run never leaves a
half-written index that looks finished, and the run can simply be repeated. Nothing is rebuilt that is already
there and newer than what it is built from.

The tools (bwa, minimap2, samtools, bowtie2-build, makeblastdb, elucidator, salmon) have to be on the PATH, best
the ones the workflows map and quantify with, so run it in their container; see README.md. `--plan` needs none
of them and runs anywhere.
"""

import argparse
import fnmatch
import glob
import os
import platform
import re
import shlex
import shutil
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor

GB = 1024.0**3
FASTA_SUFFIX = re.compile(r"\.(fa|fasta|fna)(\.gz)?$")
BUILDING = ".building"

# The thread count each multi-threaded tool's `minutes` estimate was measured at; see the manifest's
# estimate_basis column. Running with fewer threads takes longer, which the plan says but does not model.
REFERENCE_THREADS = {"minimap2": 12, "salmon index": 16, "bowtie2-build": 4}
MAX_THREADS_PER_JOB = 12


def log(msg):
    print(f"[{time.strftime('%F %T')}] {msg}", flush=True)


# --------------------------------------------------------------------------- manifest


def load_manifest(fnp):
    """The manifest's rows as dicts, in file order. Cells of '-' become ''."""
    rows = []
    with open(fnp) as fh:
        header = next(fh).rstrip("\n").split("\t")
        for n, line in enumerate(fh, start=2):
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            cells = line.split("\t")
            if len(cells) != len(header):
                sys.exit(f"{fnp}:{n}: {len(cells)} columns, the header has {len(header)}")
            rows.append({k: ("" if v == "-" else v) for k, v in zip(header, cells)})
    return rows


def estimate(cell, basis_gb):
    """'2.83x' -> 2.83 * basis_gb, '9.6' -> 9.6, '' -> 0.0."""
    if not cell:
        return 0.0
    if cell.endswith("x"):
        return float(cell[:-1]) * basis_gb
    return float(cell)


def stem_of(path):
    """genomes/Pf3D7.fasta -> genomes/Pf3D7, the same way the workflows derive an .mmi path from a fasta."""
    if FASTA_SUFFIX.search(path):
        return FASTA_SUFFIX.sub("", path)
    return os.path.splitext(path)[0]


def expand(template, source_rel):
    return template.format(path=source_rel, stem=stem_of(source_rel), name=os.path.basename(stem_of(source_rel)))


_versions = {}


def tool_version(command):
    """The version of the tool a manifest row's version_cmd asks, or None when it is not on the PATH.

    `salmon --version` prints 'salmon 2.8.0'; the first dotted number is taken.
    """
    if command not in _versions:
        version = None
        try:
            result = subprocess.run(shlex.split(command), capture_output=True, text=True, timeout=60)
            found = re.search(r"(\d+\.\d+(?:\.\d+)*)", result.stdout + result.stderr)
            version = found.group(1) if found else None
        except (OSError, ValueError, subprocess.SubprocessError):
            version = None
        _versions[command] = version
    return _versions[command]


def recorded_version(path):
    """The version written inside an index, from a salmon-style info.json; None when there is none."""
    if os.path.islink(path):
        name = os.path.basename(os.path.realpath(path))
        stamp = name.rpartition("_")[2]
        if re.fullmatch(r"\d+\.\d+(?:\.\d+)*", stamp):
            return stamp
    info = os.path.join(path, "info.json")
    if os.path.isfile(info):
        with open(info) as fh:
            found = re.search(r'"\w*version"\s*:\s*"([^"]+)"', fh.read(), re.IGNORECASE)
            if found:
                return found.group(1)
    return None


# --------------------------------------------------------------------------- the machine


def cgroup_memory_limit():
    for fnp in ("/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory/memory.limit_in_bytes"):
        try:
            with open(fnp) as fh:
                raw = fh.read().strip()
        except OSError:
            continue
        if raw == "max":
            continue
        try:
            value = int(raw)
        except ValueError:
            continue
        if 0 < value < (1 << 50):  # v1 writes a huge sentinel when there is no limit
            return value
    return None


def cgroup_cpu_limit():
    try:
        with open("/sys/fs/cgroup/cpu.max") as fh:
            quota, period = fh.read().split()
        if quota != "max":
            return max(1, int(float(quota) / float(period)))
    except (OSError, ValueError):
        pass
    return None


def detect_cores():
    cores = os.cpu_count() or 1
    try:
        cores = len(os.sched_getaffinity(0))
    except AttributeError:
        pass
    limit = cgroup_cpu_limit()
    return min(cores, limit) if limit else cores


def detect_memory():
    """(bytes free for a build, where that number came from)."""
    cgroup = cgroup_memory_limit()
    if platform.system() == "Linux":
        try:
            with open("/proc/meminfo") as fh:
                for line in fh:
                    if line.startswith("MemAvailable:"):
                        avail = int(line.split()[1]) * 1024
                        if cgroup and cgroup < avail:
                            return cgroup, "the container's memory limit"
                        return avail, "/proc/meminfo MemAvailable"
        except OSError:
            pass
    elif platform.system() == "Darwin":
        try:
            page = 4096
            free = 0
            out = subprocess.run(["vm_stat"], capture_output=True, text=True, check=True).stdout
            for line in out.splitlines():
                if "page size of" in line:
                    page = int(re.search(r"page size of (\d+)", line).group(1))
                for kind in ("Pages free", "Pages inactive", "Pages speculative", "Pages purgeable"):
                    if line.startswith(kind + ":"):
                        free += int(line.split(":")[1].strip().rstrip(".")) * page
            if free:
                return free, "vm_stat free+inactive+speculative+purgeable"
        except (OSError, subprocess.CalledProcessError, AttributeError, ValueError):
            pass
    if cgroup:
        return cgroup, "the container's memory limit"
    sys.exit("could not work out how much memory is free; give --mem-gb")


# --------------------------------------------------------------------------- jobs


class Job:
    """One artifact to make: its source, the files it produces and what making it costs."""

    def __init__(self, row, package, root, source_rel, outputs_rel, stat_path=None, link_source=None):
        self.row = row
        self.package = package
        self.root = root
        self.artifact = row["artifact"]
        self.tool = row["tool"]
        self.threading = row["threading"] or "single"
        self.source_rel = source_rel
        self.outputs_rel = outputs_rel
        # a source that is a link, or is about to become one: where it really is, so its indexes can be
        # linked rather than built, and so a plan can cost it before the link exists
        self.stat_path = stat_path
        self.link_source = link_source
        # a version-stamped artifact is built as <name>_<version> with <name> a symlink to it, so several
        # versions can sit side by side; link_name_rel is that plain name
        self.link_name_rel = None
        self.version = None
        self.state = "missing"
        self.reason = ""
        source_gb = self.source_size() / GB
        self.out_gb = estimate(row["out_gb"], source_gb)
        self.ram_gb = max(estimate(row["ram_gb"], source_gb), estimate(row["ram_gb_floor"], 0.0))
        self.minutes = estimate(row["minutes"], self.out_gb)
        self.threads = 1

    # paths
    def source(self):
        return os.path.join(self.root, self.source_rel)

    def outputs(self):
        return [os.path.join(self.root, o) for o in self.outputs_rel]

    def sentinel(self):
        return self.outputs()[0]

    def out_prefix_rel(self):
        """What a tool that writes several files is told to name them, e.g. makeblastdb -out.

        The outputs' common prefix, cut back to a whole extension: a blast database's files all end in
        .ndb, .nhr, .nin ... so their common text runs one character into the extension.
        """
        if len(self.outputs_rel) == 1:
            return self.outputs_rel[0]
        prefix = os.path.commonprefix(self.outputs_rel)
        if not prefix.endswith(".") and "." in prefix:
            prefix = prefix[: prefix.rfind(".")]
        return prefix.rstrip(".")

    def suffixes(self):
        """What each output adds to the prefix, so a build under a temporary prefix can be moved into place."""
        prefix = self.out_prefix_rel()
        return [o[len(prefix):] for o in self.outputs_rel]

    def source_size(self):
        for path in (self.source(), self.stat_path):
            try:
                return os.stat(path).st_size
            except (OSError, TypeError):
                continue
        return 0

    def name(self):
        return f"{self.package}/{self.artifact}"

    def label(self):
        return f"{self.package}:{self.outputs_rel[0]}"


def collect_sources(root, pattern):
    """Every file under root matching a comma-separated list of globs, as paths relative to root."""
    found = []
    for glob in pattern.split(","):
        glob = glob.strip()
        if not glob:
            continue
        parent = os.path.dirname(glob)
        base = os.path.basename(glob)
        directory = os.path.join(root, parent) if parent else root
        if "*" in parent:  # one level of globbing in the directory part, e.g. kmer_sets/*/*
            head, _, tail = parent.partition("*")
            head = os.path.join(root, os.path.dirname(head))
            try:
                mids = sorted(os.listdir(head))
            except OSError:
                mids = []
            dirs = [os.path.join(head, m) for m in mids if os.path.isdir(os.path.join(head, m))]
        else:
            dirs = [directory]
        for d in dirs:
            try:
                names = sorted(os.listdir(d))
            except OSError:
                continue
            for name in names:
                if fnmatch.fnmatch(name, base) and os.path.isfile(os.path.join(d, name)):
                    found.append(os.path.relpath(os.path.join(d, name), root))
    return sorted(set(found))


def table_column(fnp, column):
    """The values of one column of a TSV, for a pointer row's `link-from-table`."""
    with open(fnp) as fh:
        header = next(fh).rstrip("\n").split("\t")
        if column not in header:
            sys.exit(f"{fnp} has no {column} column")
        idx = header.index(column)
        return [line.rstrip("\n").split("\t")[idx] for line in fh if line.strip()]


def detect_packages(dirs, rows):
    """{package: root} for the directories given, by the manifest's marker rows."""
    markers = {r["package"]: r["source"] for r in rows if r["kind"] == "marker"}
    found = {}
    for d in dirs:
        root = os.path.abspath(d)
        if not os.path.isdir(root):
            sys.exit(f"not a directory: {d}")
        hits = [pkg for pkg, marker in markers.items() if os.path.exists(os.path.join(root, marker))]
        if not hits:
            sys.exit(
                f"{d} is not a reference package: none of "
                + ", ".join(sorted(markers.values()))
                + " is in it"
            )
        if len(hits) > 1:
            sys.exit(f"{d} looks like more than one package: {', '.join(hits)}")
        if hits[0] in found:
            sys.exit(f"two directories given for {hits[0]}: {found[hits[0]]} and {root}")
        found[hits[0]] = root
    return found


def classify(job, force):
    """present (nothing to do), stale (source is newer) or missing."""
    source_mtime = None
    for path in (job.source(), job.stat_path):
        try:
            source_mtime = os.stat(path).st_mtime
            break
        except (OSError, TypeError):
            continue
    if source_mtime is None:
        job.state = "no-source"
        job.reason = "its source is not in the package"
        return
    missing = [o for o in job.outputs() if not os.path.exists(o)]
    if missing:
        job.state = "missing"
        if job.link_name_rel:
            here = recorded_version(os.path.join(job.root, job.link_name_rel))
            job.reason = (
                f"{job.link_name_rel} was built by {here}, this {job.tool.split()[0]} is {job.version}"
                if here and here != job.version
                else f"no index for {job.tool.split()[0]} {job.version}"
            )
        return
    if force:
        job.state = "stale"
        job.reason = "--force"
        return
    oldest = min(os.stat(o).st_mtime for o in job.outputs())
    if oldest < source_mtime:
        job.state = "stale"
        job.reason = "older than its source"
    else:
        job.state = "present"


def build_jobs(packages, rows, only, force):
    """(index jobs, pointer jobs). Pointers are worked out first: a file about to be linked is a source too."""
    def wanted(row):
        root = packages.get(row["package"])
        if root is None:
            return None
        if only and f"{row['package']}/{row['artifact']}" not in only:
            return None
        return root

    pointers = []
    for row in rows:
        if row["kind"] != "pointer":
            continue
        root = wanted(row)
        if root is not None:
            pointers.extend(make_pointer_jobs(row, packages, root))
    # what each pending or finished pointer really is, so its indexes can be costed and linked
    linked = {(p.package, p.outputs_rel[0]): p.target for p in pointers if p.target}

    jobs = []
    for row in rows:
        if row["kind"] != "derived":
            continue
        root = wanted(row)
        if root is None:
            continue
        globs = [g.strip() for g in row["source"].split(",")]
        on_disk = collect_sources(root, row["source"])
        pending = [rel for (pkg, rel), _ in linked.items()
                   if pkg == row["package"] and rel not in on_disk
                   and any(fnmatch.fnmatch(rel, g) for g in globs)]
        named = [g for g in globs if "*" not in g and not os.path.exists(os.path.join(root, g))]
        version = tool_version(row["version_cmd"]) if row["version_cmd"] else None
        for source_rel in on_disk + sorted(pending) + named:
            outputs = [expand(o, source_rel) for o in row["outputs"].split(",")]
            plain = outputs[0]
            if version:
                outputs = [f"{o}_{version}" for o in outputs]
            target = linked.get((row["package"], source_rel))
            source = os.path.join(root, source_rel)
            if target is None and os.path.islink(source):
                target = os.path.realpath(source)
            job = Job(row, row["package"], root, source_rel, outputs, stat_path=target, link_source=target)
            if version:
                job.link_name_rel = plain
                job.version = version
            classify(job, force)
            if job.state == "no-source" and target:
                job.state = "missing"
            jobs.append(job)
    return jobs, pointers


def make_pointer_jobs(row, packages, root):
    """A pointer row links a file in one package to the identical file in another."""
    other_pkg, _, source_template = row["source"].partition(":")
    other_root = packages.get(other_pkg)
    command = shlex.split(row["command"])
    if len(command) != 3 or command[0] != "link-from-table":
        sys.exit(f"{row['artifact']}: a pointer row's command must be 'link-from-table <tsv> <column>'")
    table = os.path.join(root, command[1])
    if not os.path.exists(table):
        return []
    out = []
    for value in table_column(table, command[2]):
        name = os.path.basename(stem_of(value))
        target_rel = source_template.format(name=name)
        dest_rel = row["outputs"].format(name=name)
        job = Job(row, row["package"], root, dest_rel, [dest_rel])
        job.kind = "pointer"
        job.target_pkg = other_pkg
        job.target_rel = target_rel
        job.target = os.path.join(other_root, target_rel) if other_root else None
        job.state = "missing"
        if os.path.exists(os.path.join(root, dest_rel)):
            job.state = "present"
        elif other_root is None:
            job.state = "no-source"
            job.reason = f"give the {other_pkg} package too, or unzip the fastas into final_refs/"
        elif not os.path.exists(job.target):
            job.state = "no-source"
            job.reason = f"{other_pkg} has no {target_rel}"
        out.append(job)
    return out


# --------------------------------------------------------------------------- planning


def group_jobs(jobs, cores, budget_gb):
    """Jobs to run, grouped by tool, each with its thread count and what the group will cost.

    One tool's group runs at a time, so the memory budget only has to hold that group. How many of its jobs
    run at once is not fixed: each one takes memory in proportion to what it is indexing, so a group of one
    human genome and twenty Plasmodium ones runs the twenty alongside the one. Quick groups go first.
    """
    groups = {}
    for job in jobs:
        groups.setdefault(job.tool, []).append(job)
    out = []
    for tool, group in groups.items():
        # the thread count is decided before the group starts, so it assumes the memory budget is full of
        # jobs the size of the largest one: the pessimistic case, which keeps a group from oversubscribing
        peak = max(j.ram_gb for j in group)
        crowd = max(1, min(cores, int(budget_gb // peak) if peak else cores, len(group)))
        threads = 1
        if group[0].threading == "multi":
            threads = max(1, min(MAX_THREADS_PER_JOB, cores // crowd))
        for job in group:
            job.threads = threads
        minutes, at_once, peak_gb = schedule(group, cores, budget_gb)
        out.append(
            {
                "tool": tool,
                "jobs": group,
                "parallel": at_once,
                "threads": threads,
                "peak_gb": peak_gb,
                "minutes": minutes,
                "out_gb": sum(j.out_gb for j in group),
            }
        )
    out.sort(key=lambda g: g["minutes"])
    return out


def schedule(jobs, cores, budget_gb):
    """Walk a group through the same rule the run uses: longest first, start what fits.

    Returns (wall minutes, the most that ever ran at once, peak memory). Jobs needing more than the whole
    budget are not in a group; they are reported as out of memory before anything starts.
    """
    pending = sorted(jobs, key=lambda j: (-j.minutes, j.label()))
    running = []  # (finishes at, job)
    now, free_ram, free_cores, at_once, peak = 0.0, budget_gb, cores, 0, 0.0
    while pending or running:
        starting = True
        while starting:
            starting = False
            for job in list(pending):
                fits_ram = job.ram_gb <= free_ram + 1e-9
                fits_cores = job.threads <= free_cores or not running
                if fits_ram and fits_cores:
                    pending.remove(job)
                    free_ram -= job.ram_gb
                    free_cores -= job.threads
                    running.append((now + max(job.minutes, 0.01), job))
                    starting = True
        at_once = max(at_once, len(running))
        peak = max(peak, budget_gb - free_ram)
        if not running:
            break  # nothing fits, which build_jobs should already have caught
        running.sort(key=lambda pair: pair[0])
        now, done = running.pop(0)
        free_ram += done.ram_gb
        free_cores += done.threads
    return now, at_once, peak


def human_time(minutes):
    if minutes < 1:
        return "< 1 min"
    if minutes < 60:
        return f"{round(minutes)} min"
    return f"{int(minutes // 60)} h {round(minutes % 60):02d} min"


def print_plan(packages, jobs, pointers, groups, blocked, linkable, cores, budget_gb, total_gb, mem_note,
               plan_only, verbose, per_group=4):
    print("Reference index plan")
    print(f"  machine: {cores} cores, {budget_gb:.1f} GB usable ({mem_note})")
    width = max(len(p) for p in packages) if packages else 0
    for pkg, root in sorted(packages.items()):
        print(f"  package: {pkg:<{width}}  {root}")
    print()

    present = sum(1 for j in jobs + pointers if j.state == "present")
    no_source = [j for j in jobs + pointers if j.state == "no-source"]
    todo = [j for j in jobs if j.state in ("missing", "stale")]
    print(
        f"{len(todo)} to build, {len(linkable) + len(pointers)} to link, {present} already there, "
        f"{len(blocked)} out of memory, {len(no_source)} without their source"
    )

    link = [p for p in pointers if p.state in ("missing", "stale")]
    if link or linkable:
        print()
        print("to link, not build (the same file in another package, or the same index twice):")
        for p in link:
            print(f"  {p.package}:{p.outputs_rel[0]:<44}  ->  {p.target_pkg}:{p.target_rel}")
        shown = linkable if verbose else linkable[:per_group]
        for job in shown:
            print(f"  {job.label():<52}  -> {job.reason}")
        if len(linkable) > len(shown):
            print(f"  ... and {len(linkable) - len(shown)} more (--verbose to list them)")

    if groups:
        print()
        print(f"  {'tool':<22} {'count':>5} {'new files':>10} {'peak RAM':>9} {'wall':>10}  how")
        for g in groups:
            how = f"up to {g['parallel']} at once"
            if g["threads"] > 1:
                how += f" x {g['threads']} threads"
            ref = REFERENCE_THREADS.get(g["tool"])
            if ref and g["threads"] < ref:
                how += f" (timed at {ref} threads, so expect longer)"
            print(
                f"  {g['tool']:<22} {len(g['jobs']):>5} {g['out_gb']:>8.1f} GB {g['peak_gb']:>6.1f} GB "
                f"{human_time(g['minutes']):>10}  {how}"
            )
            order = sorted(g["jobs"], key=lambda j: (-j.minutes, -j.out_gb))
            shown = order if verbose else order[:per_group]
            for job in shown:
                mark = "~" if job.row["estimate_basis"].startswith("estimated") else " "
                print(
                    f"      {mark} {job.label():<50} {job.out_gb:>7.2f} GB {job.ram_gb:>6.1f} GB "
                    f"{human_time(job.minutes):>10}" + (f"  {job.reason}" if job.reason else "")
                )
            if len(order) > len(shown):
                rest = order[len(shown):]
                print(
                    f"        ... and {len(rest)} more like them, {sum(j.out_gb for j in rest):.1f} GB "
                    f"and {human_time(sum(j.minutes for j in rest))} of work in total (--verbose to list them)"
                )

    if blocked:
        print()
        print(f"OUT OF MEMORY: {len(blocked)} artifact(s) need more than the {budget_gb:.1f} GB this machine has free")
        archives = {}
        for job in blocked:
            archives.setdefault(job.row["fallback_archive"], []).append(job)
        for archive in sorted(archives, key=lambda a: a or ""):
            for job in archives[archive]:
                print(f"  {job.label():<52} needs {job.ram_gb:.1f} GB to build")
            if archive:
                print(f"  -> download {archive} instead of building these (see the package's README.md)")
            else:
                print("  -> no archive ships these: build them where there is more memory and copy them in,")
                print("     keeping each one beside its fasta under exactly the name above")
        print("  Give --mem-gb to plan against a different amount, or --skip-blocked to build only the rest.")

    if no_source:
        print()
        print("not buildable here:")
        for job in no_source:
            print(f"  {job.label():<52} {job.reason}")
            if job.row["fallback_archive"]:
                print(f"      -> download {job.row['fallback_archive']}, or put its source in the package")
            if job.row["notes"]:
                print(f"      {job.row['notes']}")

    unstamped = [j for j in jobs if j.row["version_cmd"] and not j.version]
    if unstamped:
        print()
        for job in unstamped:
            print(f"note: {job.label()} is built as {job.outputs_rel[0]}_<version> with {job.outputs_rel[0]} "
                  f"pointing at it, so several versions can sit side by side.")
            print(f"      `{job.row['version_cmd']}` did not run here, so the plan cannot say which version "
                  f"this machine would build.")

    print()
    wall = sum(g["minutes"] for g in groups)
    peak = max([g["peak_gb"] for g in groups], default=0.0)
    print(f"total: {human_time(wall)} of building, {total_gb:.1f} GB of new files, {peak:.1f} GB peak memory")
    print("Sizes and times marked ~ are estimates; the rest were measured (see estimate_basis in the manifest).")
    if plan_only:
        print("--plan: nothing was built.")


# --------------------------------------------------------------------------- building


def clear_leftovers(job, work_dir):
    """Remove a killed run's partial files, which are never at a final name."""
    for path in temp_paths(job, work_dir):
        if os.path.lexists(path):
            log(f"removing a leftover partial file: {path}")
            if os.path.isdir(path) and not os.path.islink(path):
                shutil.rmtree(path)
            else:
                os.remove(path)


def temp_paths(job, work_dir):
    prefix = temp_prefix(job, work_dir)
    return [prefix + suffix for suffix in job.suffixes()]


def temp_prefix(job, work_dir):
    out_prefix = os.path.join(job.root, job.out_prefix_rel())
    if work_dir:
        return os.path.join(work_dir, os.path.basename(job.out_prefix_rel()) + BUILDING)
    return out_prefix + BUILDING


def run_job(job, work_dir, dry_run=False):
    tmp_prefix = temp_prefix(job, work_dir)
    tmps = temp_paths(job, work_dir)
    context = {
        "source": job.source(),
        "out": tmps[0],
        "out_prefix": tmp_prefix,
        "threads": str(job.threads),
        "name": os.path.basename(stem_of(job.source_rel)),
        "root": job.root,
    }
    command = [token.format(**context) for token in shlex.split(job.row["command"])]
    if dry_run:
        return command
    os.makedirs(os.path.dirname(job.outputs()[0]) or ".", exist_ok=True)
    clear_leftovers(job, work_dir)
    log(f"{job.tool}: {job.label()}")
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        sys.stderr.write(result.stdout)
        sys.stderr.write(result.stderr)
        raise RuntimeError(f"{job.tool} failed on {job.label()} (exit {result.returncode}): {' '.join(command)}")
    missing = [t for t in tmps if not os.path.lexists(t)]
    if missing:
        raise RuntimeError(f"{job.tool} finished but did not write {', '.join(missing)}")
    # Everything written under the temporary prefix moves, not only the files the manifest lists: which
    # extras a tool writes depends on its version (makeblastdb adds a .njs, for one), and a left-behind
    # file named <index>.building.njs is both useless and confusing.
    final_prefix = os.path.join(job.root, job.out_prefix_rel())
    extras = sorted(
        path for path in glob.glob(tmp_prefix + "*") if path not in tmps[:1]
    )
    for tmp in extras:
        os.replace(tmp, final_prefix + tmp[len(tmp_prefix):])
    # the first output is the one the tools look for, so it gets its final name last
    os.replace(tmps[0], job.outputs()[0])
    link_version(job)
    log(f"done: {job.label()}")
    return command


def link_version(job):
    """Point the name the workflows look for at the version just built, keeping any other version beside it."""
    if not job.link_name_rel:
        return
    dest = os.path.join(job.root, job.link_name_rel)
    target = os.path.basename(job.outputs_rel[0])
    if os.path.islink(dest) and os.readlink(dest) == target:
        return
    if os.path.lexists(dest) and not os.path.islink(dest):
        kept = os.path.join(job.root, f"{job.link_name_rel}_{recorded_version(dest) or 'unknown'}")
        if os.path.lexists(kept):
            sys.exit(f"{dest} is a directory and {kept} already exists: move one of them out of the way")
        os.replace(dest, kept)
        log(f"kept the index that was here as {os.path.basename(kept)}")
    elif os.path.islink(dest):
        os.remove(dest)
    os.symlink(target, dest)
    log(f"{job.link_name_rel} -> {target}")


def link_pointer(job, mode):
    dest = job.outputs()[0]
    os.makedirs(os.path.dirname(dest) or ".", exist_ok=True)
    if mode == "copy":
        shutil.copyfile(job.target, dest + BUILDING)
        os.replace(dest + BUILDING, dest)
    elif mode == "pointer-file":
        with open(dest + ".from" + BUILDING, "w") as fh:
            fh.write(job.target + "\n")
        os.replace(dest + ".from" + BUILDING, dest + ".from")
        return
    else:
        target = job.target
        shared = os.path.commonpath([os.path.dirname(dest), os.path.dirname(target)])
        if shared not in ("/", ""):
            target = os.path.relpath(job.target, os.path.dirname(dest))
        if os.path.lexists(dest + BUILDING):
            os.remove(dest + BUILDING)
        os.symlink(target, dest + BUILDING)
        os.replace(dest + BUILDING, dest)
    log(f"linked: {job.label()} -> {job.target}")


def adopt_linked_indexes(jobs):
    """An index of a linked fasta is the index of the file it points at: link it too instead of rebuilding.

    final_refs/Pf3D7.fasta is a symlink into the genome reference package, which indexes its genomes itself,
    so once that package has Pf3D7.fasta.bwt there is nothing to build here.
    """
    adopted = []
    for job in jobs:
        if job.state not in ("missing", "stale") or not job.link_source:
            continue
        targets = [expand(o, job.link_source) for o in job.row["outputs"].split(",")]
        if all(os.path.exists(t) for t in targets):
            job.state = "linkable"
            job.link_targets = targets
            adopted.append(job)
    return adopted


def dedupe_identical(jobs):
    """Two packages holding the same fasta need its index built once; the second one links to it.

    final_refs/Pf3D7.fasta is the genome reference package's genomes/Pf3D7.fasta, so a fresh install would
    otherwise bwa-index all six final references twice.
    """
    first, twins = {}, []
    for job in jobs:
        if job.state not in ("missing", "stale"):
            continue
        key = (os.path.realpath(job.link_source or job.source()), job.row["outputs"])
        if key in first:
            job.state = "linkable"
            job.link_targets = first[key].outputs()
            job.reason = f"the same index as {first[key].label()}"
            twins.append(job)
        else:
            first[key] = job
    return twins


def link_adopted(job):
    os.makedirs(os.path.dirname(job.outputs()[0]) or ".", exist_ok=True)
    for target, dest in zip(job.link_targets, job.outputs()):
        rel = os.path.relpath(target, os.path.dirname(dest))
        if os.path.lexists(dest):
            os.remove(dest)
        os.symlink(rel, dest)
    log(f"linked: {job.label()} -> the {os.path.basename(os.path.dirname(job.link_targets[0]))} copy")


def check_tools(groups):
    missing = []
    for group in groups:
        tool = group["tool"].split()[0]
        if shutil.which(tool) is None:
            missing.append(tool)
    if missing:
        sys.exit(
            "not on the PATH: "
            + ", ".join(sorted(set(missing)))
            + ". Run this in the workflows' container (see README.md), or use --only to build the rest."
        )


class Budget:
    """Memory and cores handed out to jobs as they start, the same rule schedule() estimates with."""

    def __init__(self, budget_gb, cores):
        self.free_gb = budget_gb
        self.free_cores = cores
        self.running = 0
        self.ready = threading.Condition()

    def take(self, job):
        with self.ready:
            while not (job.ram_gb <= self.free_gb + 1e-9 and (job.threads <= self.free_cores or not self.running)):
                self.ready.wait()
            self.free_gb -= job.ram_gb
            self.free_cores -= job.threads
            self.running += 1

    def give_back(self, job):
        with self.ready:
            self.free_gb += job.ram_gb
            self.free_cores += job.threads
            self.running -= 1
            self.ready.notify_all()


def run_groups(groups, work_dir, budget_gb, cores):
    failures = []
    for group in groups:
        log(
            f"{group['tool']}: {len(group['jobs'])} artifact(s), up to {group['parallel']} at once"
            f"{' x ' + str(group['threads']) + ' threads' if group['threads'] > 1 else ''}, "
            f"about {human_time(group['minutes'])}"
        )
        order = sorted(group["jobs"], key=lambda j: (-j.minutes, j.label()))
        budget = Budget(budget_gb, cores)

        def gated(job=None):
            budget.take(job)
            try:
                return run_job(job, work_dir)
            finally:
                budget.give_back(job)

        with ThreadPoolExecutor(max_workers=len(order)) as pool:
            for job, future in [(j, pool.submit(gated, j)) for j in order]:
                try:
                    future.result()
                except Exception as exc:  # one failure should not lose the other builds
                    sys.stderr.write(f"{exc}\n")
                    failures.append(job)
    return failures


# --------------------------------------------------------------------------- main


def parse_args(argv):
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("packages", nargs="*")
    parser.add_argument("--plan", action="store_true")
    parser.add_argument("--threads", type=int)
    parser.add_argument("--mem-gb", type=float)
    parser.add_argument("--reserve-gb", type=float, default=2.0)
    parser.add_argument("--work-dir")
    parser.add_argument("--only", action="append", default=[])
    parser.add_argument("--pointer-mode", choices=("symlink", "copy", "pointer-file"), default="symlink")
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--skip-blocked", action="store_true")
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument("--manifest")
    parser.add_argument("-h", "--help", action="store_true")
    args = parser.parse_args(argv)
    if args.help or not args.packages:
        print(__doc__.rstrip())
        sys.exit(0)
    if args.manifest is None:
        args.manifest = os.path.join(os.path.dirname(os.path.abspath(__file__)), "reference_artifacts.tsv")
    return args


def main(argv=None):
    args = parse_args(sys.argv[1:] if argv is None else argv)
    rows = load_manifest(args.manifest)
    packages = detect_packages(args.packages, rows)

    cores = args.threads or detect_cores()
    if args.mem_gb:
        budget_gb, mem_note = args.mem_gb, "--mem-gb"
    else:
        free, source = detect_memory()
        budget_gb = max(0.5, free / GB - args.reserve_gb)
        mem_note = f"{source}, {args.reserve_gb:.1f} GB held back"

    jobs, pointers = build_jobs(packages, rows, set(args.only), args.force)
    # an index that is already somewhere else, or would be built twice, is linked instead
    linkable = adopt_linked_indexes(jobs) + dedupe_identical(jobs)

    if not args.plan:
        for job in jobs:
            if job.state == "present" and job.link_name_rel:
                link_version(job)

    todo = [j for j in jobs if j.state in ("missing", "stale")]
    blocked = [j for j in todo if j.ram_gb > budget_gb]
    buildable = [j for j in todo if j.ram_gb <= budget_gb]
    groups = group_jobs(buildable, cores, budget_gb)
    total_gb = sum(j.out_gb for j in buildable)

    print_plan(packages, jobs, pointers, groups, blocked, linkable, cores, budget_gb, total_gb, mem_note,
               args.plan, args.verbose)
    if args.plan:
        return 0

    if blocked and not args.skip_blocked:
        sys.stderr.write(
            "refusing to start: the artifacts above need more memory than this machine has free. "
            "Download the archive named above, or pass --skip-blocked to build the rest.\n"
        )
        return 1
    check_tools(groups)
    work_dir = None
    if args.work_dir:
        os.makedirs(args.work_dir, exist_ok=True)
        work_dir = os.path.abspath(args.work_dir)
    for pointer in [p for p in pointers if p.state in ("missing", "stale")]:
        link_pointer(pointer, args.pointer_mode)
    failures = run_groups(groups, work_dir, budget_gb, cores)
    # after the builds, so an index linked to one of them has something to point at
    for job in linkable:
        if all(os.path.exists(t) for t in job.link_targets):
            link_adopted(job)
    if failures:
        sys.stderr.write(f"{len(failures)} artifact(s) failed: " + ", ".join(j.label() for j in failures) + "\n")
        return 1
    if blocked:
        sys.stderr.write(f"{len(blocked)} artifact(s) were skipped for want of memory, see above\n")
        return 1
    log(f"complete: {sum(len(g['jobs']) for g in groups)} built, {len(linkable) + len(pointers)} linked")
    return 0


if __name__ == "__main__":
    sys.exit(main())
