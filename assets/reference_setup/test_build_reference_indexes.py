#!/usr/bin/env python3
"""Tests for build_reference_indexes.py, its manifest, and the estimates in it.

  pytest assets/reference_setup/

on this machine, with the one conda environment that has both pytest and the lab's packages:

  ~/.local/share/mamba/envs/plasgenomicsutils/bin/python -m pytest assets/reference_setup/

Nothing here builds a real index: the end-to-end tests index a 200 bp synthetic fasta with samtools
faidx, and skip when samtools is not on the PATH.
"""

import os
import shutil
import subprocess
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import build_reference_indexes as bri  # noqa: E402

MANIFEST = os.path.join(os.path.dirname(os.path.abspath(__file__)), "reference_artifacts.tsv")
PLACEHOLDERS = {"source", "out", "out_prefix", "threads", "name", "root"}


COLUMNS = ["package", "artifact", "kind", "tool", "threading", "source", "outputs", "out_gb", "ram_gb",
           "ram_gb_floor", "minutes", "estimate_basis", "version_cmd", "command", "notes"]


def pick(rows, package, artifact):
    return next(r for r in rows if r["package"] == package and r["artifact"] == artifact)


def row_text(**cells):
    """One manifest row, unnamed columns left as '-'."""
    unknown = set(cells) - set(COLUMNS)
    assert not unknown, unknown
    return "\t".join(cells.get(name, "-") for name in COLUMNS)


# --------------------------------------------------------------------------- the manifest


@pytest.fixture(scope="module")
def rows():
    return bri.load_manifest(MANIFEST)


def test_every_package_has_a_marker(rows):
    packages = {r["package"] for r in rows}
    markers = {r["package"]: r["source"] for r in rows if r["kind"] == "marker"}
    assert set(markers) == packages
    assert all(marker and "*" not in marker for marker in markers.values())


def test_package_and_artifact_together_name_one_row(rows):
    """--only takes package/artifact, so that pair has to be unique."""
    keys = [(r["package"], r["artifact"]) for r in rows]
    assert len(keys) == len(set(keys))


def test_kinds_are_known(rows):
    assert {r["kind"] for r in rows} <= {"marker", "ingredient", "derived", "pointer"}


def test_derived_rows_are_complete(rows):
    for row in [r for r in rows if r["kind"] == "derived"]:
        assert row["tool"], row["artifact"]
        assert row["outputs"], row["artifact"]
        assert row["command"], row["artifact"]
        assert row["threading"] in ("single", "multi"), row["artifact"]
        assert row["estimate_basis"], row["artifact"]
        for cell in ("out_gb", "ram_gb", "ram_gb_floor", "minutes"):
            bri.estimate(row[cell], 1.0)  # raises if it does not parse


def test_commands_only_use_placeholders_the_script_fills(rows):
    for row in [r for r in rows if r["kind"] == "derived"]:
        for token in row["command"].split():
            if "{" in token:
                name = token[token.index("{") + 1:token.index("}")]
                assert name in PLACEHOLDERS, f"{row['artifact']} uses {{{name}}}"


def test_outputs_name_the_file_the_tools_look_for(rows):
    """The first output is the sentinel, renamed last, so it must be the one a tool checks for."""
    sentinels = {r["artifact"]: r["outputs"].split(",")[0] for r in rows if r["kind"] == "derived"}
    assert sentinels["plasmodium_bwa"].endswith(".bwt")
    assert sentinels["plasmodium_blastdb"].endswith("_blastdb.ndb")
    assert sentinels["plasmodium_bowtie2"].endswith(".1.bt2")
    assert sentinels["host_filter_minimap2"] == "{stem}.mmi"


def test_pointer_rows_say_where_their_names_come_from(rows):
    for row in [r for r in rows if r["kind"] == "pointer"]:
        assert row["command"].startswith("link-from-table ")
        assert ":" in row["source"], "a pointer source names the package it points into"


def test_the_measured_estimates_reproduce_what_was_measured(rows):
    """The njh measurements the factors were fitted to, so a careless edit to them fails here."""
    mmi = pick(rows, "plasmodium_refs", "host_filter_minimap2")
    assert bri.estimate(mmi["out_gb"], 3.12) == pytest.approx(8.84, abs=0.05)
    assert bri.estimate(mmi["ram_gb"], 3.12) == pytest.approx(22.5, abs=0.3)
    assert bri.estimate(mmi["minutes"], 8.84) == pytest.approx(7.25, abs=0.2)

    bwa = pick(rows, "plasmodium_refs", "host_filter_bwa")
    assert bri.estimate(bwa["out_gb"], 3.54) == pytest.approx(7.08, abs=0.05)
    assert bri.estimate(bwa["ram_gb"], 3.54) == pytest.approx(6.0, abs=0.3)
    assert bri.estimate(bwa["minutes"], 7.08) == pytest.approx(66, abs=2)


# --------------------------------------------------------------------------- small pieces


@pytest.mark.parametrize(
    "path,stem",
    [
        ("genomes/Pf3D7.fasta", "genomes/Pf3D7"),
        ("host/GRCh38.p14.fa", "host/GRCh38.p14"),
        ("x.fna", "x"),
        ("pf_genome.fasta.gz", "pf_genome"),
        ("salmon_index", "salmon_index"),
    ],
)
def test_stem_matches_how_the_workflows_derive_an_mmi_path(path, stem):
    """subworkflows/local/WGS/run_wgs_preprocess_plasmodium.nf does this same substitution."""
    assert bri.stem_of(path) == stem


def test_estimate_reads_factors_and_absolutes():
    assert bri.estimate("2.83x", 2.0) == pytest.approx(5.66)
    assert bri.estimate("9.6", 2.0) == 9.6
    assert bri.estimate("", 2.0) == 0.0


def test_human_time():
    assert bri.human_time(0.4) == "< 1 min"
    assert bri.human_time(66) == "1 h 06 min"


# --------------------------------------------------------------------------- packages and state


def fake_fasta(path, n=4, length=50):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        for i in range(n):
            fh.write(f">contig{i}\n" + ("ACGT" * (length // 4)) + "\n")
    return path


@pytest.fixture
def tree(tmp_path):
    """A reference tree: one root that every archive fills, recognised by its master manifest."""
    root = tmp_path / "plasmodium_refs_v1"
    for name in ("Pf3D7", "PvP01", "PmUG01", "Poc221", "Pow222", "PkH"):
        fake_fasta(str(root / "genomes" / f"{name}.fasta"))
    fake_fasta(str(root / "wgs_resources" / "separation_genome" / "allPfPvPmPocPowPk.fasta"))
    fake_fasta(str(root / "rnaseq_resources" / "host2_genome.fasta"))
    (root / "genomes.tsv").write_text("genome\tspecies\n")
    (root / "manifest.tsv").write_text("param\tpath\tarchive\n")
    rows = ["species\tfinal_genome_fasta"]
    for species, genome in (("pf", "Pf3D7"), ("pv", "PvP01"), ("pm", "PmUG01"),
                            ("poc", "Poc221"), ("pow", "Pow222"), ("pk", "PkH")):
        rows.append(f"{species}\t../genomes/{genome}.fasta")
    (root / "wgs_resources" / "final_refs.tsv").write_text("\n".join(rows) + "\n")
    return root


def test_the_tree_is_found_by_its_marker(tree, rows):
    assert bri.detect_packages([str(tree)], rows) == {"plasmodium_refs": str(tree)}


def test_a_directory_that_is_not_a_package_is_refused(tmp_path, rows):
    with pytest.raises(SystemExit):
        bri.detect_packages([str(tmp_path)], rows)


def test_state_is_missing_then_present_then_stale(tree, rows):
    packages = {"plasmodium_refs": str(tree)}
    only = {"plasmodium_refs/plasmodium_fai"}
    jobs, _ = bri.build_jobs(packages, rows, only, force=False)
    assert jobs and all(j.state == "missing" for j in jobs)

    for job in jobs:
        open(job.sentinel(), "w").close()
    jobs, _ = bri.build_jobs(packages, rows, only, force=False)
    assert all(j.state == "present" for j in jobs)

    # touching a source makes its index stale, and --force makes every index stale
    os.utime(jobs[0].source(), (9e8 + 1e6, 9e8 + 1e6))
    os.utime(jobs[0].sentinel(), (9e8, 9e8))
    jobs, _ = bri.build_jobs(packages, rows, only, force=False)
    assert sum(1 for j in jobs if j.state == "stale") == 1
    jobs, _ = bri.build_jobs(packages, rows, only, force=True)
    assert all(j.state == "stale" for j in jobs)


def test_output_prefix_and_suffixes_of_a_multi_file_index(tree, rows):
    jobs, _ = bri.build_jobs({"plasmodium_refs": str(tree)}, rows, {"plasmodium_refs/plasmodium_bwa"}, False)
    job = next(j for j in jobs if j.source_rel.endswith("Pf3D7.fasta"))
    assert job.out_prefix_rel() == "genomes/Pf3D7.fasta"
    assert sorted(job.suffixes()) == sorted([".bwt", ".amb", ".ann", ".pac", ".sa"])
    assert job.sentinel().endswith("Pf3D7.fasta.bwt")

    jobs, _ = bri.build_jobs({"plasmodium_refs": str(tree)}, rows, {"plasmodium_refs/plasmodium_blastdb"}, False)
    job = next(j for j in jobs if j.source_rel.endswith("Pf3D7.fasta"))
    assert job.out_prefix_rel() == "genomes/Pf3D7_blastdb"

    jobs, _ = bri.build_jobs({"plasmodium_refs": str(tree)}, rows, {"plasmodium_refs/plasmodium_bowtie2"}, False)
    job = next(j for j in jobs if j.source_rel.endswith("Pf3D7.fasta"))
    assert job.out_prefix_rel() == "genomes/Pf3D7"


# --------------------------------------------------------------------------- pointers
#
# No row of reference_artifacts.tsv is a pointer any more: pointers existed so the WGS package's
# final_refs/ could link into the genome package's genomes/ instead of shipping the same six FASTAs
# twice, and in one tree those are the same directory. The machinery is still here for a tree whose
# parts are kept on different filesystems, so these tests give it a table of their own.


@pytest.fixture
def pointer_rows(rows):
    """
    The real rows plus a pointer row and a derived row that indexes what it points at, since the
    shipped table has neither: a pointer is only worth anything when something would index the copy
    it stands in for, which is what dedupe_identical then has to notice.
    """
    pointer = dict.fromkeys(rows[0], "")   # load_manifest turns a table's "-" into "", so match that
    pointer.update(package="plasmodium_refs", artifact="final_refs", kind="pointer",
                   source="plasmodium_refs:genomes/{name}.fasta", outputs="final_refs/{name}.fasta",
                   command="link-from-table wgs_resources/final_refs.tsv final_genome_fasta")
    bwa = dict(pick(rows, "plasmodium_refs", "plasmodium_bwa"))
    bwa.update(artifact="final_refs_bwa", source="final_refs/*.fasta")
    return rows + [pointer, bwa]


@pytest.fixture
def absent_target_rows(pointer_rows):
    """The same pointer, aimed at a directory that was not given on the command line."""
    rows = [dict(r) for r in pointer_rows]
    for row in rows:
        if row["kind"] == "pointer":
            row["source"] = "elsewhere:genomes/{name}.fasta"
    return rows


def test_pointers_find_their_target_and_are_not_indexed_twice(tree, pointer_rows):
    packages = {"plasmodium_refs": str(tree)}
    jobs, pointers = bri.build_jobs(packages, pointer_rows, set(), False)
    assert len(pointers) == 6
    assert all(p.state == "missing" for p in pointers)
    assert all(p.target and os.path.exists(p.target) for p in pointers)

    # a pointed-at file needs no bwa index of its own: the tree indexes the same file already
    twins = bri.dedupe_identical(jobs)
    twin_labels = {t.label() for t in twins}
    assert any("final_refs/Pf3D7.fasta.bwt" in label for label in twin_labels)
    assert not any("genomes/Pf3D7.fasta.bwt" in label for label in twin_labels)


def test_pointers_are_linked_relatively_and_resolve(tree, pointer_rows):
    packages = {"plasmodium_refs": str(tree)}
    _, pointers = bri.build_jobs(packages, pointer_rows, set(), False)
    for pointer in pointers:
        bri.link_pointer(pointer, "symlink")
    dest = tree / "final_refs" / "Pf3D7.fasta"
    assert os.path.islink(dest)
    assert not os.path.isabs(os.readlink(dest)), "trees moved together should keep working"
    assert os.path.realpath(dest) == os.path.realpath(tree / "genomes" / "Pf3D7.fasta")
    assert open(dest).read() == open(tree / "genomes" / "Pf3D7.fasta").read()


def test_pointer_file_mode_for_filesystems_without_symlinks(tree, pointer_rows):
    packages = {"plasmodium_refs": str(tree)}
    _, pointers = bri.build_jobs(packages, pointer_rows, set(), False)
    bri.link_pointer(pointers[0], "pointer-file")
    note = tree / "final_refs" / "Pf3D7.fasta.from"
    assert os.path.exists(note)
    assert note.read_text().strip().endswith("genomes/Pf3D7.fasta")


def test_a_missing_pointer_target_is_reported_not_guessed(tree, absent_target_rows):
    _, pointers = bri.build_jobs({"plasmodium_refs": str(tree)}, absent_target_rows, set(), False)
    assert pointers and all(p.state == "no-source" for p in pointers)
    assert all("elsewhere" in p.reason for p in pointers)


# --------------------------------------------------------------------------- scheduling


class FakeJob:
    def __init__(self, minutes, ram_gb, threads=1, name="j"):
        self.minutes = minutes
        self.ram_gb = ram_gb
        self.threads = threads
        self._name = name

    def label(self):
        return self._name


def test_small_jobs_run_beside_a_big_one_instead_of_queueing_behind_it():
    """A human genome and twenty Plasmodium ones: the twenty should not wait for the one."""
    jobs = [FakeJob(66, 6.0, name="human")] + [FakeJob(1, 0.5, name=f"pf{i}") for i in range(20)]
    minutes, at_once, peak = bri.schedule(jobs, cores=8, budget_gb=12.0)
    assert minutes == pytest.approx(66, abs=1), "the big job sets the wall time, the small ones hide under it"
    assert at_once > 1
    assert peak <= 12.0


def test_a_tight_budget_serialises():
    jobs = [FakeJob(10, 6.0, name=f"g{i}") for i in range(3)]
    minutes, at_once, _ = bri.schedule(jobs, cores=8, budget_gb=7.0)
    assert at_once == 1
    assert minutes == pytest.approx(30, abs=0.1)


def test_the_budget_is_never_exceeded():
    jobs = [FakeJob(5, 4.0, name=f"g{i}") for i in range(10)]
    _, _, peak = bri.schedule(jobs, cores=16, budget_gb=10.0)
    assert peak <= 10.0


def test_cores_are_not_oversubscribed():
    jobs = [FakeJob(5, 0.1, threads=4, name=f"g{i}") for i in range(10)]
    _, at_once, _ = bri.schedule(jobs, cores=8, budget_gb=100.0)
    assert at_once == 2


def test_a_job_too_big_for_the_machine_is_blocked_not_queued(tree, rows, capsys):
    """The 16 GB machine case: told it cannot before anything starts, not twenty minutes in."""
    code = bri.main(["--plan", "--mem-gb", "14", "--threads", "4", str(tree)])
    assert code == 0
    jobs, _ = bri.build_jobs({"plasmodium_refs": str(tree)}, rows, set(), False)
    mmi = pick(rows, "plasmodium_refs", "host_filter_minimap2")
    assert bri.estimate(mmi["ram_gb"], 3.12) > 14, "a human minimap2 index does not fit in 16 GB"


# --------------------------------------------------------------------------- building, for real but tiny


@pytest.fixture
def tiny_pkg(tmp_path):
    """A package of one 200 bp fasta, with a manifest of just the samtools faidx row."""
    root = tmp_path / "plasmodium_refs_v1"
    fake_fasta(str(root / "genomes" / "Tiny.fasta"))
    (root / "genomes.tsv").write_text("genome\tspecies\n")
    manifest = tmp_path / "manifest.tsv"
    header = "\t".join(COLUMNS)
    marker = row_text(package="plasmodium_refs", artifact="package_marker", kind="marker",
                      source="genomes.tsv", notes="marker")
    faidx = row_text(package="plasmodium_refs", artifact="tiny_fai", kind="derived", tool="samtools faidx",
                     threading="single", source="genomes/*.fasta", outputs="{path}.fai", out_gb="0.00001x",
                     ram_gb="0.1x", ram_gb_floor="0.05", minutes="0.1x", estimate_basis="estimated",
                     command="samtools faidx {source} --fai-idx {out}", notes="fai")
    manifest.write_text("\n".join([header, marker, faidx]) + "\n")
    return root, str(manifest)


@pytest.mark.skipif(shutil.which("samtools") is None, reason="samtools is not on the PATH")
def test_builds_an_index_and_leaves_nothing_behind(tiny_pkg):
    root, manifest = tiny_pkg
    assert bri.main(["--manifest", manifest, str(root)]) == 0
    fai = root / "genomes" / "Tiny.fasta.fai"
    assert fai.exists() and fai.read_text().startswith("contig0")
    assert not list((root / "genomes").glob("*.building*")), "no temporary file is left behind"


@pytest.mark.skipif(shutil.which("samtools") is None, reason="samtools is not on the PATH")
def test_a_second_run_rebuilds_nothing(tiny_pkg, capsys):
    root, manifest = tiny_pkg
    assert bri.main(["--manifest", manifest, str(root)]) == 0
    before = os.stat(root / "genomes" / "Tiny.fasta.fai").st_mtime_ns
    capsys.readouterr()
    assert bri.main(["--manifest", manifest, str(root)]) == 0
    assert "0 to build" in capsys.readouterr().out
    assert os.stat(root / "genomes" / "Tiny.fasta.fai").st_mtime_ns == before


@pytest.mark.skipif(shutil.which("samtools") is None, reason="samtools is not on the PATH")
def test_building_elsewhere_still_puts_the_index_beside_its_fasta(tiny_pkg, tmp_path):
    """--work-dir, for a package on NFS: the index is made on local disk and moved into place."""
    root, manifest = tiny_pkg
    work = tmp_path / "scratch"
    assert bri.main(["--manifest", manifest, "--work-dir", str(work), str(root)]) == 0
    assert (root / "genomes" / "Tiny.fasta.fai").exists()
    assert not list(work.glob("*")), "the work directory is left clean"


def test_a_failed_build_never_leaves_a_file_at_its_final_name(tiny_pkg, monkeypatch):
    """A killed or failing tool must not leave something that the next run takes for a finished index."""
    root, manifest = tiny_pkg
    rows = bri.load_manifest(manifest)
    row = next(r for r in rows if r["kind"] == "derived")
    # a "tool" that writes its output and then fails, the worst case for the rename-on-success rule
    row["command"] = "sh -c" + " " + shlex_quote(f"printf half > \"$1\"; exit 3")
    row["command"] += " sh {out}"
    jobs, _ = bri.build_jobs({"plasmodium_refs": str(root)}, rows, set(), False)
    with pytest.raises(RuntimeError):
        bri.run_job(jobs[0], None)
    assert not (root / "genomes" / "Tiny.fasta.fai").exists()
    # and the leftover is cleared by the next attempt rather than mistaken for a finished index
    leftovers = list((root / "genomes").glob("*.building*"))
    assert leftovers, "the partial write went to a temporary name"
    bri.clear_leftovers(jobs[0], None)
    assert not list((root / "genomes").glob("*.building*"))


def shlex_quote(s):
    import shlex

    return shlex.quote(s)


def test_the_script_runs_as_a_command(tmp_path):
    """--plan is the mode people are told to run first, so it has to work from the shell."""
    out = subprocess.run(
        [sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "build_reference_indexes.py")],
        capture_output=True,
        text=True,
    )
    assert out.returncode == 0
    assert "--plan" in out.stdout, "with no arguments it prints its usage"


@pytest.mark.parametrize(
    "artifact,tool",
    [
        ("plasmodium_fai", "samtools"),
        ("plasmodium_bwa", "bwa"),
        ("plasmodium_bowtie2", "bowtie2-build"),
        ("plasmodium_blastdb", "makeblastdb"),
    ],
)
def test_the_shipped_commands_build_their_index_on_a_200_bp_fasta(tree, rows, artifact, tool):
    """The manifest's own command lines, run for real on something tiny: names, prefixes and renames.

    This is the check that a multi-file index is named the way its tool names it. A blast database's
    files all begin .n, so a prefix worked out carelessly from them comes out one character too long.
    """
    if shutil.which(tool) is None:
        pytest.skip(f"{tool} is not on the PATH")
    code = bri.main(["--manifest", MANIFEST, "--only", f"plasmodium_refs/{artifact}", str(tree)])
    assert code == 0
    row = pick(rows, "plasmodium_refs", artifact)
    for template in row["outputs"].split(","):
        made = tree / bri.expand(template, "genomes/Pf3D7.fasta")
        assert made.exists() and made.stat().st_size > 0, f"{made} was not made"
    assert not list((tree / "genomes").glob("*building*")), "no temporary file is left behind"


# --------------------------------------------------------------------------- the salmon index


def test_the_salmon_index_is_built_from_ingredients_the_package_ships(rows):
    """It used to be shipped whole: 9.6 GB pinned to one salmon version. Now its 1.1 GB of input is."""
    index = pick(rows, "plasmodium_refs", "salmon_index")
    assert index["kind"] == "derived"
    gentrome = index["source"]
    ingredients = pick(rows, "plasmodium_refs", "salmon_gentrome")["source"].split(",")
    assert gentrome in ingredients, "the index's source has to be one of the files the package ships"
    assert index["version_cmd"] == "salmon --version"


def test_the_salmon_index_command_uses_the_tree_the_rnaseq_archive_unpacks_into(rows):
    """Its second input is a path in the command, which no source glob checks, and the workflow looks beside it."""
    index = pick(rows, "plasmodium_refs", "salmon_index")
    ingredients = pick(rows, "plasmodium_refs", "salmon_gentrome")["source"].split(",")
    named = [w[len("{root}/"):] for w in index["command"].split() if w.startswith("{root}/")]
    assert named and set(named) <= set(ingredients)
    assert index["outputs"] == "rnaseq_resources/salmon_index"


def test_an_index_pinned_to_a_tool_version_is_named_after_it(rows):
    """salmon refuses another version's index, so each one is kept under its own name."""
    for row in [r for r in rows if r["version_cmd"]]:
        assert len(row["outputs"].split(",")) == 1, f"{row['artifact']}: stamp one output, not several"
        assert "{" not in row["outputs"], f"{row['artifact']}: the stamped name cannot also be templated"


def test_tool_version_reads_a_version_and_survives_a_missing_tool(tmp_path):
    stub = tmp_path / "printer"
    stub.write_text("#!/bin/sh\necho 'salmon 2.8.0'\n")
    stub.chmod(0o755)
    bri._versions.clear()
    assert bri.tool_version(f"{stub} --version") == "2.8.0"
    bri._versions.clear()
    assert bri.tool_version(str(tmp_path / "not-a-tool")) is None


@pytest.fixture
def stamped_pkg(tmp_path):
    """A package whose one artifact is a directory named after the version of the tool that built it."""
    root = tmp_path / "plasmodium_refs_v1"
    fake_fasta(str(root / "genomes" / "Tiny.fasta"))
    (root / "genomes.tsv").write_text("genome\tspecies\n")
    tool = tmp_path / "faketool"

    def set_version(version):
        tool.write_text(
            "#!/bin/sh\n"
            f'if [ "$1" = "--version" ]; then echo "faketool {version}"; exit 0; fi\n'
            'mkdir -p "$2"\n'
            f'printf \'{{"tool_version": "{version}"}}\' > "$2/info.json"\n'
        )
        tool.chmod(0o755)
        bri._versions.clear()

    set_version("1.2.3")
    manifest = tmp_path / "manifest.tsv"
    manifest.write_text(
        "\n".join([
            "\t".join(COLUMNS),
            row_text(package="plasmodium_refs", artifact="package_marker", kind="marker", source="genomes.tsv"),
            row_text(package="plasmodium_refs", artifact="stamped", kind="derived", tool=str(tool),
                     threading="single", source="genomes/Tiny.fasta", outputs="idx", out_gb="0.001",
                     ram_gb="0.1", ram_gb_floor="0.05", minutes="0.1", estimate_basis="estimated",
                     version_cmd=f"{tool} --version",
                     command=f"{tool} index {{out}}"),
        ]) + "\n"
    )
    return root, str(manifest), set_version


def test_a_stamped_index_is_built_under_its_version_with_the_plain_name_pointing_at_it(stamped_pkg):
    root, manifest, _ = stamped_pkg
    assert bri.main(["--manifest", manifest, str(root)]) == 0
    assert (root / "idx_1.2.3" / "info.json").exists()
    assert os.path.islink(root / "idx"), "the name the workflows look for is a link"
    assert os.readlink(root / "idx") == "idx_1.2.3", "a relative link, so the package can be moved"
    assert (root / "idx" / "info.json").exists()


def test_a_new_tool_version_builds_beside_the_old_index_instead_of_failing(stamped_pkg, capsys):
    root, manifest, set_version = stamped_pkg
    assert bri.main(["--manifest", manifest, str(root)]) == 0
    set_version("2.11.0")
    capsys.readouterr()
    assert bri.main(["--manifest", manifest, str(root)]) == 0
    out = capsys.readouterr().out
    assert "idx was built by 1.2.3" in out and "2.11.0" in out, out
    assert (root / "idx_1.2.3" / "info.json").exists(), "the old index is kept, not overwritten"
    assert (root / "idx_2.11.0" / "info.json").exists()
    assert os.readlink(root / "idx") == "idx_2.11.0"


def test_a_stamped_index_already_there_is_not_rebuilt(stamped_pkg, capsys):
    root, manifest, _ = stamped_pkg
    assert bri.main(["--manifest", manifest, str(root)]) == 0
    capsys.readouterr()
    assert bri.main(["--manifest", manifest, str(root)]) == 0
    assert "0 to build" in capsys.readouterr().out


def test_an_index_downloaded_under_the_plain_name_is_kept_not_clobbered(stamped_pkg):
    """A downloaded archive unpacks to `idx`; building moves it aside under the version it records."""
    root, manifest, _ = stamped_pkg
    (root / "idx").mkdir()
    (root / "idx" / "info.json").write_text('{"tool_version": "0.9.0"}')
    assert bri.main(["--manifest", manifest, str(root)]) == 0
    assert (root / "idx_0.9.0" / "info.json").read_text() == '{"tool_version": "0.9.0"}'
    assert os.readlink(root / "idx") == "idx_1.2.3"


def test_without_the_tool_the_plan_says_the_name_is_decided_at_build_time(stamped_pkg, capsys):
    root, manifest, set_version = stamped_pkg
    os.remove(manifest.replace("manifest.tsv", "faketool"))
    bri._versions.clear()
    assert bri.main(["--manifest", manifest, "--plan", str(root)]) == 0
    out = capsys.readouterr().out
    assert "idx_<version>" in out, out
    assert "did not run here" in out


def test_a_command_can_name_a_second_input_under_the_package_root(stamped_pkg):
    """`{root}`: salmon index needs the decoy list as well as the gentrome."""
    root, manifest, _ = stamped_pkg
    rows = bri.load_manifest(manifest)
    row = next(r for r in rows if r["kind"] == "derived")
    row["command"] = row["command"] + " {root}/genomes/Tiny.fasta"
    jobs, _ = bri.build_jobs({"plasmodium_refs": str(root)}, rows, set(), False)
    command = bri.run_job(jobs[0], None, dry_run=True)
    assert command[-1] == os.path.join(str(root), "genomes/Tiny.fasta")


# --------------------------------------------------------------------------- make_salmon_gentrome.sh

GENTROME_SH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "make_salmon_gentrome.sh")


@pytest.fixture
def rnaseq_parts(tmp_path):
    """The files the RNA-seq package ships that the gentrome is put back together from."""
    import gzip

    root = tmp_path / "plasmodium_refs_v1"
    root.mkdir()
    (root / "host2_genome.fasta").write_text(
        ">PF3D7_0100100.1 cdna\nACGTACGTAC\n>PF3D7_0100200.1 cdna\nTTTTGGGGCC\n"
        ">ENST00000001.1|ENSG1|x\nAAAACCCCGG\n>ENST00000002.1|ENSG2|x\nGGGGTTTTAA\n"
    )
    (root / "host2_remove_contigs.txt").write_text("ENST00000001.1|ENSG1|x\nENST00000002.1|ENSG2|x\n")
    with gzip.open(root / "pf_genome.fasta.gz", "wt") as fh:
        fh.write(">Pf3D7_01_v3 chr1\nACGTACGTAC\n")
    (root / "GRCh38.p14.fasta").write_text(">chr21 human\nACGTRYKMNN\n")
    return root


def run_gentrome(root, *extra):
    return subprocess.run(
        ["bash", GENTROME_SH,
         "--host2", str(root / "host2_genome.fasta"),
         "--host2-contigs", str(root / "host2_remove_contigs.txt"),
         "--pf-genome", str(root / "pf_genome.fasta.gz"),
         "--human", str(root / "GRCh38.p14.fasta"),
         *extra],
        capture_output=True, text=True,
    )


def gentrome_names(root):
    import gzip

    with gzip.open(root / "salmon_build" / "gentrome_dual.fa.gz", "rt") as fh:
        return [line[1:].split()[0] for line in fh if line.startswith(">")]


def test_the_gentrome_puts_the_human_transcripts_first(rnaseq_parts):
    """Ties go by order in the gentrome: Pf first moved Pf counts 0.15-1.7% (arwen, December 2026)."""
    out = run_gentrome(rnaseq_parts)
    assert out.returncode == 0, out.stdout + out.stderr
    assert gentrome_names(rnaseq_parts) == [
        "ENST00000001.1|ENSG1|x", "ENST00000002.1|ENSG2|x",   # human transcripts
        "PF3D7_0100100.1", "PF3D7_0100200.1",                 # then Pf
        "chr21", "Pf3D7_01_v3",                               # then the genomes, the decoys
    ]
    decoys = (rnaseq_parts / "salmon_build" / "decoys_dual.txt").read_text().split()
    assert decoys == ["chr21", "Pf3D7_01_v3"]


def test_iupac_codes_become_n_only_when_asked(rnaseq_parts):
    """NCBI's GRCh38.p14 writes IUPAC codes where GENCODE writes N; 702 of 706 decoys then match."""
    import gzip

    assert run_gentrome(rnaseq_parts, "--iupac-to-n").returncode == 0
    with gzip.open(rnaseq_parts / "salmon_build" / "gentrome_dual.fa.gz", "rt") as fh:
        masked = fh.read()
    assert "ACGTNNNNNN" in masked and "ACGTRYKMNN" not in masked
    assert run_gentrome(rnaseq_parts).returncode == 0
    with gzip.open(rnaseq_parts / "salmon_build" / "gentrome_dual.fa.gz", "rt") as fh:
        assert "ACGTRYKMNN" in fh.read()


def test_the_gentrome_refuses_a_contigs_file_that_does_not_belong_to_the_fasta(rnaseq_parts):
    (rnaseq_parts / "host2_remove_contigs.txt").write_text("not-a-transcript\n")
    out = run_gentrome(rnaseq_parts)
    assert out.returncode != 0
    assert "belong together" in out.stderr
    assert not (rnaseq_parts / "salmon_build" / "gentrome_dual.fa.gz").exists()


def test_the_gentrome_refuses_a_decoy_that_is_also_a_transcript(rnaseq_parts):
    """salmon would quantify a genome contig as a transcript instead."""
    (rnaseq_parts / "GRCh38.p14.fasta").write_text(">PF3D7_0100100.1 clash\nACGT\n")
    out = run_gentrome(rnaseq_parts)
    assert out.returncode != 0
    assert "same name" in out.stderr
