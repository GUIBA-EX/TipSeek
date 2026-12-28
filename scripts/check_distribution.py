"""Check installed TipSeek binaries on deterministic synthetic UCE and SCO fixtures."""
import fcntl
import hashlib
import os
import json
from pathlib import Path
import random
import subprocess
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]
CLI = ROOT / "cli" / "tipseek"
# Byte-level baseline from v1.6.10, including contig length and support metadata.
EXPECTED = "4a94e113a6f46c22c04fe6b4d25bc55440395ff011d149c2f5d6cd5fbb8a7d3d"


def run(*args, fail=False, env=None):
    proc = subprocess.run([CLI, *args], capture_output=True, text=True, env=env)
    if proc.returncode != int(fail):
        raise AssertionError((args, proc.returncode, proc.stderr))
    return proc.stderr if fail else proc.stdout


def check_profile(folder):
    profile = folder / "performance"
    assert {p.name for p in profile.iterdir()} == {
        "stages.tsv", "storage.tsv", "cache.tsv", "memory.tsv", "summary.json"}
    summary = json.loads((profile / "summary.json").read_text())
    assert summary["max_process_rss_kib"] > 0
    assert summary["tree_sample_interval_ms"] == 200
    storage = (profile / "storage.tsv").read_text().splitlines()[1:]
    for column, field in enumerate(("files", "logical_bytes", "allocated_bytes"), 1):
        assert summary[field] == sum(int(row.split("\t")[column]) for row in storage)
    assert "workflow\ttotal\t" in (profile / "stages.tsv").read_text()
    return summary


def check_restart(root, base_args, original):
    table = root / "sample table.tsv"
    row = table.read_text()
    dest = root / "restart"
    args = base_args.copy()
    args[args.index(root / "results")] = dest
    args += ["--memory", "512M", "--workflow-profile", "--uce-flank-stats",
             "--cleanup-intermediates"]
    table.write_text(row + row.replace("sample\t", "second\t"))
    # Fault injection leaves the same executable identity before and after retry.
    components = root / "components"
    components.mkdir()
    for executable in (CLI.parent / "bin").iterdir():
        if executable.name != "uce_filter":
            (components / executable.name).symlink_to(executable)
    wrapper = components / "uce_filter"
    wrapper.write_text("""#!/bin/sh
case "$*" in
    *2_Second*)
        if [ -n "$FAIL_SECOND" ]; then exit 7; fi
        if [ -n "$BLOCK" ]; then
            touch "$BLOCK"
            i=0
            while [ ! -f "$GATE" ] && [ "$i" -lt 150 ]; do
                sleep 0.1
                i=$((i+1))
            done
            rm -f "$BLOCK"
            exit 7
        fi
        ;;
esac
exec "$REAL_FILTER" "$@"
""")
    wrapper.chmod(0o755)
    env = dict(os.environ, GM2_COMPONENT_DIR=str(components),
               REAL_FILTER=str(CLI.parent / "bin/uce_filter"))
    assert "2_Second" in run(*args, fail=True, env=dict(env, FAIL_SECOND="1"))
    fasta = dest / "1_Sample/results/test.fasta"
    timestamp = fasta.stat().st_mtime_ns
    assert fasta.read_bytes() == original
    assert "state\tfailed" in (dest / "workflow_status.tsv").read_text()
    partial = dest / "2_Second/partial"
    partial.write_text("incomplete")
    run(*args, "--resume", env=env)
    assert not partial.exists()
    assert list(dest.glob(".tipseek/uce/*/partial-*/2_Second/2_Second/partial"))
    assert not (dest / "1_Sample/filtered").exists()
    assert fasta.stat().st_mtime_ns == timestamp
    assert (dest / "2_Second/results/test.fasta").read_bytes() == original
    report = json.loads((dest / "run_summary.json").read_text())
    assert check_profile(dest)["cpu_us"] == report["cpu_us"]
    assert report["reused"] == 1 and report["success"]
    assert report["workers"] == report["max_jobs"] == 1
    assert 0 < report["filter_bank_mib"] <= 256
    assert report["max_process_rss_kib"] > 0 and report["cpu_us"] > 0
    assert "1_Sample\treused" in (dest / "resource_usage.tsv").read_text()
    assert "1_Sample\ttest\t1\t171\t161" in (dest / "uce_flanks.tsv").read_text()
    assert "\t171\t161\t2\t0\t1\n" in (dest / "sample_summary.tsv").read_text()
    # Kill the dispatcher while its second filter is alive. The child must
    # retain the lock until it stops writing, even though its parent is gone.
    interrupted = args.copy()
    crashed = root / "killed"
    interrupted[interrupted.index(dest)] = crashed
    marker = root / "worker-started"
    gate = root / "worker-may-exit"
    with subprocess.Popen([CLI, *interrupted], env=dict(env, BLOCK=str(marker), GATE=str(gate)),
                          stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL) as proc:
        try:
            for _ in range(500):
                if marker.exists() or proc.poll() is not None:
                    break
                time.sleep(0.02)
            assert marker.exists()
            proc.kill()
            proc.wait()
            assert "cannot lock" in run(*interrupted, "--resume", fail=True, env=env)
        finally:
            gate.touch()
            if proc.poll() is None:
                proc.kill()
    for _ in range(500):
        if not marker.exists():
            break
        time.sleep(0.02)
    assert not marker.exists()
    fd = os.open(crashed, os.O_RDONLY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
    finally:
        os.close(fd)
    run(*interrupted, "--resume", env=env)
    assert json.loads((crashed / "run_summary.json").read_text())["reused"] == 1
    assert (crashed / "sample_summary.tsv").read_bytes() == (dest / "sample_summary.tsv").read_bytes()
    # A real, parseable running record after interruption is retryable.
    state = dest / "workflow_status.tsv"
    state.write_text(state.read_text().replace("state\tsucceeded", "state\trunning"))
    next(dest.glob(".tipseek/uce/*/2_Second.tsv")).unlink()
    run(*args, "--resume", env=env)
    assert fasta.stat().st_mtime_ns == timestamp
    table.write_text(table.read_text() + row.replace("sample\t", "third\t"))
    run(*args, "--resume", env=env)
    assert json.loads((dest / "run_summary.json").read_text())["reused"] == 2
    assert (dest / "3_Third/results/test.fasta").read_bytes() == original
    assert len((dest / "sample_summary.tsv").read_text().splitlines()) == 4
    assert fasta.stat().st_mtime_ns == timestamp
    full = args.copy()
    full[full.index(dest)] = root / "uninterrupted"
    run(*full, env=env)
    for path in ("sample_summary.tsv", "uce_flanks.tsv", "2_Second/uce_rescue_rounds.csv",
                 "1_Sample/results/test.fasta", "3_Third/uce_assembly_summary.csv"):
        assert (dest / path).read_bytes() == (root / "uninterrupted" / path).read_bytes()
    table.write_text(row)
    run(*args, "--resume", fail=True, env=env)
    for budget in ("0G", "123", "2.5G", "1T"):
        run(*base_args, "--memory", budget, fail=True)


def fixture(root):
    rng = random.Random(13)
    seq = "".join(rng.choices("ACGT", k=680))
    refs = root / "references"
    refs.mkdir()
    (refs / "test.fa").write_text(">test\n" + seq[175:505] + "\n")
    r1, r2 = root / "r1.fq", root / "r2.fq"
    with r1.open("w") as first, r2.open("w") as second:
        for i in range(240):
            start = rng.randrange(385)
            left = seq[start:start+125]
            right = seq[start+165:start+290][::-1].translate(str.maketrans("ACGT", "TGCA"))
            for j, (file, read) in enumerate([(first, left), (second, right)], 1):
                file.write(f"@test{i}/{j}\n{read}\n+\n{'I' * len(read)}\n")
    return refs, r1, r2


def check_inputs(root):
    refs, r1, r2 = fixture(root)
    link = root / "link"
    link.symlink_to(r1)
    hard = root / "hard"
    os.link(r1, hard)
    table = root / "sample table.tsv"
    dest = root / "results"
    args = ["filter", "assemble", "-f", table, "-r", refs, "-o", dest,
            "-p", "2", "--assembly-mode", "uce"]
    for fields in [[r1], [r1, r1], [r1, link], [r1, hard]]:
        table.write_text("sample\t" + "\t".join(map(str, fields)) + "\n")
        assert "distinct paired" in run(*args, fail=True)
        assert not dest.exists()
    table.write_text(f"sample\t{r1}\t{r2}\n")
    run(*args)
    fasta = dest / "1_Sample/results/test.fasta"
    original = fasta.read_bytes()
    stamp = fasta.stat().st_mtime_ns
    for name in ("workflow_manifest.tsv", "workflow_outputs.tsv"):
        assert "sha256" not in (dest / name).read_text()
    assert hashlib.sha256(original).hexdigest() == EXPECTED
    # The optional index report must cover both a fresh V7 build and reuse.
    cache = root / "index cache"
    for label, expected_stages in [
        ("cold", ["collect", "sort_dedup", "layout", "encode_with_buckets", "directory_write", "load"]),
        ("warm", ["reuse_check_load"]),
    ]:
        out = root / ("gene " + label)
        run("gene", "-f", table, "-r", refs, "-o", out, "-p", "2", "-kf", "21",
            "--reuse-reference-cache", "--reference-cache-dir", cache, "--workflow-profile")
        rows = (out / "performance/mainfilter.tsv").read_text().splitlines()[1:]
        parsed = [row.split("\t") for row in rows]
        assert [row[1] for row in parsed] == expected_stages, parsed
        assert all(row[0] == "1_Sample" and float(row[2]) >= 0
                   and (row[3] == "NA" or int(row[3]) > 0) for row in parsed)
    shortcut = root / "uce shortcut"
    run("uce", "-f", table, "-r", refs, "-o", shortcut, "-p", "2")
    for relative in ["1_Sample/results/test.fasta", "sample_summary.tsv",
                     "1_Sample/uce_assembly_summary.csv"]:
        assert (shortcut / relative).read_bytes() == (dest / relative).read_bytes(), relative
    run(*args, "--resume")
    directory = os.open(dest, os.O_RDONLY)
    try:
        fcntl.flock(directory, fcntl.LOCK_EX)
        assert "cannot lock" in run(*args, "--resume", fail=True)
    finally:
        os.close(directory)
    intermediate = dest / "1_Sample/filtered"
    intermediate.mkdir(exist_ok=True)
    temporary = intermediate / "discard.tmp"
    temporary.write_text("intermediate")
    run(*args, "--resume")
    temporary.unlink()
    (dest / "notes.txt").write_text("notes")
    (dest / "1_Sample/notes.txt").write_text("notes")
    manifest = (dest / "workflow_manifest.tsv").read_bytes()
    run(*args, "--resume")
    run("stats", *args[2:], "--stats-no-heatmap")
    assert (dest / "workflow_manifest.tsv").read_bytes() == manifest
    assert (dest / ".tipseek/workflows/stats/workflow_status.tsv").is_file()
    run(*args, "--resume")
    for content in [b"", b"X" + original[1:], None]:
        if content is None:
            fasta.unlink()
        else:
            fasta.write_bytes(content)
            os.utime(fasta, ns=(stamp, stamp + 2_000_000_000))
        assert "test.fasta" in run(*args, "--resume", fail=True)
    fasta.write_bytes(original)
    os.utime(fasta, ns=(stamp, stamp))
    run(*args, "--resume")
    run(*args, "--resume", "-s", "1", fail=True)
    for threads in ("1", "4"):
        alternate = args.copy()
        other = root / ("threads_" + threads)
        alternate[alternate.index(dest)] = other
        alternate[alternate.index("2")] = threads
        run(*alternate)
        assert (other / "1_Sample/results/test.fasta").read_bytes() == original
        for report in ["uce_rescue_rounds.csv", "uce_assembly_summary.csv"]:
            assert (other / "1_Sample" / report).read_bytes() == (dest / "1_Sample" / report).read_bytes()
    assert f"tool_version\t{run('--version').split()[1]}" in (dest / "workflow_manifest.tsv").read_text()
    for command in ("mito","population","profiling","te","rad","rad-probe","rad-validate"):
        assert "unsupported" in run(command,"--resume","-o",root / "unused",fail=True)
    extra = fasta.with_name("unknown.fasta")
    extra.write_bytes(original)
    assert "unregistered" in run(*args, "--resume", fail=True)
    extra.unlink()
    check_restart(root, args, original)
    # No accepted targets is a valid completed extraction.
    zero = root / "zero"
    for reads in (r1, r2):
        lines = reads.read_text().splitlines()
        lines[1::4] = ["A" * 125] * 240
        reads.write_text("\n".join(lines) + "\n")
    assert "identities changed" in run(*args, "--resume", fail=True)
    empty = args.copy()
    empty[empty.index(dest)] = zero
    run(*empty)
    run(*empty, "--resume")
    assert "1_Sample\t1\t0\t0.0000\tNA" in (zero / "sample_summary.tsv").read_text()
    state = zero / "workflow_status.tsv"
    for flag in ["running", "failed", "interrupted"]:
        state.write_text(f"state\t{flag}\n")
        run(*empty, "--resume", fail=True)


def check_sco(root):
    # A deterministic annotation cache exercises the installed entry point without
    # requiring either external aligner or the private HX50 input files.
    import shutil
    work = root / "exon run"
    refs = root / "panel"
    bin_dir = root / "stub"
    dna = "ATGGCTGAATTTGGTTGGAAACCTGTTACTTATTTACAAGATTCTAATTGTATTCGTCAT"
    candidates = work / "gene/samples/S1/candidates"
    pool = work / "S1/filtered_pe"
    for directory in (refs, candidates, pool, bin_dir):
        directory.mkdir(parents=True)
    aligner = bin_dir / "exonerate-rs"
    aligner.write_text('#!/bin/sh\nif [ "$1" = --version ]; then echo test; fi\nexit 0\n')
    aligner.chmod(0o755)
    (refs / "f.fasta").write_text(f">ref\n{dna}\n")
    (candidates / "f.fasta").write_text(f">candidate\n{dna}\n")
    component = CLI.parent / "bin/gene_workflow"
    subprocess.run([component, "annotate", "--backend", "exonerate-rs",
                    "--input", work / "gene", "--nucleotide-reference", refs,
                    "--out", work / "exon"], check=True, env={**os.environ, "PATH":str(bin_dir)})
    for mate in (1, 2):
        path = root / f"R{mate}.fq"
        path.write_text(f"@pair/{mate}\n{dna}\n+\n{'I' * len(dna)}\n")
        shutil.copyfile(path, pool / f"f_{mate}.fq")
    table = root / "libraries.tsv"
    table.write_text("sample\tread1\tread2\nS1\tR1.fq\tR2.fq\n")
    base = ["sco", "--run", work, "-p", "2"]
    assert "standard|sensitive" in run("sco", "--help")
    assert "--library" in run(*base, "-o", root / "bad", "--mode", "sensitive",
                              "--panel", refs, fail=True)
    assert not (root / "bad").exists()
    for mode, alias in [("standard", "p3"), ("sensitive", "p3d")]:
        out = root / mode
        legacy = root / alias
        flags = []
        extra = []
        if mode == "sensitive":
            flags = ["--mode", mode, "--panel", refs, "--library", table]
            extra = ["--rescue-panel", refs, "--sco-library", table]
        run(*base, "-o", out, *flags)
        assert "new output directory" in run(*base, "-o", out, *flags, fail=True)
        subprocess.run([component, "recover-sco", "--annotation", work / "exon",
                        "--input", work / "gene", "--out", legacy,
                        "--rescue-reads-root", work, "--sco-mode", alias, *extra], check=True)
        def files(folder):
            return {p.relative_to(folder):p.read_bytes() for p in folder.rglob("*") if p.is_file()}
        assert files(out) == files(legacy)
        profiled = root / (mode + " profiled")
        run(*base, "-o", profiled, *flags, "--workflow-profile")
        check_profile(profiled)
        report = root / f"{mode} report.html"
        run("report", "-i", profiled, "-o", report)
        html = report.read_text()
        for kind in ("sco", "time", "memory"):
            assert f'data-kind="{kind}"' in html
        assert f'data-mode="{mode.title()}"' in html
        assert "<script src=" not in html and "@DATA@" not in html
        run("report", "-i", profiled, "-o", report, fail=True)
        assert report.read_text() == html
        assert "SCO_PROFILE\twall.total" in (profiled / "performance/stages.tsv").read_text()
        assert {p: b for p, b in files(profiled).items() if p.parts[0] != "performance"} == files(out)
        if mode == "sensitive":
            shorthand = root / "sensitive shortcut"
            run(*base, "-o", shorthand, "--sensitive", "--panel", refs, "--library", table)
            assert files(shorthand) == files(out)
        assert (out / "manifest/sco_mode.tsv").read_text().splitlines()[1].split("\t")[0] == mode
        assert (out / "manifest/library_scan.tsv").exists() == (mode == "sensitive")
        assert (out / "sco/f.fasta").is_file()


def main():
    cli = ROOT / "cli"
    metadata = json.loads((cli / "SBOM.spdx.json").read_text())
    version = metadata["packages"][0]["versionInfo"]
    assert run("--version").strip() == f"TipSeek {version}"
    assert "Target:" in run("--version", "--verbose")
    for entry in metadata["files"]:
        digest = hashlib.sha256((cli / entry["fileName"]).read_bytes()).hexdigest()
        assert digest == entry["checksums"][0]["checksumValue"]
    assert run("--help") == run("help") == run()
    assert "--gene-max-intron" not in run("--help")
    for command in ["filter", "refilter", "assemble", "gene", "exon", "uce", "mito",
                    "profile", "profiling", "its2", "population", "sco", "te", "rad",
                    "rad-probe", "rad-validate", "gene-resolve", "gene-tree", "stats",
                    "consensus", "trim", "combine", "tree", "report", "export-fastq", "export-annotation"]:
        brief = run(command, "--help")
        assert command in brief and brief == run("help", command)
        assert command in run(command, "--help-all")
    assert "--gene-max-intron" not in run("exon", "--help")
    advanced = run("exon", "--help-all")
    assert "--gene-max-intron" in advanced and "--uce-rescue-rounds" not in advanced
    assert "--uce-rescue-rounds" in run("uce", "--help-all")
    assert "--copy-mode" in run("its2", fail=True)
    assert "duplicate" in run("sco", "--mode", "standard", "--sensitive", fail=True)
    with tempfile.TemporaryDirectory() as directory:
        check_inputs(Path(directory))
        check_sco(Path(directory) / 'sco')
    print(f"TipSeek {version} distribution checks passed")


if __name__ == "__main__":
    main()
