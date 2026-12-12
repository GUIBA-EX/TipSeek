"""Check installed TipSeek binaries on a deterministic, synthetic UCE fixture."""
import fcntl
import hashlib
import os
import json
from pathlib import Path
import random
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
CLI = ROOT / "cli" / "tipseek"
# Byte-level baseline from v1.6.10, including contig length and support metadata.
EXPECTED = "4a94e113a6f46c22c04fe6b4d25bc55440395ff011d149c2f5d6cd5fbb8a7d3d"


def run(*args, fail=False):
    proc = subprocess.run([CLI, *args], capture_output=True, text=True)
    if proc.returncode != int(fail):
        raise AssertionError((args, proc.returncode, proc.stderr))
    return proc.stderr if fail else proc.stdout


def check_inputs(root):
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
    assert hashlib.sha256(original).hexdigest() == EXPECTED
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
    for content in [b"", b"X" + original[1:], None]:
        if content is None:
            fasta.unlink()
        else:
            fasta.write_bytes(content)
        assert "test.fasta" in run(*args, "--resume", fail=True)
    fasta.write_bytes(original)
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
    state = dest / "workflow_status.tsv"
    for flag in ["running", "failed", "interrupted"]:
        state.write_text(f"state\t{flag}\n")
        run(*args, "--resume", fail=True)


def main():
    cli = ROOT / "cli"
    metadata = json.loads((cli / "SBOM.spdx.json").read_text())
    version = metadata["packages"][0]["versionInfo"]
    assert run("--version").strip() == f"TipSeek {version}"
    assert "Target:" in run("--version", "--verbose")
    for entry in metadata["files"]:
        digest = hashlib.sha256((cli / entry["fileName"]).read_bytes()).hexdigest()
        assert digest == entry["checksums"][0]["checksumValue"]
    for command in ["filter", "assemble", "mito", "profiling", "population"]:
        assert command in run(command, "--help")
    with tempfile.TemporaryDirectory() as directory:
        check_inputs(Path(directory))
    print(f"TipSeek {version} distribution checks passed")


if __name__ == "__main__":
    main()
