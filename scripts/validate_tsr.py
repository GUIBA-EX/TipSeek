#!/usr/bin/env python3
"""Compare paired TSR and GM2 through a local release build of TipSeek."""

import os
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def run(*args, error=None):
    result = subprocess.run(args, text=True, capture_output=True)
    if error is None and result.returncode:
        raise RuntimeError(result.stdout + result.stderr)
    if error is not None and (not result.returncode or error not in result.stderr):
        raise AssertionError(f"expected {error!r}, received {result.stderr!r}")


def files(folder):
    return {p.name: p.read_bytes() for p in folder.iterdir() if p.is_file()}


def check_downsampling(bins, root):
    """Force the size limit through adaptive k and then interval sampling."""
    refs = root / "size-refs"
    refs.mkdir()
    read = "".join(random.Random(7).choices("ACGT", k=150))
    (refs / "size.fa").write_text(f">size\n{read}\n")
    rc = read.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    inputs = [root / "size_1.fq", root / "size_2.fq"]
    for path, sequence in zip(inputs, (read, rc)):
        path.write_text((f"@pair\n{sequence}\n+\n{'J'*150}\n") * 7000)
    sample = root / "size"
    run(bins / "MainFilterNew", "-r", refs, "-q1", inputs[0], "-q2", inputs[1],
        "-kf", "21", "-s", "4", "-o", sample, "-m", "5", "-subdir", "filtered_pe",
        "--read-storage", "tsr")
    for strategy in ([], ["--keep-linked-mates"]):
        test = sample / ("linked" if strategy else "unlinked")
        pe = sample / "filtered_pe"
        cmd = [bins / "main_refilter_new", "-r", refs, "-qd", pe, "-kf", "21",
               "--max-depth", "100000", "--max-size", "1", *strategy]
        run(*cmd, "-o", test / "text")
        run(*cmd, "-o", test / "compact", "--write-keep")
        run(bins / "main_refilter_new", "-qd", pe, "-o", test / "dump",
            "--export-keep", test / "compact/reads.keep")
        assert files(test / "dump") == files(test / "text")
        fastq = (test / "dump/size.fq").read_bytes()
        assert len(fastq.splitlines()) == 7000 * 4
        assert fastq.startswith(b"@read_2/1\n" if strategy else b"@read_1/2\n")


def check(bins, root):
    # Cargo and installed distributions use different component names.
    cli = bins / "tipseek"
    if not cli.is_file():
        cli = bins / "tipseek-rust"
    components = root / "bin"
    components.mkdir()
    for name in ["MainFilterNew", "main_refilter_new", "gene_workflow",
                 "main_assembler-original-rust"]:
        source = bins / name
        if name == "main_assembler-original-rust" and not source.exists():
            source = bins / "main_assembler_original"
        shutil.copy2(source, components / name)
    os.environ["GM2_COMPONENT_DIR"] = str(components)
    refs = root / "refs"
    refs.mkdir()
    read = "".join(random.Random(88).choices("ACGT", k=92))
    for i in range(12):
        (refs / f"family{i}.fa").write_text(f">f{i}\n{read}\n")
    (refs / "empty.fa").write_text(">empty\n" + "C" * 100 + "\n")

    # Unequal lengths, ambiguity, repeated pairs, quality variation and multiple blocks.
    r1, r2 = root / "one.fq", root / "two.fq"
    r1.write_text("".join(
        f"@{i}/1\n{read}\n+abc\n{chr(40 + i % 30) * 92}\n" for i in range(271)
    ))
    r2.write_text("".join(
        f"@{i}/2\naCGTnRyNNNN{read[:30]}\n+xyz\n{'I' * 41}\n" for i in range(271)
    ))
    samples = root / "samples.tsv"
    samples.write_text(f"one\t{r1}\t{r2}\ntwo\t{r1}\t{r2}\n")
    for mode in ("gm2", "tsr"):
        run(cli, "-r", refs, "-f", samples,
            "-kf", "21", "-p", "2", "-o", root / mode, "--read-storage", mode)
    for sample in ("1_One", "2_Two"):
        gm2, tsr = (root / mode / sample for mode in ("gm2", "tsr"))
        assert (tsr / "filtered_pe/reads.tsr").is_file()
        assert len(files(gm2 / "filtered_pe")) == 24
        assert set(files(tsr / "filtered")) == {"reads.keep"}
        run(cli, "export-fastq", "--sample", tsr, "-o", tsr / "dump")
        assert len(files(tsr / "dump")) == 12
        assert files(tsr / "dump") == files(gm2 / "filtered")
        for folder in ("results", "contigs_all"):
            assert files(tsr / folder) == files(gm2 / folder)
        assert (tsr / "result_dict.txt").read_bytes() == (gm2 / "result_dict.txt").read_bytes()
        counts = "ref_reads_count_dict.txt"
        assert (tsr / counts).read_bytes() == (gm2 / counts).read_bytes()

    copy = [bins / "main_refilter_new", "-r", refs, "-p", "3", "--copy-only"]
    run(*copy, "--use-gm2-format", "-qd", gm2 / "filtered_pe", "-o", root / "gold")
    expected = files(root / "gold")
    assert len(expected) == 12
    for codec in ("raw", "lz4", "zstd"):
        out = root / codec
        run(bins / "MainFilterNew", "-r", refs, "-q1", r1, "-q2", r2, "-kf", "21",
            "-s", "4", "-o", out, "-m", "5", "-subdir", "filtered_pe",
            "--read-storage", "tsr", "--tsr-share-min", "0", "--tsr-quality", codec)
        run(*copy, "-qd", out / "filtered_pe", "-o", out / "dump")
        assert files(out / "dump") == expected

    # Force adaptive k and compare linked and independent mate selection.
    # Plain FASTQ input must retain the same behaviour as GM2.
    loose = root / "fastq"
    run(bins / "MainFilterNew", "-r", refs, "-q1", r1, "-q2", r2, "-kf", "21",
        "-s", "4", "-o", loose, "-m", "4", "-subdir", "filtered_pe")
    for policy in ([], ["--keep-linked-mates"]):
        work = root / ("paired" if policy else "individual")
        work.mkdir()
        opts = [bins / "main_refilter_new", "-r", refs, "-p", "3", "-kf", "21",
                "--min-depth", "0", "--max-depth", "2", *policy]
        for mode, folder in [("gm2", gm2), ("tsr", tsr), ("fastq", loose)]:
            flags = {"gm2": ["--use-gm2-format"], "tsr": ["--write-keep"], "fastq": []}
            run(*opts, "-qd", folder / "filtered_pe", "-o", work / mode,
                "--log-file", work / (mode + ".log"), *flags[mode])
        assert "K-mer size for " in (work / "tsr.log").read_text()
        run(bins / "main_refilter_new", "-qd", tsr / "filtered_pe", "--export-keep",
            work / "tsr/reads.keep", "-o", work / "export")
        assert files(work / "export") == files(work / "gm2")
        # Plain FASTQ keeps its original titles and case. Build its expected
        # bytes independently, including exactly the same selected mates.
        expected_text = bytearray()
        for i in range(271):
            expected_text.extend(f"@{i}/1\n{read}\n+\n{chr(40+i%30)*92}\n".encode())
            if policy:
                expected_text.extend(f"@{i}/2\naCGTnRyNNNN{read[:30]}\n+\n{'I'*41}\n".encode())
        assert files(work / "fastq") == {f"family{i}.fq": expected_text for i in range(12)}
        assert all(len(f.splitlines()) == 271 * (8 if policy else 4)
                   for f in files(work / "export").values())

    # A mismatched bitmap must never be silently substituted with local FASTQ.
    run(bins / "main_refilter_new", "-qd", root / "raw/filtered_pe", "--export-keep",
        tsr / "filtered/reads.keep", "-o", root / "bad-source", error="does not match")
    run(cli, "export-fastq", "--sample", tsr, "-o", tsr / "dump", error="empty")
    keep = tsr / "filtered/reads.keep"
    original = keep.read_bytes()
    keep.write_bytes(original[:-1] + bytes([original[-1] ^ 1]))
    run(components / "main_assembler-original-rust", "-r", refs, "-o", tsr,
        error="checksum")
    keep.write_bytes(original)
    pe = tsr / "filtered_pe"
    run(*copy, "-qd", pe, "-o", tsr / "copy")
    assert files(tsr / "copy") == expected
    bad = [*copy, "-qd", pe, "-o", tsr / "bad"]
    for name, error in [("reads.tsr.partial", "unfinished TSR"), ("foo_1.gm2", "mixed TSR")]:
        (pe / name).touch()
        run(*bad, error=error)
        (pe / name).unlink()
    (refs / "empty.fa").rename(refs / "other.fa")
    run(*bad, error="mismatch")
    (pe / "reads.tsr").write_bytes(b"wrong")
    run(*bad, error="reads.tsr")


if __name__ == "__main__":
    default = "target/release" if Path("target/release/tipseek").is_file() else "cli/bin"
    directory = Path(sys.argv[1] if len(sys.argv) > 1 else default)
    with tempfile.TemporaryDirectory() as tmp:
        check(directory.resolve(), Path(tmp))
        check_downsampling(directory.resolve(), Path(tmp))
    print("TSR and GM2 checks passed.")
