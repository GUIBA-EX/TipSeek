"""Compare the optional driver with independent stock miniprot calls."""
import argparse
from pathlib import Path
import random
import subprocess
import tempfile


def check(stock, batch, root):
    if subprocess.check_output([stock, "--version"]).strip() != b"0.18-r281":
        raise RuntimeError("this check requires miniprot 0.18-r281")
    rng = random.Random(7006)
    codons = dict(zip("ACDEFGHIKLMNPQRSTVWY",
                      "GCT TGT GAT GAA TTT GGT CAT ATT AAA CTT ATG AAT CCT CAA CGT TCT ACT GTT TGG TAT".split()))
    peptide = "".join(rng.choices(list(codons), k=160))
    dna = "".join(codons[x] for x in peptide)
    queries = root / "proteins.faa"
    queries.write_text(f">full\n{peptide}\n>partial\n{peptide[12:98]}\n>duplicate\n{peptide}\n>empty_sketch\nXXX\n")
    candidates = [
        "N" * 51, dna, dna.translate(str.maketrans("ACGT", "TGCA"))[::-1],
        dna[:90], dna[:210] + "GT" + "N" * 800 + "AG" + dna[210:],
        dna[:65] + dna[66:], dna + dna, "ACGT" * 32, dna[:19],
        dna * 8, "N" * 500, dna[:241], "N" + dna[1:],
        # Same coordinates, different sequence, then return to the original.
        dna, dna[:111] + "N" * 30 + dna[141:], dna,
    ]
    expected = bytearray()
    targets = root / "batch.fa"
    with targets.open("w") as out:
        for i, seq in enumerate(candidates):
            name = f"TSK{i:06d}"
            record = f">{name}\n{seq}\n"
            out.write(record)
            single = root / "single.fa"
            single.write_text(record)
            expected.extend(f"##tipseek-target {name}\n".encode())
            expected.extend(subprocess.run([
                stock, "--gff", "-j", "1", "-G", "50000", "-L", "10", "-n", "2",
                "--outc", "0", "--outs", "0.20", "-N", "32", "--outn", "32",
                "-t", "1", single, queries], capture_output=True, check=True).stdout)
    actual = subprocess.check_output([batch, "50000", targets, queries])
    if b"\tmRNA\t" not in expected or actual != expected:
        raise RuntimeError("independent and batch GFF3 output differ or no models were generated")
    streamed = subprocess.run([batch, "50000", "-", queries], input=targets.read_bytes(),
                              capture_output=True, check=True)
    if streamed.stderr or streamed.stdout != expected + b"##tipseek-batch-end\n":
        raise RuntimeError("streaming response differs from independent calls")
    # Reuse a panel for a larger batch, including empty hits after nonempty hits.
    records = targets.read_bytes()
    repeat = subprocess.run([batch, "50000", "-", queries], input=records * 12,
                            capture_output=True, check=True)
    if repeat.stderr or repeat.stdout != expected * 12 + b"##tipseek-batch-end\n":
        raise RuntimeError("state leaked across candidates")
    # Profiling must never leak metadata into the candidate blocks.
    version = subprocess.check_output([batch, "--version"]).split()[0]
    if version in (b"tipseek-batch-v4", b"tipseek-batch-v5"):
        result = subprocess.run([batch, "50000", "-", queries, "--profile"], input=records * 2,
                                capture_output=True, check=True)
        body, marker, trailer = result.stdout.partition(b"##tipseek-profile ")
        if result.stderr or body != expected * 2 or not marker:
            raise RuntimeError("profiling changed GFF3 output")
        line, end = trailer.split(b"\n", 1)
        fields = list(map(int, line.split(b" ")))
        v5 = version == b"tipseek-batch-v5"
        if end != b"##tipseek-batch-end\n" or len(fields) != (16 if v5 else 8):
            raise RuntimeError("invalid profile trailer")
        if v5 and (sum(fields[8:12]) > fields[3] or min(fields[12:]) <= 0
                   or sum(fields[12:14]) != sum(fields[14:16])):
            raise RuntimeError("invalid V5 phase times or refinement cache counts")
    # An entirely seedless panel must still emit the stock no-hit records.
    queries.write_text(">no_seeds\nXXXXXXXXXXXXXXXXXXXX\n")
    single.write_text(f">empty\n{dna}\n")
    empty = subprocess.run([stock, "--gff", "-t", "1", single, queries],
                           capture_output=True, check=True)
    observed = subprocess.check_output([batch, "50000", single, queries])
    if observed != b"##tipseek-target empty\n" + empty.stdout:
        raise RuntimeError("empty panel sketch differs from independent call")
    print(f"{len(candidates)} independent GFF3 outputs match file and stream modes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--miniprot", default="miniprot")
    parser.add_argument("--batch", default="target/release/tipseek-miniprot-batch")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        check(args.miniprot, args.batch, Path(tmp))
