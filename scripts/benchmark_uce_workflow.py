"""Compare synthetic UCE wall times and output bytes with a previous release."""
import argparse
from pathlib import Path
import statistics
import subprocess
import tempfile
import time

from check_distribution import CLI, fixture


def benchmark(root, previous, repeats):
    refs, r1, r2 = fixture(root)
    for reads in (r1, r2):
        raw = reads.read_text()
        reads.write_text("".join(raw.replace("@test", f"@repeat{j}_test")
                                 for j in range(100)))
    table = root / "samples.tsv"
    table.write_text(f"sample\t{r1}\t{r2}\n")
    args = ["filter", "assemble", "-f", table, "-r", refs,
            "-p", "2", "--assembly-mode", "uce"]
    runs = {"previous": [], "current": [], "profile": []}
    expected = {}
    for iteration in range(repeats + 1):
        for mode in (reversed(runs) if iteration % 2 else runs):
            dest = root / f"{mode}-{iteration}"
            binary = previous if mode == "previous" else CLI
            command = [binary, *args, "-o", dest]
            if mode == "profile":
                command.append("--workflow-profile")
            start = time.monotonic()
            subprocess.run(command, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
                           check=True)
            elapsed = time.monotonic() - start
            if iteration:
                runs[mode].append(elapsed)
            for file in ("results/test.fasta", "uce_assembly_summary.csv", "uce_rescue_rounds.csv"):
                data = (dest / "1_Sample" / file).read_bytes()
                if expected.setdefault(file, data) != data:
                    raise ValueError(f"{mode} changed {file}")
    for mode, times in runs.items():
        print(f"{mode}: median {statistics.median(times):.4f} s over {repeats} runs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("previous", type=Path, help="path to a previous tipseek executable")
    parser.add_argument("--repeats", type=int, default=7)
    options = parser.parse_args()
    if options.repeats < 1:
        parser.error("repeats must be positive")
    with tempfile.TemporaryDirectory() as directory:
        benchmark(Path(directory), options.previous.resolve(), options.repeats)
