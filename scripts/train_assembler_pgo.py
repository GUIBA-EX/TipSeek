#!/usr/bin/env python3
"""Train the instrumented Gene/Exon assembler on an existing filtered sample."""

import argparse
import os
from pathlib import Path
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path, help="reference FASTA directory")
    parser.add_argument("sample", type=Path, help="sample directory after refilter")
    parser.add_argument("--mode", choices=("gene", "exon"), default="exon")
    parser.add_argument("--k-min", type=int, default=21)
    parser.add_argument("--k-max", type=int, default=51)
    args = parser.parse_args()
    if not 1 <= args.k_min <= args.k_max <= 63:
        parser.error("expected 1 <= k-min <= k-max <= 63")
    if "TIPSEEK_PGO_BIN" not in os.environ:
        parser.error("use scripts/build_pgo.sh main_assembler_original -- python3 " + __file__)
    binary = Path(os.environ["TIPSEEK_PGO_BIN"]) / "main_assembler_original"
    filtered = args.sample / "filtered"
    if not filtered.is_dir():
        parser.error(f"missing input directory {filtered}")

    # The assembler skips existing results. Never train in the user's sample.
    with tempfile.TemporaryDirectory(prefix="tipseek-assembler-pgo-") as tmp:
        output = Path(tmp)
        (output / "filtered").symlink_to(filtered.resolve(), target_is_directory=True)
        if (filtered / "reads.keep").exists():
            store = args.sample / "filtered_pe"
            if not (store / "reads.tsr").is_file():
                parser.error(f"missing TSR input in {store}")
            (output / "filtered_pe").symlink_to(store.resolve(), target_is_directory=True)
        cmd = [
            binary, "-r", args.panel, "-o", output, "-p", "1", "-ka", "0",
            "-k_min", str(args.k_min), "-k_max", str(args.k_max),
            "-limit_count", "2", "-iteration", "4096", "-sb", "10000", "-cov_min", "0",
        ]
        if args.mode == "exon":
            cmd.append("--exhaust-seeds")
        subprocess.run(cmd, check=True)
        if not any((output / "contigs_all").glob("*.fasta")):
            parser.error("training produced no contigs. Check the sample and panel.")


if __name__ == "__main__":
    main()
