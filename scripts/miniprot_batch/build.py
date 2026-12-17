"""Build the optional TipSeek batch mapper from the pinned upstream source."""
import argparse
import hashlib
from pathlib import Path
import shutil
import subprocess
import tarfile
import tempfile
import urllib.request

URL = "https://codeload.github.com/lh3/miniprot/tar.gz/refs/tags/v0.18"
SHA256 = "e1b5c08571fa3a4aa225da8ec9c6e744cd116b4dc50d9e187114cffe336921ee"
HERE = Path(__file__).resolve().parent


def build(archive, output):
    if hashlib.sha256(archive.read_bytes()).hexdigest() != SHA256:
        raise ValueError("expected the miniprot v0.18 source archive")
    with tarfile.open(archive) as tar:
        tar.extractall(archive.parent, filter="data")
    src = archive.parent / "miniprot-0.18"
    mapper = src / "map.c"
    text = mapper.read_text()
    # The stock indexer stays in the archive but is never used by batch.c.
    # Replace only the mapper's six reads of the dense prefix table.
    for key in ("a[i]>>32", "sd.a[i]>>32"):
        for expr in (key, f"({key}) + 1"):
            text = text.replace(f"mi->ki[{expr}]", f"ts_rank(mi, {expr})")
    if "->ki" in text or text.count("ts_rank(") != 6:
        raise ValueError("unexpected miniprot mapper layout")
    mapper.write_text(text.replace('#include "mppriv.h"', '#include "mppriv.h"\n'
                                  'extern int64_t ts_rank(const mp_idx_t *, uint32_t);'))
    shutil.copyfile(HERE / "batch.c", src / "batch.c")
    with (src / "Makefile").open("a") as make:
        make.write("\ntipseek-miniprot-batch: batch.o libminiprot.a\n"
                   "\t$(CC) $(CFLAGS) batch.o -o $@ -L. -lminiprot $(LIBS)\n")
    subprocess.run(["make", "-j2", "tipseek-miniprot-batch"], cwd=src, check=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy(src / "tipseek-miniprot-batch", output)
    shutil.copy(HERE / "LICENSE.miniprot", output.parent)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="local v0.18.tar.gz for offline builds")
    parser.add_argument("--output", type=Path, default=Path("target/release/tipseek-miniprot-batch"))
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "source.tar.gz"
        if args.archive:
            shutil.copyfile(args.archive, path)
        else:
            urllib.request.urlretrieve(URL, path)
        build(path, args.output)
