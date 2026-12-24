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


def prepare_batch(text):
    """Keep the upstream scoring, selection and output code verbatim."""
    # Give the initial mapping pass an optional previously sorted sketch.
    begin = text.index("mp_reg1_t *mp_map(")
    end = text.index("\n{", begin)
    signature = text[begin:end]
    cached = signature.replace("*mp_map(", "*ts_map(")[:-1] + ", const mp64_v *prepared)"
    text = text[:begin] + cached + text[end:]
    start = text.index("\tmp_sketch_prot(km, seq, qlen,")
    stop = text.index("\n\n", start)
    text = (text[:start] + "\tif (prepared) sd = *prepared; else {\n" +
            text[start:stop] + "\n\t}" + text[stop:])
    if text[start:].count("kfree(km, sd.a);") != 1:
        raise ValueError("unexpected seed ownership")
    text = text[:start] + text[start:].replace("kfree(km, sd.a);", "if (!prepared) kfree(km, sd.a);")
    stop = text.index("\n}", start) + 2
    text = (text[:stop] + "\n" + signature +
            "\n{ return ts_map(mi, qlen, seq, n_reg, b, opt, qname, NULL); }\n" + text[stop:])

    # Use the same output loop body for the single-threaded batch driver.
    # The caller retains the query and owns the reusable formatting buffer.
    start = text.index("\t\t\tint32_t best_sc = -1, j, n_out;")
    stop = text.index("\t\t\tfree(s->seq[i].seq)", start)
    emit = text[start:stop]
    return text + """
void ts_emit(const mp_idx_t *mi, const mp_mapopt_t *opt, mp_bseq1_t *query,
             mp_reg1_t *reg, int32_t count, kstring_t *str, int64_t *id)
{
    pipeline_t state = {.mi = mi, .opt = opt, .str = *str, .id = *id}, *p = &state;
    step_t step = {.seq = query, .reg = &reg, .n_reg = &count}, *s = &step;
    int i = 0;
""" + emit + """
    *str = p->str;
    *id = p->id;
}
"""


def build(archive, output, *, v4=False, lto=False, native=False, training=None):
    if hashlib.sha256(archive.read_bytes()).hexdigest() != SHA256:
        raise ValueError("expected the miniprot v0.18 source archive")
    with tarfile.open(archive) as tar:
        tar.extractall(archive.parent, filter="data")
    src = archive.parent / "miniprot-0.18"
    mapper = src / "map.c"
    text = mapper.read_text()
    # V3 supplies the stock dense prefix interface over the ordered subset
    # of keys present in the protein panel. Do not alter the occurrence loops.
    text = prepare_batch(text)
    if not v4:
        if __package__:
            from .mapping import prepare_v5
        else:
            from mapping import prepare_v5
        text = prepare_v5(text)
        shutil.copyfile(HERE / "refine.h", src / "refine.h")
    nt = src / "ntseq.c"
    nt_text = nt.read_text()
    if 'fp = gzopen(fn, "r");' not in nt_text:
        raise ValueError("unexpected miniprot FASTA reader")
    nt.write_text(nt_text.replace('fp = gzopen(fn, "r");',
                  'fp = !strcmp(fn, "-") ? gzdopen(0, "r") : gzopen(fn, "r");', 1))
    mapper.write_text(text)
    shutil.copyfile(HERE / "batch.c", src / "batch.c")
    with (src / "Makefile").open("a") as make:
        make.write("\ntipseek-miniprot-batch: batch.o libminiprot.a\n"
                   "\t$(CC) $(CFLAGS) batch.o -o $@ -L. -lminiprot $(LIBS)\n")
        if not v4:
            make.write("CPPFLAGS += -DTS_V5\n")
        if lto:
            make.write("CFLAGS += -flto\n")
        if native:
            make.write("CFLAGS += -march=native\n")
        make.write("CFLAGS += $(TS_PROFILE)\n")

    def compile_helper(profile=""):
        subprocess.run(["make", "clean"], cwd=src, check=True)
        subprocess.run(["make", "-j2", "TS_PROFILE=" + profile, "tipseek-miniprot-batch"],
                       cwd=src, check=True)

    if training is not None:
        samples = sorted(training.glob("*.fa"))
        if not samples or any(not f.with_suffix(".faa").is_file() for f in samples):
            raise ValueError("PGO needs matching target .fa and protein .faa pairs")
        compile_helper("-fprofile-generate=profiles")
        for f in samples:
            with f.open("rb") as targets:
                subprocess.run([src / "tipseek-miniprot-batch", "50000", "-",
                                f.with_suffix(".faa").resolve()], cwd=src, stdin=targets,
                               stdout=subprocess.DEVNULL, check=True)
        compile_helper("-fprofile-use=profiles -fprofile-correction")
    else:
        compile_helper()
    output.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy(src / "tipseek-miniprot-batch", output)
    shutil.copy(HERE / "LICENSE.miniprot", output.parent)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="local v0.18.tar.gz for offline builds")
    parser.add_argument("--output", type=Path, default=Path("target/release/tipseek-miniprot-batch"))
    parser.add_argument("--v4", action="store_true", help="build the original V4 driver")
    parser.add_argument("--lto", action="store_true", help="enable link-time optimization")
    parser.add_argument("--native", action="store_true", help="local CPU only, not for distribution")
    parser.add_argument("--pgo-training-dir", type=Path, help="GCC PGO training .fa/.faa pairs")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "source.tar.gz"
        if args.archive:
            shutil.copyfile(args.archive, path)
        else:
            urllib.request.urlretrieve(URL, path)
        build(path, args.output, v4=args.v4, lto=args.lto, native=args.native,
              training=args.pgo_training_dir)
