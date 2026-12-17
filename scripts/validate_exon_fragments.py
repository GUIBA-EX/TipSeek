"""Exercise the installed gene_workflow against a small, deterministic coding target."""
import argparse
import random
import subprocess
import tempfile
from pathlib import Path


def run(binary, backend, root):
    candidates = root / 'gene/samples/one/candidates'
    refs = root / 'refs'
    candidates.mkdir(parents=True)
    refs.mkdir()
    rng = random.Random(71)
    codons = 'GCT CGT AAT GAT TGT CAA GAA GGT CAT ATT TTA AAA ATG TTT CCT TCT ACT TGG TAT GTT'.split()
    left = 'ATG' + ''.join(rng.choices(codons, k=59))
    right = ''.join(rng.choices(codons, k=60))
    short = 'ATGGCTGAATTTGGTTGGAAACCTGTTACT'
    target = left + short + right
    cases = {
        'tiny': (short, 'N' * 180 + short + 'N' * 180),
        'split': (left + '\n>2\n' + short + '\n>3\n' + right, target),
        'missing': (left + '\n>2\n' + right, left + 'N' * 30 + right),
        'negative': (''.join(rng.choices(codons, k=100)), 'N' * 390),
        'repeat': (short, 'N' * 420),
        'long': (left + 'N' * 120000 + short + 'N' * 120001 + right, target),
    }
    for name, (observed, _) in cases.items():
        reference = left + short * 2 + right if name == 'repeat' else target
        (refs / f'{name}.fasta').write_text(f'>ref\n{reference}\n')
        (candidates / f'{name}.fasta').write_text(f'>1\n{observed}\n')
    out = root / 'out'
    subprocess.run([binary, 'annotate', '--input', root / 'gene',
                    '--nucleotide-reference', refs, '--out', out, '--backend', backend,
                    '--threads', '3'], check=True)
    for name, (_, expected) in cases.items():
        record = (out / 'sco' / f'{name}.fasta').read_text().splitlines()
        if ''.join(record[1:]) != expected:
            raise AssertionError(f'{backend}: unexpected SCO for {name}')
    print(f'{backend}: {len(cases)} expected SCO sequences verified')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, default=Path('cli/bin/gene_workflow'))
    parser.add_argument('--backend', choices=['miniprot', 'exonerate-rs'], required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as job:
        run(args.binary.resolve(), args.backend, Path(job))
