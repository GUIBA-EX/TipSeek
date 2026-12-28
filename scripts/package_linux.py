#!/usr/bin/env python3
"""Build and verify the Linux x86_64 distribution in a clean staging directory."""
import argparse
import hashlib
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
import tempfile
import tomllib
import urllib.request

from miniprot_batch.build import SHA256, URL

ROOT = Path(__file__).resolve().parents[1]
FILES = [
    'CHANGELOG.md', 'CITATION.cff', 'LICENSE', 'NOTICE', 'README.md', 'README_EN.md',
    'README_ZH.md', 'docs', 'manual', 'examples', 'rust-toolchain.toml',
    'scripts/check_docs.py', 'scripts/check_distribution.py', 'scripts/miniprot_batch',
    'scripts/validate_exon_fragments.py', 'scripts/validate_tsr.py',
]


def output(*args):
    return subprocess.check_output(args, cwd=ROOT, text=True).strip()


def run(*args, cwd=ROOT, env=None):
    subprocess.run(args, cwd=cwd, env=env, check=True)


def helpers(tmp, optional, archive):
    source = tmp / 'source.tar.gz'
    if archive:
        shutil.copyfile(archive, source)
    else:
        urllib.request.urlretrieve(URL, source)
    if hashlib.sha256(source.read_bytes()).hexdigest() != SHA256:
        raise ValueError('Expected the pinned miniprot 0.18 archive')
    with tarfile.open(source) as tar:
        tar.extractall(tmp, filter='data')
    stock = tmp / 'miniprot-0.18/miniprot'
    run('make', '-j2', 'miniprot', cwd=stock.parent)
    for suffix, flags in [('', []), ('-v4', ['--v4'])]:
        run(sys.executable, 'scripts/miniprot_batch/build.py', '--archive', source,
            '--output', optional / ('tipseek-miniprot-batch' + suffix), *flags)
    return stock


def verify(pkg, stock, version):
    exe = pkg / 'cli/tipseek'
    if output(exe, '--version') != 'TipSeek ' + version:
        raise ValueError('Archive version mismatch')
    for binary in [*(pkg / 'cli/bin').iterdir(), *pkg.glob('optional/tipseek-*'),
                   pkg / 'optional/libisal.so.2']:
        if 'not found' in output('ldd', binary):
            raise RuntimeError(f'Missing dependency for {binary}')
    run('sha256sum', '-c', 'SHA256SUMS', cwd=pkg / 'cli')
    for script in [('check_docs.py', '--cli'), ('check_distribution.py',), ('validate_tsr.py',)]:
        run(sys.executable, 'scripts/' + script[0], *script[1:], cwd=pkg)
    for suffix, generation in [('', 'v5'), ('-v4', 'v4')]:
        binary = pkg / 'optional' / ('tipseek-miniprot-batch' + suffix)
        if output(binary, '--version') != f'tipseek-batch-{generation} 0.18-r281':
            raise ValueError(f'Unexpected helper version for {binary}')
        run(sys.executable, 'scripts/miniprot_batch/check.py', '--miniprot', stock,
            '--batch', binary, cwd=pkg)

    # Run the shipped scripts from outside the package. Confirm which path
    # actually handled the alignment, even when multiple backends agree.
    work = pkg.parent
    for example in ('01_UCE', '02_Gene'):
        run('bash', pkg / 'examples' / example / 'run.sh', work / example, cwd=work)
    v5 = pkg / 'optional/tipseek-miniprot-batch'
    v4 = v5.with_name('tipseek-miniprot-batch-v4')
    for name, selection, expected in [('auto', None, v5), ('v4', v4, v4), ('off', 'off', stock)]:
        env = dict(os.environ, MINIPROT=str(stock))
        env.pop('TIPSEEK_MINIPROT_BATCH', None)
        if selection:
            env['TIPSEEK_MINIPROT_BATCH'] = str(selection)
        dest = work / name
        run('bash', pkg / 'examples/03_Exon_SCO/run.sh', dest, cwd=work, env=env)
        commands = (dest / 'exon/exon/manifest/command_provenance.tsv').read_text()
        if str(expected) + ' ' not in commands:
            raise RuntimeError(f'Unexpected alignment path for {name}: {commands}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, help='offline miniprot v0.18 source tarball')
    parser.add_argument('--isal-library', type=Path, default=Path('/usr/lib/x86_64-linux-gnu/libisal.so.2'))
    parser.add_argument('--isal-license', type=Path, default=Path('/usr/share/doc/libisal-dev/copyright'))
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'dist')
    parser.add_argument('--tag', help='require a clean checkout of this stable tag')
    args = parser.parse_args()
    if (platform.system(), platform.machine()) != ('Linux', 'x86_64') or not __debug__:
        parser.error('Use Linux x86_64 with Python assertions enabled')
    version = tomllib.loads((ROOT / 'Cargo.toml').read_text())['workspace']['package']['version']
    head = output('git', 'rev-parse', 'HEAD')
    paths = output('git', 'ls-files', '-z', '--', *FILES).rstrip('\0').split('\0')
    required = {'scripts/check_docs.py', 'examples/README.md', 'docs/en/index.md', 'docs/zh/index.md'}
    if not required.issubset(paths):
        parser.error('Stage new guide, example and release files in Git before packaging')
    if args.tag:
        if args.tag != 'v' + version or '-' in version:
            parser.error('The tag must match the stable version')
        if output('git', 'rev-parse', 'refs/tags/' + args.tag + '^{commit}') != head:
            parser.error('The tag must match the stable version and HEAD')
        if output('git', 'status', '--porcelain', '--untracked-files=normal'):
            parser.error('Build tagged releases from a clean checkout')
        citation = (ROOT / 'CITATION.cff').read_text().splitlines()
        if f'version: "{version}"' not in citation or not any(
                line.endswith('/tag/' + args.tag + '"') for line in citation):
            parser.error('Update CITATION.cff before tagging')
    name = f'TipSeek-v{version}-linux-x86_64'
    args.output_dir.mkdir(parents=True, exist_ok=True)
    dest = args.output_dir.resolve() / (name + '.tar.gz')
    if dest.exists():
        parser.error(f'Archive already exists: {dest}')
    for key in ('GM2_COMPONENT_DIR', 'TIPSEEK_MINIPROT_BATCH', 'TIPSEEK_LIBRARY_CACHE',
                'TIPSEEK_PROJECTION_CACHE', 'TIPSEEK_DISABLE_ISAL'):
        os.environ.pop(key, None)
    env = dict(os.environ, RUSTFLAGS='-C link-arg=-Wl,-rpath,$ORIGIN/../../optional')
    run('cargo', 'run', '--locked', '-p', 'xtask', '--', 'build', env=env)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmpdir:
        tmp = Path(tmpdir)
        pkg = tmp / name
        # Only package tracked documentation, scripts and example data.
        for rel in paths:
            (pkg / rel).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(ROOT / rel, pkg / rel)
        shutil.copytree(ROOT / 'cli/bin', pkg / 'cli/bin')
        for rel in ('cli/tipseek', 'cli/SHA256SUMS', 'cli/SBOM.spdx.json'):
            shutil.copy(ROOT / rel, pkg / rel, follow_symlinks=False)
        optional = pkg / 'optional'
        optional.mkdir()
        shutil.copy(args.isal_library, optional / 'libisal.so.2')
        shutil.copy(args.isal_license, optional / 'LICENSE.isal')
        stock = helpers(tmp, optional, args.archive)
        meta = output(pkg / 'cli/tipseek', '--version', '--verbose')
        if f'Commit: {head}' not in meta:
            raise ValueError('The CLI does not identify the current commit')
        for label, suffix in [('Helper', ''), ('Fallback', '-v4')]:
            meta += '\n' + label + ': ' + output(optional / ('tipseek-miniprot-batch' + suffix), '--version')
        (pkg / 'BUILD.txt').write_text(meta + '\nGzip: optional ISA-L (libisal.so.2)\n')
        archive = tmp / dest.name
        with tarfile.open(archive, 'w:gz') as tar:
            tar.add(pkg, arcname=name)
        with tarfile.open(archive) as tar:
            tar.extractall(tmp / 'verify', filter='data')
        verify(tmp / 'verify' / name, stock, version)
        archive.rename(dest)
    print(f'Verified {dest}')


if __name__ == '__main__':
    main()
