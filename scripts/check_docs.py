#!/usr/bin/env python3
"""Check links, workflow coverage and documented CLI options without network access."""
from functools import cache
from pathlib import Path
import argparse
import re
import subprocess
from urllib.parse import unquote

ROOT = Path(__file__).resolve().parents[1]
WORKFLOWS = {'uce', 'gene', 'exon', 'sco', 'mito', 'profile', 'its2', 'population', 'rad', 'te'}
LINK = re.compile(r'\]\(([^)\s]+)\)|(?:src|href)="([^"]+)"')
FENCE = re.compile(r'^```[^\n]*\n(.*?)^```\s*$', re.M | re.S)
FLAG = re.compile(r'(?<!\S)--?[A-Za-z][\w-]*')


@cache
def anchors(path):
    text = path.read_text(encoding="utf-8")
    ids = set(re.findall(r'(?:name|id)="(.*?)"', text))
    for line in re.findall(r'^#+ (.*)', FENCE.sub('', text), re.M):
        label = re.sub(r'\[([^]]+)\]\(.*?\)', r'\1', line.lower().strip())
        ids.add(re.sub(r'[^\w\s-]', '', label).replace(' ', '-'))
    return ids


def check_links(path):
    text = FENCE.sub('', path.read_text(encoding="utf-8"))
    for match in LINK.finditer(text):
        url = unquote(match[1] or match[2])
        if re.match(r'^(?:[a-z]+:|//)', url):
            continue
        name, _, anchor = url.partition('#')
        target = (path.parent / name).resolve() if name else path
        if not target.is_relative_to(ROOT) or not target.exists():
            yield f'{path.relative_to(ROOT)}: missing local target {url}'
        elif anchor and target.suffix == '.md' and anchor not in anchors(target):
            yield f'{path.relative_to(ROOT)}: missing anchor {url}'


@cache
def help_text(topic):
    result = subprocess.run([ROOT / 'cli/tipseek', topic, '--help-all'],
                            text=True, capture_output=True, check=True)
    return result.stdout + result.stderr


def check_guides(cli):
    for language in ('en', 'zh'):
        folder = ROOT / 'docs' / language
        pages = {f.stem for f in (folder / 'workflows').glob('*.md')}
        if pages != WORKFLOWS:
            yield f'{language}: unexpected or missing guides {sorted(pages ^ WORKFLOWS)}'
        index = (folder / 'index.md').read_text()
        for topic in sorted(pages):
            if f'(workflows/{topic}.md)' not in index:
                yield f'{language}: {topic} missing from index'
            page = folder / 'workflows' / (topic + '.md')
            text = page.read_text()
            if f'cli/tipseek {topic} ' not in text or len(re.findall('^## ', text, re.M)) != 5:
                yield f'{page}: check command or section structure'
            if cli:
                for cmd, options in re.findall(r'^cli/tipseek ([\w-]+) (.*)',
                                               text.replace('\\\n', ' '), re.M):
                    flags = set(FLAG.findall(options))
                    unknown = flags - set(re.findall(r'--?[A-Za-z][\w-]*', help_text(cmd)))
                    if unknown:
                        yield f'{page.name}: {cmd} options absent from help {sorted(unknown)}'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cli', action='store_true', help='also compare guide flags with built CLI help')
    args = parser.parse_args()
    files = list(ROOT.glob('README*.md'))
    files.append(ROOT / 'CHANGELOG.md')
    for name in ('docs', 'manual', 'examples'):
        files.extend((ROOT / name).rglob('*.md'))
    errors = [error for path in files for error in check_links(path)]
    errors.extend(check_guides(args.cli))
    if errors:
        raise SystemExit('\n'.join(errors))
    print(f'Checked {len(files)} documents and {len(WORKFLOWS)} workflow pairs.')


if __name__ == '__main__':
    main()
