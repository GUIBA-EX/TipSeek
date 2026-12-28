# Prepare a TipSeek release

## Before tagging

Use a clean Linux x86_64 checkout with the pinned Rust toolchain, GCC, Make, Python 3.12+, Git, zlib development files and ISA-L development files. The Linux CI job targets Ubuntu 24.04. On that system install `build-essential zlib1g-dev libisal-dev` before building. Check the [CI workflow](https://github.com/GUIBA-EX/TipSeek/blob/master/.github/workflows/ci.yml) for the same test sequence.

1. Set the workspace version in `Cargo.toml`, refresh the workspace versions in `Cargo.lock` and review the diff. For a stable release, update `CITATION.cff` with the version, tag URL and date. Finalize the corresponding changelog section.
2. Include all example data and expected outputs in Git. A valid UCE example includes the tracked FASTA below `expected/uce/1_Demo/results/`. Only tracked documentation, examples and release scripts enter the package.
3. Run these checks before tagging. Build from an empty `dist/` or use a new `--output-dir`. The packager refuses to overwrite an archive.

```bash
python3 scripts/check_docs.py
cargo fmt --all -- --check
cargo check --locked --workspace
cargo test --locked --workspace
cargo clippy --locked --workspace --all-targets -- -D warnings
python3 scripts/package_linux.py
```

The packager builds TipSeek with an executable-relative library search path, adds ISA-L and its license, and compiles both batch helpers from the pinned miniprot archive. It builds a separate unmodified miniprot for validation only. For an offline build, supply `--archive /path/to/v0.18.tar.gz` and cache the Rust dependencies first. Use `--isal-library` and `--isal-license` to override the Ubuntu library and copyright paths together. Set `TIPSEEK_ISAL_INCLUDE` before building if headers are outside the usual include directory.

## Review the packaged build

The script extracts a new copy, checks linked libraries and distribution metadata, validates links and workflow commands, and runs the TSR/GM2 comparison and all [examples](../../examples/README.md). It checks the selected miniprot executable in command provenance for automatic V5, explicit V4 and standalone execution. A verified archive is written to the output directory only after these checks pass.

The expected files are a regression baseline. To update them, reproduce the difference with a documented release, review the biological fields and record the reason in the changelog. Do not regenerate them from the candidate as part of a test.

## Tag and publication

The release manager creates the annotated tag on the reviewed commit. The tag job runs `python3 scripts/package_linux.py --tag "$GITHUB_REF_NAME"`. It checks the tag, version, Git commit and citation, then uploads a verified Linux archive as a workflow artifact. Branch and pull request jobs cover Apple silicon. Check that the same commit passed the Apple job before publication. A manual dispatch can repeat both platforms.

Download the archive from the successful tag run. Check `BUILD.txt` against the tag commit, attach the original tarball to the draft GitHub Release and include the relevant changelog and installation notes. Publication remains a separate maintainer action. Download the published asset, compare it with the reviewed tarball using `cmp` and repeat the example checks in a fresh directory.
