//! Two public presets over the existing cached SCO replay. Do not rerun annotation.
use super::{components, resolve_worker_budget, run};
use std::collections::BTreeMap;
use std::path::Path;

pub(super) const HELP: &str = "Usage: tipseek sco --run DIR -o NEW_DIR [--mode standard|sensitive] [-p INT|auto]

--workflow-profile writes stage timings, memory, storage and cache metrics under performance/.
Standard (default) reads TSR, GM2 or paired FASTQ from DIR/<sample>/filtered_pe.
Use --sensitive as a shortcut for --mode sensitive. Do not specify both.
Sensitive also checks other protein references and scans each full paired library.
  --panel DIR     Nucleotide family FASTAs (required for Sensitive, optional for Standard)
  --library TSV   Sensitive only. Header: sample<TAB>read1<TAB>read2
                  Use the exact sample IDs in gene/samples/. Paths are relative to the TSV.
  --annotation DIR  Override DIR/exon for a separate annotation cache
  --input DIR       Override DIR/gene for a separate gene candidate directory
  --backbone TSV    Fixed reference selection manifest for reproducible comparisons

Examples:
  tipseek sco --run exon_output -o result
  tipseek sco --run exon_output -o result_sensitive --mode sensitive --panel refs --library pairs.tsv
Use a fresh output directory outside the original run. Results are in sco/ and manifest/.";

fn arguments(args: &[String]) -> Result<(Vec<String>, bool), String> {
    let mut profiling = false;
    let mut options = BTreeMap::new();
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        let (key, inline) = arg
            .split_once('=')
            .map_or((arg.as_str(), None), |(k, v)| (k, Some(v)));
        if arg == "--workflow-profile" {
            if profiling {
                return Err("duplicate SCO option --workflow-profile".into());
            }
            profiling = true;
            continue;
        }
        if arg == "--sensitive" {
            if options.insert("--mode", "sensitive").is_some() {
                return Err("duplicate SCO mode. Use --sensitive or --mode, once".into());
            }
            continue;
        }
        let key = match key {
            "--out" | "-o" => "-o",
            "--threads" | "-p" => "-p",
            "--run" | "--mode" | "--panel" | "--library" | "--annotation" | "--input"
            | "--backbone" => key,
            _ => return Err(format!("unknown SCO option {key}. See tipseek sco --help")),
        };
        let value = inline
            .or_else(|| it.next().map(String::as_str))
            .filter(|v| !v.is_empty() && !v.starts_with('-'))
            .ok_or_else(|| format!("missing value for {key}"))?;
        if options.insert(key, value).is_some() {
            return Err(format!("duplicate SCO option {key}"));
        }
    }
    let required = |key: &str| {
        options
            .get(key)
            .copied()
            .ok_or_else(|| format!("tipseek sco requires {key}"))
    };
    let root = required("--run")?;
    let out = required("-o")?;
    let mode = options
        .get("--mode")
        .unwrap_or(&"standard")
        .to_ascii_lowercase();
    match mode.as_str() {
        "sensitive" => {
            required("--panel")?;
            required("--library")?;
        }
        "standard" if options.contains_key("--library") => {
            return Err("--library requires --mode sensitive".into())
        }
        "standard" => {}
        _ => return Err("expected --mode standard or sensitive".into()),
    }
    let workers = resolve_worker_budget(options.get("-p").unwrap_or(&"auto"))?.0;
    let directory = |key: &str, sub: &str| {
        options.get(key).map_or_else(
            || Path::new(root).join(sub).display().to_string(),
            |p| p.to_string(),
        )
    };
    let mut result = vec![
        "recover-sco".into(),
        "--sco-mode".into(),
        mode,
        "--annotation".into(),
        directory("--annotation", "exon"),
        "--input".into(),
        directory("--input", "gene"),
        "--rescue-reads-root".into(),
        root.into(),
        "--out".into(),
        out.into(),
        "--threads".into(),
        workers.to_string(),
    ];
    for (key, forward) in [
        ("--panel", "--rescue-panel"),
        ("--library", "--sco-library"),
        ("--backbone", "--sco-backbone-manifest"),
    ] {
        if let Some(value) = options.get(key) {
            result.extend([forward.into(), value.to_string()]);
        }
    }
    Ok((result, profiling))
}

pub(super) fn execute(args: &[String]) -> Result<(), String> {
    let (forwarded, profiling) = arguments(args)?;
    let bins = components()?;
    let monitor = profiling.then(|| {
        super::performance::enable();
        super::resources::Monitor::start()
    });
    let result = run(&bins, "gene_workflow", &forwarded);
    if let Some(monitor) = monitor {
        let output = super::value(&forwarded, &["--out"], "")?;
        monitor.report(Path::new(&output), result.is_ok())?;
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    fn presets(args: &[&str]) -> Result<Vec<String>, String> {
        arguments(
            &["--run", "run space", "-o", "new"]
                .into_iter()
                .chain(args.iter().copied())
                .map(str::to_string)
                .collect::<Vec<_>>(),
        )
        .map(|(forwarded, _)| forwarded)
    }
    #[test]
    fn profile_is_a_dispatcher_flag() {
        assert_eq!(
            presets(&["--workflow-profile"]).unwrap(),
            presets(&[]).unwrap()
        );
        assert!(presets(&["--panel", "--workflow-profile", "refs"]).is_err());
        assert!(presets(&["--workflow-profile", "--workflow-profile"]).is_err());
    }
    #[test]
    fn standard_is_default_and_infers_inputs() {
        let a = presets(&["-p", "2"]).unwrap();
        for pair in [
            ["--sco-mode", "standard"],
            ["--input", "run space/gene"],
            ["--annotation", "run space/exon"],
            ["--rescue-reads-root", "run space"],
            ["--threads", "2"],
        ] {
            assert!(a.windows(2).any(|v| v == pair));
        }
        assert!(!a.contains(&"--sco-library".to_owned()));
    }
    #[test]
    fn sensitive_supports_separate_caches() {
        let a = presets(&[
            "--mode=Sensitive",
            "--panel",
            "refs",
            "--library",
            "pairs.tsv",
            "--annotation",
            "a",
            "--input",
            "g",
            "--backbone",
            "f",
        ])
        .unwrap();
        for pair in [
            ["--sco-mode", "sensitive"],
            ["--input", "g"],
            ["--annotation", "a"],
            ["--rescue-panel", "refs"],
            ["--sco-library", "pairs.tsv"],
            ["--sco-backbone-manifest", "f"],
        ] {
            assert!(a.windows(2).any(|v| v == pair));
        }
    }
    #[test]
    fn sensitive_shortcut_keeps_the_replay_contract() {
        let extra = ["--panel", "refs", "--library", "pairs.tsv"];
        let expand = |mode: &[&str]| presets(&[mode, &extra].concat());
        assert_eq!(
            expand(&["--sensitive"]).unwrap(),
            expand(&["--mode", "sensitive"]).unwrap()
        );
        for bad in [
            &["--sensitive", "--mode=standard"][..],
            &["--mode=sensitive", "--sensitive"],
            &["--sensitive", "--sensitive"],
            &["--sensitive=false"],
        ] {
            assert!(expand(bad).is_err());
        }
        assert!(presets(&["--sensitive"]).is_err());
    }

    #[test]
    fn invalid_options_never_silently_downgrade() {
        for a in [
            &["--mode", "p3"][..],
            &["--mode", "sensitive"],
            &["--mode", "sensitive", "--panel", "refs"],
            &["--library", "tsv"],
            &["--out", "duplicate"],
            &["--unknown", "1"],
            &["-p", "0"],
            &["--mode", "--panel"],
            &["--mode"],
        ] {
            assert!(presets(a).is_err());
        }
    }
}
