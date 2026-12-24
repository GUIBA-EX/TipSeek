//! Optional miniprot 0.18 driver. Group process launches, never ranking domains.
use super::*;

const LEGACY_LIMIT: usize = 64;
const V3_LIMIT: usize = 128;

#[derive(Clone, Debug)]
pub(super) struct Config {
    pub version: String,
    pub helper: Option<Helper>,
}

#[derive(Clone, Debug)]
pub(super) struct Helper {
    path: PathBuf,
    pub(super) stream: bool,
    version: u8,
    fallback: Option<PathBuf>,
    pub(super) limit: usize,
}

// Never search the current working directory or PATH for an implicit helper.
fn packaged(exe: &Path) -> Option<PathBuf> {
    let bin = exe.parent()?;
    if !bin.ends_with("cli/bin") {
        return None;
    }
    let path = bin
        .parent()?
        .parent()?
        .join("optional/tipseek-miniprot-batch");
    Some(path)
}

fn discover(
    version: &str,
    setting: Option<std::ffi::OsString>,
    exe: Option<&Path>,
) -> Option<Helper> {
    if version != "0.18-r281" {
        return None;
    }
    let explicit = setting.is_some();
    let path = match setting {
        Some(value) if value.is_empty() || value == "off" => return None,
        Some(value) => PathBuf::from(value),
        None => packaged(exe?)?,
    };
    let primary = identify(&path, explicit);
    // Explicit overrides select exactly that executable or individual calls.
    let fallback = if !explicit && matches!(primary, None | Some(5)) {
        let old = path.with_file_name("tipseek-miniprot-batch-v4");
        (identify(&old, false) == Some(4)).then_some(old)
    } else {
        None
    };
    if let Some(version) = primary {
        Some(Helper::new(path, version, fallback))
    } else if let Some(old) = fallback {
        Some(Helper::new(old, 4, None))
    } else {
        if explicit || path.exists() {
            eprintln!("Incompatible miniprot batch helper. Using individual calls.");
        }
        None
    }
}

fn identify(path: &Path, explicit: bool) -> Option<u8> {
    let out = Command::new(path).arg("--version").output().ok()?;
    if !out.status.success() || !out.stderr.is_empty() {
        return None;
    }
    match out.stdout.as_slice() {
        b"tipseek-batch-v5 0.18-r281\n" => Some(5),
        b"tipseek-batch-v4 0.18-r281\n" => Some(4),
        b"tipseek-batch-v3 0.18-r281\n" => Some(3),
        b"tipseek-batch-v2 0.18-r281\n" => Some(2),
        b"tipseek-batch-v1 0.18-r281\n" if explicit => Some(1),
        _ => None,
    }
}

impl Helper {
    fn new(path: PathBuf, version: u8, fallback: Option<PathBuf>) -> Self {
        Self {
            path,
            version,
            stream: version >= 2,
            limit: if version >= 3 { V3_LIMIT } else { LEGACY_LIMIT },
            fallback,
        }
    }
}

impl Config {
    pub fn new(version: String) -> Self {
        let helper = discover(
            &version,
            env::var_os("TIPSEEK_MINIPROT_BATCH"),
            env::current_exe().ok().as_deref(),
        );
        Self { version, helper }
    }
}

fn split(bytes: &[u8], targets: &[(&str, &str)]) -> io::Result<Vec<std::ops::Range<usize>>> {
    let invalid = || {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "incomplete miniprot batch response",
        )
    };
    let text = std::str::from_utf8(bytes).map_err(|_| invalid())?;
    let mut blocks = text.split("##tipseek-target ");
    if blocks.next() != Some("") {
        return Err(invalid());
    }
    let mut records = Vec::with_capacity(targets.len());
    for &(id, _) in targets {
        let (name, gff) = blocks
            .next()
            .and_then(|s| s.split_once('\n'))
            .ok_or_else(invalid)?;
        if name != id || !gff.starts_with("##gff-version 3\n") || !gff.ends_with('\n') {
            return Err(invalid());
        }
        // Both slices point into the same validated stdout allocation.
        let begin = gff.as_ptr() as usize - bytes.as_ptr() as usize;
        records.push(begin..begin + gff.len());
    }
    if blocks.next().is_some() {
        return Err(invalid());
    }
    Ok(records)
}

pub(super) fn run(
    helper: &Helper,
    work: &Path,
    proteins: &Path,
    max_intron: usize,
    targets: &[(&str, &str)],
) -> io::Result<Vec<(AnnotationOutput, String)>> {
    let result = run_once(helper, work, proteins, max_intron, targets);
    if let (Err(_), Some(path)) = (&result, &helper.fallback) {
        stage_profile::V4_RETRIES.add(targets.len());
        let old = Helper::new(path.clone(), 4, None);
        return run_once(&old, work, proteins, max_intron, targets);
    }
    result
}

fn run_once(
    helper: &Helper,
    work: &Path,
    proteins: &Path,
    max_intron: usize,
    targets: &[(&str, &str)],
) -> io::Result<Vec<(AnnotationOutput, String)>> {
    use std::process::Stdio;
    let path = if helper.stream {
        PathBuf::from("-")
    } else {
        work.join(format!("{}.batch.fasta", targets[0].0))
    };
    let write_targets = |dst: &mut dyn Write| -> io::Result<()> {
        let mut writer = BufWriter::new(dst);
        for (id, dna) in targets {
            writeln!(writer, ">{id}\n{dna}")?;
        }
        writer.flush()
    };
    let mut command = Command::new(&helper.path);
    command.arg(max_intron.to_string()).arg(&path).arg(proteins);
    let profile = helper.version >= 4 && stage_profile::enabled();
    if profile {
        command.arg("--profile");
    }
    stage_profile::BATCHES.add(1);
    let result = if helper.stream {
        // Streaming helpers consume all input before emitting output. Close stdin even on
        // failure and always reap the child before attempting stock miniprot.
        let spawn = stage_profile::SPAWN.start();
        let mut child = command
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()?;
        drop(spawn);
        let _wait = stage_profile::IPC.start();
        let written = write_targets(&mut child.stdin.take().unwrap());
        let output = child.wait_with_output()?;
        written?;
        output
    } else {
        let mut file = File::create(&path)?;
        let written = write_targets(&mut file);
        drop(file);
        let output = written.and_then(|()| command.output());
        fs::remove_file(&path)?;
        output?
    };
    if !result.status.success() || !result.stderr.is_empty() {
        return Err(io::Error::other(format!(
            "{} {}",
            result.status,
            String::from_utf8_lossy(&result.stderr)
        )));
    }
    let command = format!(
        "{} {max_intron} {} {}",
        helper.path.display(),
        path.display(),
        proteins.display()
    );
    let data = if helper.stream {
        result
            .stdout
            .strip_suffix(b"##tipseek-batch-end\n")
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "truncated miniprot batch response",
                )
            })?
    } else {
        &result.stdout
    };
    let _timer = stage_profile::SPLIT.start();
    let (data, stats) = if profile {
        let invalid = || io::Error::new(io::ErrorKind::InvalidData, "invalid helper profile");
        let (body, line) = std::str::from_utf8(data)
            .map_err(|_| invalid())?
            .rsplit_once("##tipseek-profile ")
            .ok_or_else(invalid)?;
        let fields = line
            .strip_suffix('\n')
            .ok_or_else(invalid)?
            .split(' ')
            .map(str::parse::<u64>)
            .collect::<Result<Vec<_>, _>>()
            .map_err(|_| invalid())?;
        if fields.len() != if helper.version == 5 { 16 } else { 8 } {
            return Err(invalid());
        }
        let mut stats = [0; 16];
        stats[..fields.len()].copy_from_slice(&fields);
        (body.as_bytes(), Some(stats))
    } else {
        (data, None)
    };
    let ranges = split(data, targets)?;
    if let Some(stats) = stats {
        stage_profile::helper_stats(stats);
    }
    let shared = std::sync::Arc::new(result.stdout);
    Ok(ranges
        .into_iter()
        .map(|range| {
            (
                AnnotationOutput {
                    stdout: shared.clone(),
                    range,
                    stderr: Vec::new(),
                    ok: true,
                },
                command.clone(),
            )
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[cfg(unix)]
    #[test]
    fn packaged_versions_retry_v4_and_respect_explicit_overrides() {
        use std::os::unix::fs::PermissionsExt;
        let tmp = tempfile::tempdir().unwrap();
        let root = tmp.path();
        let exe = root.join("cli/bin/gene_workflow");
        let path = root.join("optional/tipseek-miniprot-batch");
        fs::create_dir_all(path.parent().unwrap()).unwrap();
        let install = |version: &str, body: &str| {
            fs::write(&path,format!("#!/bin/sh\nif [ \"$1\" = --version ]; then echo tipseek-batch-{version} 0.18-r281; exit 0; fi\nset -e\n{body}\n")).unwrap();
            fs::set_permissions(&path, fs::Permissions::from_mode(0o755)).unwrap();
        };
        let pick = |setting| discover("0.18-r281", setting, Some(&exe));
        assert!(pick(None).is_none());
        install("v4", "exit 1");
        let current = pick(None).unwrap();
        assert!(current.version == 4 && current.stream);
        assert_eq!(current.limit, 128);
        let old = path.with_file_name("tipseek-miniprot-batch-v4");
        install(
            "v4",
            r#"cat >/dev/null
printf '##tipseek-target A\n##gff-version 3\n##tipseek-batch-end\n'"#,
        );
        fs::rename(&path, &old).unwrap();
        assert_eq!(pick(None).unwrap().version, 4);
        install("v5", "cat >/dev/null; echo truncated");
        let v5 = pick(None).unwrap();
        assert_eq!(v5.version, 5);
        assert_eq!(v5.limit, V3_LIMIT);
        let attempt = |h: &Helper| run(h, root, &root.join("p.faa"), 50000, &[("A", "ACGT")]);
        let recovered = attempt(&v5).unwrap();
        assert_eq!(recovered[0].0.stdout(), b"##gff-version 3\n");
        assert!(recovered[0].1.contains("tipseek-miniprot-batch-v4"));
        assert!(attempt(&pick(Some(path.clone().into())).unwrap()).is_err());
        fs::remove_file(old).unwrap();
        assert!(attempt(&v5).is_err());
        install("v2", "exit 1");
        assert_eq!(pick(None).unwrap().limit, LEGACY_LIMIT);
        install(
            "v3",
            r#"test "$2" = -
test "$(cat)" = ">A
ACGT"
printf '##tipseek-target A\n##gff-version 3\n##tipseek-batch-end\n'"#,
        );
        assert!(discover("0.19", None, Some(&exe)).is_none());
        assert!(pick(Some("off".into())).is_none());
        assert!(pick(Some("".into())).is_none());
        assert!(pick(Some(root.join("missing").into())).is_none());
        let driver = pick(None).unwrap();
        assert_eq!(driver.limit, V3_LIMIT);
        let invoke = |helper| run(helper, root, &root.join("p.faa"), 50000, &[("A", "ACGT")]);
        assert_eq!(invoke(&driver).unwrap()[0].0.stdout(), b"##gff-version 3\n");
        install(
            "v2",
            r#"cat >/dev/null
printf '##tipseek-target A\n##gff-version 3\n'"#,
        );
        assert!(invoke(&driver).is_err());
        install(
            "v1",
            r#"test -f "$2"
printf '##tipseek-target A\n##gff-version 3\n'"#,
        );
        assert!(pick(None).is_none());
        assert!(invoke(&pick(Some(path.into())).unwrap()).is_ok());
        assert!(!root.join("A.batch.fasta").exists());
    }

    #[test]
    fn batch_responses_preserve_empty_hits_and_reject_missing_or_reordered_records() {
        let data=b"##tipseek-target A\n##gff-version 3\n##tipseek-target B\n##gff-version 3\nB\tminiprot\n";
        let records = split(data, &[("A", ""), ("B", "")]).unwrap();
        assert_eq!(&data[records[0].clone()], b"##gff-version 3\n");
        assert_eq!(&data[records[1].clone()], b"##gff-version 3\nB\tminiprot\n");
        assert!(split(data, &[("B", ""), ("A", "")]).is_err());
        assert!(split(data, &[("A", "")]).is_err());
        assert!(split(data, &[("A", ""), ("B", ""), ("C", "")]).is_err());
    }
}
