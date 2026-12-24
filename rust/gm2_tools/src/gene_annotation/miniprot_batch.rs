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
    v4: bool,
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
    path.is_file().then_some(path)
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
    let result = Command::new(&path).arg("--version").output();
    match result
        .as_ref()
        .ok()
        .filter(|o| o.status.success())
        .map(|o| o.stdout.as_slice())
    {
        Some(b"tipseek-batch-v4 0.18-r281\n") => Some(Helper {
            path,
            v4: true,
            stream: true,
            limit: V3_LIMIT,
        }),
        Some(b"tipseek-batch-v3 0.18-r281\n") => Some(Helper {
            path,
            v4: false,
            stream: true,
            limit: V3_LIMIT,
        }),
        Some(b"tipseek-batch-v2 0.18-r281\n") => Some(Helper {
            path,
            v4: false,
            stream: true,
            limit: LEGACY_LIMIT,
        }),
        Some(b"tipseek-batch-v1 0.18-r281\n") if explicit => Some(Helper {
            path,
            v4: false,
            stream: false,
            limit: LEGACY_LIMIT,
        }),
        _ => {
            eprintln!("Incompatible miniprot batch helper. Using individual calls.");
            None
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
    let profile = helper.v4 && stage_profile::enabled();
    if profile {
        command.arg("--profile");
    }
    stage_profile::BATCHES.add(1);
    let result = if helper.stream {
        // V2/V3 consume all input before emitting output. Close stdin even on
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
        (
            body.as_bytes(),
            Some(fields.try_into().map_err(|_| invalid())?),
        )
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
    fn packaged_v3_and_v2_stream_and_v1_override() {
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
        assert!(current.v4 && current.stream);
        assert_eq!(current.limit, 128);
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
