//! Optional miniprot 0.18 driver. Group process launches, never ranking domains.
use super::*;

pub(super) const LIMIT: usize = 64;

#[derive(Clone, Debug)]
pub(super) struct Config {
    pub version: String,
    pub helper: Option<PathBuf>,
}

impl Config {
    pub fn new(version: String) -> Self {
        let helper = env::var_os("TIPSEEK_MINIPROT_BATCH")
            .filter(|s| !s.is_empty())
            .map(PathBuf::from)
            .filter(|path| {
                let valid = version == "0.18-r281"
                    && Command::new(path).arg("--version").output().is_ok_and(|o| {
                        o.status.success() && o.stdout == b"tipseek-batch-v1 0.18-r281\n"
                    });
                if !valid {
                    eprintln!("Incompatible miniprot batch helper. Using individual calls.");
                }
                valid
            });
        Self { version, helper }
    }
}

fn split(bytes: &[u8], targets: &[(&str, &str)]) -> io::Result<Vec<Vec<u8>>> {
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
        records.push(gff.as_bytes().to_vec());
    }
    if blocks.next().is_some() {
        return Err(invalid());
    }
    Ok(records)
}

pub(super) fn run(
    helper: &Path,
    work: &Path,
    proteins: &Path,
    max_intron: usize,
    targets: &[(&str, &str)],
) -> io::Result<Vec<(AnnotationOutput, String)>> {
    let path = work.join(format!("{}.batch.fasta", targets[0].0));
    let mut writer = BufWriter::new(File::create(&path)?);
    for (id, dna) in targets {
        writeln!(writer, ">{id}\n{dna}")?;
    }
    writer.flush()?;
    drop(writer);
    let result = Command::new(helper)
        .arg(max_intron.to_string())
        .arg(&path)
        .arg(proteins)
        .output();
    fs::remove_file(&path)?;
    let result = result?;
    if !result.status.success() || !result.stderr.is_empty() {
        return Err(io::Error::other(format!(
            "{} {}",
            result.status,
            String::from_utf8_lossy(&result.stderr)
        )));
    }
    let command = format!(
        "{} {max_intron} {} {}",
        helper.display(),
        path.display(),
        proteins.display()
    );
    Ok(split(&result.stdout, targets)?
        .into_iter()
        .map(|stdout| {
            (
                AnnotationOutput {
                    stdout,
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
    #[test]
    fn batch_responses_preserve_empty_hits_and_reject_missing_or_reordered_records() {
        let data=b"##tipseek-target A\n##gff-version 3\n##tipseek-target B\n##gff-version 3\nB\tminiprot\n";
        let records = split(data, &[("A", ""), ("B", "")]).unwrap();
        assert_eq!(records[0], b"##gff-version 3\n");
        assert_eq!(records[1], b"##gff-version 3\nB\tminiprot\n");
        assert!(split(data, &[("B", ""), ("A", "")]).is_err());
        assert!(split(data, &[("A", "")]).is_err());
        assert!(split(data, &[("A", ""), ("B", ""), ("C", "")]).is_err());
    }
}
