use std::{
    fs,
    path::{Path, PathBuf},
    process::Command,
};

struct Fixture(PathBuf);
impl Fixture {
    fn new(name: &str) -> Self {
        let root = std::env::temp_dir().join(format!("refilter-{}-{name}", std::process::id()));
        fs::create_dir_all(root.join("refs")).unwrap();
        fs::create_dir_all(root.join("reads")).unwrap();
        fs::write(
            root.join("refs/g.fa"),
            format!(">ref\n{}\n", "A".repeat(200)),
        )
        .unwrap();
        Self(root)
    }
    fn run(&self, output: &str, paired: bool, options: &[&str], profile: bool) -> PathBuf {
        let out = self.0.join(output);
        let result = Command::new(env!("CARGO_BIN_EXE_main_refilter_new"))
            .arg("-r")
            .arg(self.0.join("refs"))
            .arg(if paired { "-qd" } else { "-qs" })
            .arg(self.0.join("reads"))
            .arg("-o")
            .arg(&out)
            .args(["-kf", "21"])
            .args(options)
            .env("TIPSEEK_REFILTER_PROFILE", if profile { "1" } else { "0" })
            .output()
            .unwrap();
        assert!(result.status.success(), "{:?}", result);
        let err = String::from_utf8(result.stderr).unwrap();
        if profile {
            assert_eq!(
                err.lines()
                    .filter(|line| line.starts_with("refilter_profile\t"))
                    .count(),
                8
            );
        } else {
            assert!(err.is_empty());
        }
        out
    }
}
impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

// Encode each base as a one-base XOR delta and use literal qualities.
fn gm2(path: &Path, reads: &[&str]) {
    let mut bytes = Vec::new();
    for s in reads {
        let n = s.len() as u8;
        bytes.extend([0, 0, 2 * n, 128, 0, n]);
        let mut prev = 0;
        for b in s.bytes() {
            let code = b - 64;
            bytes.push(prev ^ code);
            prev = code;
        }
        bytes.extend(vec![b'I'; s.len()]);
    }
    fs::write(path, bytes).unwrap();
}

#[test]
fn linked_gm2_preserves_ids_quality_and_filtered_pair_order() {
    let f = Fixture::new("gm2");
    let a = "A".repeat(80);
    let t = "T".repeat(45);
    let n = "N".repeat(25);
    gm2(&f.0.join("reads/g_1.gm2"), &[&a, &a, &n]);
    gm2(&f.0.join("reads/g_2.gm2"), &[&a, &t, &a]);
    let mut expected = String::new();
    for (id, seq) in [("2/1", &a), ("2/2", &t), ("3/1", &n), ("3/2", &a)] {
        expected.push_str(&format!(
            "@read_{id}\n{seq}\n+\n{}\n",
            "I".repeat(seq.len())
        ));
    }
    for keep in [false, true] {
        let mut flags = vec!["--use-gm2-format", "--keep-linked-mates"];
        if keep {
            flags.push("--keep-temporaries");
        }
        let out = f.run(if keep { "keep" } else { "normal" }, true, &flags, keep);
        assert_eq!(fs::read_to_string(out.join("g.fq")).unwrap(), expected);
        if keep {
            assert_eq!(
                fs::read_to_string(out.join("large_files/g.fq")).unwrap(),
                expected
            );
        } else {
            assert!(!out.join("large_files").exists());
        }
    }
}

#[test]
fn adaptive_k_rolls_back_if_next_k_loses_coverage() {
    let f = Fixture::new("rollback");
    let sequence = "A".repeat(21) + &"C".repeat(129);
    let fq = format!("@id\n{sequence}\n+\n{}\n", "I".repeat(150)).repeat(10);
    fs::write(f.0.join("reads/g.fq"), &fq).unwrap();
    for (min, expected) in [("1", fq.as_str()), ("0", "")] {
        let out = f.run(min, false, &["--max-depth", "4", "--min-depth", min], false);
        assert_eq!(fs::read_to_string(out.join("g.fq")).unwrap(), expected);
    }
}
