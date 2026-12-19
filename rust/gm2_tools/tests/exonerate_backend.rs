#![cfg(unix)]
use std::{fs, os::unix::fs::PermissionsExt, process::Command};

#[test]
fn standalone_backend_uses_path_and_validates_padding_without_miniprot() {
    let root = std::env::temp_dir().join(format!(
        "tipseek-backend-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let bin = root.join("bin");
    let input = root.join("gene");
    let refs = root.join("refs");
    let proteins = root.join("proteins");
    fs::create_dir_all(&bin).unwrap();
    fs::create_dir_all(input.join("samples/s/candidates")).unwrap();
    fs::create_dir_all(&refs).unwrap();
    fs::create_dir_all(&proteins).unwrap();
    fs::write(
        input.join("samples/s/candidates/f.fasta"),
        ">left\nATGAAAGT\n>right\nAGTTTCCCTAA\n",
    )
    .unwrap();
    fs::write(refs.join("f.fasta"), ">p\nATGAAATTTCCCTAA\n").unwrap();
    fs::write(proteins.join("f.faa"), ">p\nMKFP\n").unwrap();
    let executable = bin.join("exonerate-rs");
    let script = "#!/bin/sh\nif [ \"$1\" = --version ]; then echo exonerate-rs-test; exit 0; fi\nfor arg do target=$arg; done\ncase \"$target\" in\n*/TSK000001/*) echo 'vulgar: p 0 2 . TSK000001 0 6 + 20 M 2 6';;\n*/TSK000002/*) echo 'vulgar: p 2 4 . TSK000002 2 8 + 20 M 2 6';;\n*/TSKPAD001/*) echo 'vulgar: p 0 4 . TSKPAD001 0 116 + 40 M 2 6 5 0 2 I 0 100 3 0 2 M 2 6';;\nesac\n";
    fs::write(&executable, script).unwrap();
    fs::set_permissions(&executable, fs::Permissions::from_mode(0o755)).unwrap();
    let run = |output: &std::path::Path, threads: &str| {
        Command::new(env!("CARGO_BIN_EXE_gene_workflow"))
            .env("PATH", &bin) // Only the fake Exonerate is discoverable.
            .args(["annotate", "--backend", "exonerate-rs", "--input"])
            .arg(&input)
            .arg("--nucleotide-reference")
            .arg(&refs)
            .arg("--protein-reference")
            .arg(&proteins)
            .arg("--out")
            .arg(output)
            .args([
                "--threads",
                threads,
                "--annotation-storage",
                if output.ends_with("compact") {
                    "tsa"
                } else {
                    "files"
                },
            ])
            .output()
            .unwrap()
    };
    let out = root.join("ok");
    let result = run(&out, "1");
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let parallel = root.join("parallel");
    assert!(run(&parallel, "4").status.success());
    for relative in [
        "models/gene_models.tsv",
        "models/gene_segments.tsv",
        "manifest/fragment_groups.tsv",
        "manifest/fragment_chains.tsv",
        "cds/f.fasta",
    ] {
        assert_eq!(
            fs::read(out.join(relative)).unwrap(),
            fs::read(parallel.join(relative)).unwrap(),
            "{relative}"
        );
    }
    let compact = root.join("compact");
    let res = run(&compact, "4");
    assert!(
        res.status.success(),
        "{}",
        String::from_utf8_lossy(&res.stderr)
    );
    let export = root.join("export");
    let status_path = "raw_exonerate/s/f/TSK000001/status.txt";
    assert!(Command::new(env!("CARGO_BIN_EXE_gene_workflow"))
        .args(["export-annotation", "--run"])
        .arg(&compact)
        .arg("-o")
        .arg(&export)
        .status()
        .unwrap()
        .success());
    for rel in [
        "raw_exonerate/s/f/TSK000001.vulgar",
        "raw_exonerate/s/f/TSKPAD001.vulgar",
        "raw_exonerate/s/f/TSK000001/target.fasta",
    ] {
        assert_eq!(
            fs::read(out.join(rel)).unwrap(),
            fs::read(export.join(rel)).unwrap()
        );
    }
    assert!(fs::read_to_string(export.join(status_path))
        .unwrap()
        .starts_with("ok\nseconds="));
    let select = |source: &std::path::Path, dest: &str| {
        Command::new(env!("CARGO_BIN_EXE_gene_workflow"))
            .args(["export-annotation", "--run"])
            .arg(source)
            .args(["--type", "raw", "--family", "f", "--sample", "s", "-o"])
            .arg(root.join(dest))
            .output()
            .unwrap()
            .status
            .success()
    };
    for (source, dest) in [(&compact, "tsa_raw"), (&out, "legacy_raw")] {
        assert!(select(source, dest));
        assert!(!root.join(dest).join("gff3").exists());
        assert!(!select(source, dest));
        let rel = "raw_exonerate/s/f/TSK000001.vulgar";
        assert_eq!(
            fs::read(root.join(dest).join(rel)).unwrap(),
            fs::read(out.join(rel)).unwrap()
        );
    }
    let archive = compact.join("annotation_store/raw_exonerate/s/f.tsa");
    let mut damaged = fs::read(&archive).unwrap();
    damaged.pop();
    fs::write(&archive, damaged).unwrap();
    assert!(!select(&compact, "broken"));
    assert!(!root.join("broken").exists());
    fs::remove_file(&archive).unwrap();
    assert!(!select(&compact, "missing"));
    assert!(!root.join("missing").exists());
    assert!(!out.join("raw_miniprot").exists());
    assert!(fs::read_to_string(out.join("manifest/fragment_groups.tsv"))
        .unwrap()
        .contains("padded_validated"));
    assert!(fs::read_to_string(out.join("cds/f.fasta"))
        .unwrap()
        .contains("ATGAAATTTCCC"));
    assert!(fs::read_to_string(out.join("models/gene_models.tsv"))
        .unwrap()
        .contains("\t1.000000\t.\t"));
    // The source fragments remain clean, but reannotation inserts a stop at
    // the padded path end. It must not supersede them with a complete model.
    fs::write(
        &executable,
        script.replace(
            "TSKPAD001 0 116 + 40 M 2 6 5 0 2 I 0 100 3 0 2 M 2 6",
            "TSKPAD001 0 119 + 40 M 2 6 5 0 2 I 0 100 3 0 2 M 2 6 G 0 3",
        ),
    )
    .unwrap();
    let rejected = root.join("padded_stop");
    assert!(run(&rejected, "4").status.success());
    assert!(
        fs::read_to_string(rejected.join("manifest/fragment_groups.tsv"))
            .unwrap()
            .contains("padded_validation_failed")
    );
    let audit = fs::read_to_string(rejected.join("manifest/padded_models.tsv")).unwrap();
    assert!(audit.contains("internal_stop"));
    assert!(audit.contains("structurally_ineligible;not_complete"));
    assert!(!fs::read_to_string(rejected.join("models/gene_models.tsv"))
        .unwrap()
        .contains("superseded_by_padded_join"));
    for (name, body, expected) in [
        ("nohit", "exit 0", "no_exonerate_model"),
        ("failed", "exit 3", "exonerate_failed"),
    ] {
        fs::write(&executable, format!("#!/bin/sh\nif [ \"$1\" = --version ]; then echo exonerate-rs-test; exit 0; fi\n{body}\n")).unwrap();
        let out = root.join(name);
        assert!(run(&out, "1").status.success());
        assert!(
            fs::read_to_string(out.join("manifest/candidate_manifest.tsv"))
                .unwrap()
                .contains(expected)
        );
    }
    fs::write(&executable, "#!/bin/sh\nif [ \"$1\" = --version ]; then echo exonerate-rs-test; exit 0; fi\necho invalid-output\n").unwrap();
    assert!(!run(&root.join("malformed"), "4").status.success());
    fs::remove_file(&executable).unwrap();
    let preserved = root.join("preserved");
    fs::create_dir_all(&preserved).unwrap();
    fs::write(preserved.join("sentinel"), "keep").unwrap();
    assert!(!run(&preserved, "4").status.success());
    assert_eq!(
        fs::read_to_string(preserved.join("sentinel")).unwrap(),
        "keep"
    );
    fs::remove_dir_all(root).unwrap();
}

#[test]
fn three_contigs_include_short_middle_exon_and_cannot_skip_it() {
    let root = std::env::temp_dir().join(format!("tipseek-three-{}", std::process::id()));
    let _ = fs::remove_dir_all(&root);
    let bin = root.join("bin");
    let input = root.join("gene");
    let refs = root.join("refs");
    let proteins = root.join("proteins");
    for d in [&bin, &refs, &proteins, &input.join("samples/s/candidates")] {
        fs::create_dir_all(d).unwrap();
    }
    fs::write(
        input.join("samples/s/candidates/f.fasta"),
        format!(
            ">left\n{}GT\n>middle\nAG{}GT\n>right\nAG{}\n",
            "GCT".repeat(45),
            "GCT".repeat(10),
            "GCT".repeat(45)
        ),
    )
    .unwrap();
    fs::write(refs.join("f.fasta"), format!(">p\n{}\n", "GCT".repeat(100))).unwrap();
    fs::write(proteins.join("f.faa"), format!(">p\n{}\n", "A".repeat(100))).unwrap();
    let script="#!/bin/sh\nif [ \"$1\" = --version ]; then echo exonerate-rs-test; exit 0; fi\nfor arg do target=$arg; done\ncase \"$target\" in\n*/TSK000001/*) echo 'vulgar: p 0 45 . TSK000001 0 135 + 100 M 45 135';;\n*/TSK000002/*) echo 'vulgar: p 45 55 . TSK000002 2 32 + 50 M 10 30';;\n*/TSK000003/*) echo 'vulgar: p 55 100 . TSK000003 2 137 + 100 M 45 135';;\n*/TSKPAD001/*) echo 'vulgar: p 0 100 . TSKPAD001 0 508 + 250 M 45 135 5 0 2 I 0 100 3 0 2 M 10 30 5 0 2 I 0 100 3 0 2 M 45 135';;\nesac\n";
    let executable = bin.join("exonerate-rs");
    fs::write(&executable, script).unwrap();
    fs::set_permissions(&executable, fs::Permissions::from_mode(0o755)).unwrap();
    let run = |out: &std::path::Path| {
        Command::new(env!("CARGO_BIN_EXE_gene_workflow"))
            .env("PATH", &bin)
            .args(["annotate", "--backend", "exonerate-rs", "--input"])
            .arg(&input)
            .arg("--nucleotide-reference")
            .arg(&refs)
            .arg("--protein-reference")
            .arg(&proteins)
            .arg("--out")
            .arg(out)
            .output()
            .unwrap()
    };
    let out = root.join("ok");
    let result = run(&out);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert!(fs::read_to_string(out.join("manifest/fragment_groups.tsv"))
        .unwrap()
        .contains("padded_validated"));
    let models = fs::read_to_string(out.join("models/gene_models.tsv")).unwrap();
    assert_eq!(models.matches("superseded_by_padded_join").count(), 3);
    assert!(fs::read_to_string(out.join("cds/f.fasta"))
        .unwrap()
        .contains(&"GCT".repeat(100)));
    assert!(!out.join("fragment_scaffolds/f.fasta").exists());
    assert!(fs::read_to_string(out.join("fragment_cds/f.fasta"))
        .unwrap()
        .contains("reference_ordered_unvalidated"));
    fs::write(
        &executable,
        script.replace(
            "5 0 2 I 0 100 3 0 2 M 10 30 5 0 2 I 0 100 3 0 2",
            "5 0 2 I 0 234 3 0 2 G 10 0",
        ),
    )
    .unwrap();
    let bad = root.join("skipped");
    assert!(run(&bad).status.success());
    assert!(fs::read_to_string(bad.join("manifest/padded_models.tsv"))
        .unwrap()
        .contains("source_fragment_not_recovered"));
    assert!(!fs::read_to_string(bad.join("models/gene_models.tsv"))
        .unwrap()
        .contains("superseded_by_padded_join"));
    let fallback = fs::read_to_string(bad.join("fragment_scaffolds/f.fasta")).unwrap();
    assert!(fallback.contains("reference_ordered_unvalidated"));
    let seq: String = fallback.lines().skip(1).collect();
    assert_eq!(
        seq,
        ["GCT".repeat(45), "GCT".repeat(10), "GCT".repeat(45)].join(&"N".repeat(100))
    );
    let manifest = fs::read_to_string(bad.join("manifest/fragment_scaffolds.tsv")).unwrap();
    assert_eq!(manifest.lines().count(), 4);
    assert!(manifest.contains("\tmiddle\t+\t2\t32\t45\t55\t235\t265\t100\t"));
    fs::remove_dir_all(root).unwrap();
}

#[test]
fn missed_exons_survive_parallel_cohort_replay_with_aligned_proteins() {
    let root = std::env::temp_dir().join(format!(
        "tipseek-local-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let bin = root.join("bin");
    let input = root.join("gene");
    let refs = root.join("refs");
    let proteins = root.join("proteins");
    for d in [&bin, &refs, &proteins] {
        fs::create_dir_all(d).unwrap();
    }
    let executable = bin.join("exonerate-rs");
    // A successful backend with no model. The only possible source of
    // coding sequence is the independent fragment search.
    fs::write(
        &executable,
        "#!/bin/sh\nif [ \"$1\" = --version ]; then echo test; fi\nexit 0\n",
    )
    .unwrap();
    fs::set_permissions(&executable, fs::Permissions::from_mode(0o755)).unwrap();
    let dna = "ATGGCTGAATTTGGTTGGAAACCTGTTACT";
    for sample in ["A", "B"] {
        let dir = input.join("samples").join(sample).join("candidates");
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join("f.fasta"), format!(">c\n{dna}\n")).unwrap();
    }
    fs::write(refs.join("f.fasta"), format!(">p\n{dna}\n")).unwrap();
    let protein = proteins.join("f.faa");
    fs::write(&protein, ">p\nMAEFG-WKPVT\n>q\nMAEFGTWKPVT\n").unwrap();
    let run = |name: &str, threads: &str| {
        Command::new(env!("CARGO_BIN_EXE_gene_workflow"))
            .env("PATH", &bin)
            .args(["annotate", "--backend", "exonerate-rs", "--input"])
            .arg(&input)
            .arg("--nucleotide-reference")
            .arg(&refs)
            .arg("--protein-reference")
            .arg(&proteins)
            .args(["--sco-reference", "p", "--threads", threads, "--out"])
            .arg(root.join(name))
            .args([
                "--annotation-storage",
                if name == "compact" { "tsa" } else { "files" },
            ])
            .output()
            .unwrap()
    };
    for (name, threads) in [("serial", "1"), ("parallel", "4"), ("compact", "4")] {
        let result = run(name, threads);
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
    }
    let serial = root.join("serial");
    let replay = Command::new(env!("CARGO_BIN_EXE_gene_workflow"))
        .env("TIPSEEK_SCO_PROFILE", "1")
        .env_remove("TIPSEEK_PROJECTION_CACHE")
        .arg("recover-sco")
        .arg("--annotation")
        .arg(&serial)
        .arg("--input")
        .arg(&input)
        .args(["--sco-reference", "p", "--out"])
        .arg(root.join("replay"))
        .output()
        .unwrap();
    assert!(
        replay.status.success(),
        "{}",
        String::from_utf8_lossy(&replay.stderr)
    );
    let profile = String::from_utf8_lossy(&replay.stderr);
    assert!(
        profile.contains("SCO_PROJECTION_CACHE\tmemory=1\tdisk=0\tmisses=1\terrors=0"),
        "{profile}"
    );
    for rel in [
        "sco/f.fasta",
        "sco_aligned/f.fasta",
        "exon_fragments/f.fasta",
        "exon_fragments/f.tsv",
        "manifest/sco_recovery.tsv",
        "sco_masks/f.tsv",
        "sco_qc/f.tsv",
    ] {
        let content = fs::read(serial.join(rel)).unwrap();
        for other in ["parallel", "replay", "compact"] {
            assert_eq!(
                content,
                fs::read(root.join(other).join(rel)).unwrap(),
                "{rel}"
            );
        }
    }
    let expected = format!("{}NNN{}", &dna[..15], &dna[15..]);
    assert_eq!(
        fs::read_to_string(serial.join("sco_aligned/f.fasta"))
            .unwrap()
            .matches(&expected)
            .count(),
        2
    );
    assert_eq!(
        fs::read_to_string(serial.join("sco/f.fasta"))
            .unwrap()
            .matches(dna)
            .count(),
        2
    );
    assert!(!serial.join("cds/f.fasta").exists());
    fs::write(protein, ">p\nMAEFG-WKPVT\n>q\nMAEFGWKPVT\n").unwrap();
    assert!(!run("invalid", "1").status.success());
    fs::remove_dir_all(root).unwrap();
}
