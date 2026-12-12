use std::process::Command;
fn main() {
    let output = |cmd: &str, args: &[&str]| {
        Command::new(cmd)
            .args(args)
            .output()
            .ok()
            .filter(|o| o.status.success())
            .map(|o| String::from_utf8_lossy(&o.stdout).trim().to_owned())
            .unwrap_or_else(|| "unknown".into())
    };
    let commit = if std::path::Path::new("../../.git").exists() {
        let head = output("git", &["rev-parse", "--git-path", "HEAD"]);
        println!("cargo:rerun-if-changed={head}");
        let branch = output("git", &["symbolic-ref", "-q", "HEAD"]);
        if branch != "unknown" {
            let path = output("git", &["rev-parse", "--git-path", &branch]);
            println!("cargo:rerun-if-changed={path}");
        }
        output("git", &["rev-parse", "HEAD"])
    } else {
        "unknown".into()
    };
    println!("cargo:rustc-env=TIPSEEK_COMMIT={commit}");
    for name in ["TARGET", "PROFILE"] {
        println!(
            "cargo:rustc-env=TIPSEEK_{name}={}",
            std::env::var(name).unwrap()
        );
    }
    println!(
        "cargo:rustc-env=TIPSEEK_RUST={}",
        output("rustc", &["--version"])
    );
}
