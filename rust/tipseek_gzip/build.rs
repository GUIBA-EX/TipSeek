use std::process::Command;

fn main() {
    println!("cargo:rustc-check-cfg=cfg(isa_l)");
    println!("cargo:rerun-if-env-changed=TIPSEEK_ISAL_INCLUDE");
    println!("cargo:rerun-if-changed=src/isal.c");
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("linux")
        && std::env::var("HOST") == std::env::var("TARGET")
    {
        let include = std::env::var_os("TIPSEEK_ISAL_INCLUDE")
            .map(std::path::PathBuf::from)
            .unwrap_or_else(|| "/usr/include".into());
        let header = include.join("isa-l/igzip_lib.h");
        if header.is_file() {
            println!("cargo:rerun-if-changed={}", header.display());
            cc::Build::new()
                .include(include)
                .file("src/isal.c")
                .compile("tipseek_isal");
            println!("cargo:rustc-cfg=isa_l");
        }
    }
    println!("cargo:rustc-check-cfg=cfg(system_zlib_ng)");
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-env-changed=PKG_CONFIG_PATH");
    println!("cargo:rerun-if-env-changed=PKG_CONFIG_LIBDIR");

    let Ok(output) = Command::new("pkg-config")
        .args(["--libs", "zlib-ng"])
        .output()
    else {
        return;
    };
    if !output.status.success() {
        return;
    }
    for flag in String::from_utf8_lossy(&output.stdout).split_whitespace() {
        if let Some(path) = flag.strip_prefix("-L") {
            println!("cargo:rustc-link-search=native={path}");
        } else if let Some(library) = flag.strip_prefix("-l") {
            println!("cargo:rustc-link-lib={library}");
        }
    }
    println!("cargo:rustc-cfg=system_zlib_ng");
    println!("cargo:warning=tipseek_gzip: native zlib-ng detected through pkg-config");
}
