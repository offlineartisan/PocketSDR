use std::env;
use std::fs;
use std::path::PathBuf;
use std::process::Command;

fn main() {
    println!("cargo:rerun-if-env-changed=CARGO_FEATURE_RATTLE");
    if env::var_os("CARGO_FEATURE_RATTLE").is_none() {
        return;
    }

    let manifest_dir = PathBuf::from(env::var("CARGO_MANIFEST_DIR").unwrap());
    let repo_root = manifest_dir
        .join("../../..")
        .canonicalize()
        .expect("resolve repo root");
    let proto_dir = repo_root.join("prototypes");
    let out_dir = PathBuf::from(env::var("OUT_DIR").unwrap());

    println!(
        "cargo:rerun-if-changed={}",
        proto_dir.join("pocketsdr/src/lib.rt").display()
    );
    println!(
        "cargo:rerun-if-changed={}",
        proto_dir.join("pocketsdr/base/src/lib.rt").display()
    );
    println!(
        "cargo:rerun-if-changed={}",
        proto_dir.join("pocketsdr/opt/src/lib.rt").display()
    );

    let status = Command::new("bazel")
        .current_dir(&proto_dir)
        .args(["build", "//pocketsdr:libpocketsdr_rattle.so"])
        .status()
        .expect("invoke bazel build //pocketsdr:libpocketsdr_rattle.so");
    assert!(
        status.success(),
        "bazel build //pocketsdr:libpocketsdr_rattle.so failed"
    );

    let built_so = proto_dir.join("bazel-bin/pocketsdr/libpocketsdr_rattle.so");
    let staged_so = out_dir.join("libpocketsdr_rattle.so");
    let _ = fs::remove_file(&staged_so);
    fs::copy(&built_so, &staged_so).expect("copy libpocketsdr_rattle.so");

    println!("cargo:rustc-link-search=native={}", out_dir.display());
    println!("cargo:rustc-link-lib=dylib=pocketsdr_rattle");
    println!("cargo:rustc-link-arg=-Wl,-rpath,{}", out_dir.display());
}
