//! Enable native allocator parameters without raising the minimum Rust version.
use std::{env, error::Error, process::Command};

fn main() -> Result<(), Box<dyn Error>> {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rustc-check-cfg=cfg(has_allocator_api)");
    println!("cargo:rustc-check-cfg=cfg(numkit_exp_bench)");
    if env::var_os("CARGO_FEATURE_ALLOC").is_none() {
        return Ok(());
    }
    let output = Command::new(env::var_os("RUSTC").ok_or("missing RUSTC")?)
        .arg("--version")
        .output()?;
    let version = std::str::from_utf8(&output.stdout)?
        .split_whitespace()
        .nth(1)
        .ok_or("missing rustc version")?;
    let mut parts = version.split('.');
    let major = parts
        .next()
        .ok_or("missing major version")?
        .parse::<u32>()?;
    let minor = parts
        .next()
        .ok_or("missing minor version")?
        .parse::<u32>()?;
    if (major, minor) >= (1, 100) {
        println!("cargo:rustc-cfg=has_allocator_api");
    }
    Ok(())
}
