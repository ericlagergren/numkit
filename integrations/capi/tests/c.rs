#![cfg(test)]

//! Compile the C tests as C and C++ and run them against both libraries.
//!
//! `CC` and `CXX` choose the compilers. `CFLAGS` adds options, such as a
//! sanitizer. `NUMKIT_CAPI_RUNNER` is a command that runs each program, such
//! as valgrind.

use std::{
    env,
    path::{Path, PathBuf},
    process::Command,
    sync::OnceLock,
};

/// Warnings that a caller may have turned into errors.
const WARNINGS: &[&str] = &[
    "-Wall",
    "-Wextra",
    "-Wpedantic",
    "-Wconversion",
    "-Wsign-conversion",
    "-Wshadow",
    "-Wundef",
    "-Werror",
];

/// Run a command to completion and return its output.
fn run(command: &mut Command) -> String {
    let output = command
        .output()
        .unwrap_or_else(|e| panic!("{command:?}: {e}"));
    let (stdout, stderr) = (
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr),
    );
    assert!(
        output.status.success(),
        "{command:?}: {}\n{stdout}{stderr}",
        output.status
    );
    stdout.into_owned()
}

/// The words of an environment variable.
fn words(name: &str) -> Vec<String> {
    let value = env::var(name).unwrap_or_default();
    value.split_whitespace().map(str::to_owned).collect()
}

/// The staticlib and cdylib in the target, profile and directory selected
/// for this test. Older versions of Cargo build both beside the test.
fn library(shared: bool) -> PathBuf {
    let suffix = if shared {
        env::consts::DLL_SUFFIX
    } else {
        ".a"
    };
    let name = format!("libnumkit_capi{suffix}");
    let mut path = env::current_exe().unwrap().with_file_name(&name);
    if !path.is_file() {
        path = documented().join(name);
    }
    assert!(path.is_file(), "missing test library: {}", path.display());
    path
}

/// Newer versions of Cargo give each crate its own output directory and do
/// not tell the test where the libraries are. Ask Cargo to copy them to the
/// documented path. Repeat --target and --target-dir, which a nested build
/// would otherwise lose. The unchanged crates are not compiled again.
fn documented() -> &'static Path {
    static DIRECTORY: OnceLock<PathBuf> = OnceLock::new();
    DIRECTORY.get_or_init(|| {
        let release = !cfg!(debug_assertions);
        let mut command = Command::new(env!("CARGO"));
        command
            .current_dir(env!("CARGO_MANIFEST_DIR"))
            .args(["build", "--locked", "--lib"])
            .args((!cfg!(feature = "decimal")).then_some("--no-default-features"))
            .args(release.then_some("--release"));
        // With --target the output is one level down, named after the
        // target. Check the name with rustc. Cargo's optional compiler
        // cache may be absent even at the root of a native target dir.
        let output = Path::new(env!("CARGO_TARGET_TMPDIR")).parent().unwrap();
        let mut top = output;
        let rustc = env::var_os("RUSTC").unwrap_or_else(|| "rustc".into());
        let targets = run(Command::new(rustc).args(["--print", "target-list"]));
        if let Some(name) = output.file_name()
            && targets.lines().any(|target| name == target)
        {
            top = output.parent().unwrap();
            command.arg("--target").arg(name);
        }
        run(command.arg("--target-dir").arg(top));
        output.join(if release { "release" } else { "debug" })
    })
}

/// Compile a source file against each library, run it and return the output.
fn check(source: &Path, standards: &[&str], args: &[&str]) -> String {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut output = String::new();
    for standard in standards {
        let cxx = standard.starts_with("c++");
        let (variable, default) = if cxx { ("CXX", "c++") } else { ("CC", "cc") };
        let compiler = env::var(variable).unwrap_or(default.into());
        for shared in [false, true] {
            let stem = source.file_stem().unwrap().to_str().unwrap();
            let program =
                Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("{stem}-{standard}-{shared}"));
            let mut command = Command::new(&compiler);
            command.arg(format!("-std={standard}")).args(WARNINGS);
            if cfg!(feature = "decimal") {
                command.arg("-DWITH_HANDLES");
            }
            if !cxx {
                command.arg("-Wstrict-prototypes");
            }
            command
                .args(words("CFLAGS"))
                .args(["-x", if cxx { "c++" } else { "c" }])
                .arg("-I")
                .arg(root.join("include"))
                .arg(source);
            // Select the exact artifact even if a search path contains an
            // older build. Pass the path as one argument, including commas.
            let artifact = library(shared);
            command.args(["-x", "none"]).arg(&artifact);
            if shared {
                command
                    .args(["-Xlinker", "-rpath", "-Xlinker"])
                    .arg(artifact.parent().unwrap());
            }
            run(command
                .args(["-lpthread", "-ldl", "-lm", "-o"])
                .arg(&program));

            let runner = words("NUMKIT_CAPI_RUNNER");
            let mut command = match runner.split_first() {
                Some((first, rest)) => {
                    let mut command = Command::new(first);
                    command.args(rest).arg(&program);
                    command
                }
                None => Command::new(&program),
            };
            output = run(command.current_dir(root.join("tests/c")).args(args));
        }
    }
    output
}

/// A file with the C tests.
fn source(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/c")
        .join(name)
}

#[test]
fn layouts_constants_and_pointers() {
    check(&source("abi.c"), &["c11", "c2x", "c++17"], &[]);
}

#[test]
fn floating_point() {
    check(
        &source("bid.c"),
        &["c99", "c++17"],
        &["bid.txt", "elementary.txt"],
    );
}

#[test]
fn fractions() {
    check(&source("rational.c"), &["c99", "c++17"], &[]);
}

#[test]
fn fixed_point() {
    check(&source("scaled.c"), &["c99", "c++17"], &["scaled.txt"]);
}

#[cfg(feature = "decimal")]
#[test]
fn arbitrary_precision() {
    check(&source("decimal.c"), &["c99", "c++17"], &["decimal.txt"]);
}

/// The readme shows a program and what it prints.
#[test]
fn readme_example() {
    let readme = include_str!("../README.md");
    let block = |language: &str| {
        let (_, rest) = readme.split_once(&format!("```{language}\n")).unwrap();
        rest.split_once("```").unwrap().0
    };
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("example.c");
    std::fs::write(&path, block("c")).unwrap();
    assert_eq!(check(&path, &["c99", "c++17"], &[]), block("text"));
}

/// The shared library exports what the header declares and nothing else.
#[cfg(target_os = "linux")]
#[test]
fn exported_symbols() {
    use std::collections::BTreeSet;

    let library = library(true);
    let symbols = run(Command::new("nm")
        .args(["-D", "--defined-only"])
        .arg(library));
    let exported: BTreeSet<_> = symbols
        .lines()
        .filter_map(|line| line.split_whitespace().last())
        .collect();
    let header = include_str!("../include/numkit.h");
    let declared: BTreeSet<_> = header
        .lines()
        .filter(|line| !line.starts_with([' ', '/', '#']))
        .filter_map(|line| line.split_once('(')?.0.split([' ', '*']).next_back())
        .collect();
    // One header describes the full library, including the optional handles.
    #[cfg(not(feature = "decimal"))]
    let declared: BTreeSet<_> = declared
        .into_iter()
        .filter(|name| {
            !name.starts_with("numkit_decimal_") && !name.starts_with("numkit_rational_")
        })
        .collect();
    assert!(!declared.is_empty());
    assert_eq!(exported, declared);
}
