//! Check the executable used by comparison/run.py on shared exact operations.
use std::process::Command;

#[test]
fn exact_samples() {
    for backend in ["numkit", "bigdecimal", "rust_decimal", "net", "fixed64"] {
        for (op, expected) in [("add", "125.95"), ("mul", "308.625"), ("div", "49.38")] {
            let run = Command::new(env!("CARGO_BIN_EXE_numkit-comparison"))
                .args([backend, op, "123.45", "2.50", "16"])
                .output()
                .unwrap();
            assert!(run.status.success(), "{backend} {op}: {:?}", run.stderr);
            let text = String::from_utf8(run.stdout).unwrap();
            let mut fields = text.split_whitespace();
            for field in ["operations", "nanoseconds"] {
                let n = fields.next().unwrap().parse::<u64>().unwrap();
                assert!(n > 0, "{backend} {op} {field}");
            }
            let value = fields.next().unwrap();
            assert_eq!(value.trim_end_matches('0'), expected, "{backend} {op}");
            assert!(fields.next().is_none());
        }
    }
}

#[test]
fn malformed_jobs_produce_no_measurements() {
    for args in [
        &["numkit", "div"][..],
        &["numkit", "bad", "1", "2", "16"],
        &["numkit", "mul", "1", "?", "16"],
        &["unknown", "add", "1", "2", "16"],
    ] {
        let run = Command::new(env!("CARGO_BIN_EXE_numkit-comparison"))
            .args(args)
            .output()
            .unwrap();
        assert!(!run.status.success());
        assert!(run.stdout.is_empty());
    }
}
