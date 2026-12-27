//! Time borrowed fields with the same exactness policy in both loops.
use std::hint::black_box;

use numkit::Fixed64;

#[path = "batch/measure.rs"]
mod measure;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    type T = Fixed64<2>;
    println!("operation,rows,median_ns_per_row");
    let fields = [
        "-4.75",
        "17",
        "000.100",
        "7.125e1",
        "0",
        "67e-2",
        "9230001.56",
    ];
    for n in [7, 1024, 65537] {
        let input: Vec<_> = fields.into_iter().cycle().take(n).collect();
        let mut out = vec![T::ZERO; n];
        let mut expected = out.clone();
        measure::run("scalar_parse_exact", n, || {
            for (field, slot) in black_box(&input).iter().zip(&mut expected) {
                *slot = T::parse_exact(field)?;
            }
            black_box(&expected);
            Ok(())
        })?;
        measure::run("batch_parse_exact", n, || {
            T::batch_parse_exact(black_box(&input), &mut out)?;
            black_box(&out);
            Ok(())
        })?;
        assert_eq!(out, expected);
        payments(n)?;
    }
    Ok(())
}

// Synthetic payment adjustments, including credits, whole amounts and
// zero-value retries. Use independent cents as the expected column.
fn payments(n: usize) -> Result<(), Box<dyn std::error::Error>> {
    use numkit::{ConversionError, batch::BatchError};
    type T = Fixed64<2>;
    let mut seed = 917203u64;
    let mut expected = Vec::with_capacity(n);
    let mut strings = Vec::with_capacity(n);
    for i in 0..n {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let mut cents = ((seed >> 16) % 10u64.pow(2 + (seed % 7) as u32)) as i64;
        if i % 7 == 0 {
            cents = -cents;
        }
        if i % 17 == 0 {
            cents = 0;
        }
        if i % 5 == 0 {
            cents -= cents % 100;
        }
        expected.push(T::from_raw(cents));
        let text = if cents % 100 == 0 {
            (cents / 100).to_string()
        } else {
            let sign = if cents < 0 { "-" } else { "" };
            format!("{sign}{}.{:02}", cents.abs() / 100, cents.abs() % 100)
        };
        strings.push(text);
    }
    let fields: Vec<_> = strings.iter().map(String::as_str).collect();
    let guard = T::MAX;
    for (name, bad) in [
        ("payments", None),
        ("payments_bad_first", Some(0)),
        ("payments_bad_middle", Some(n / 2)),
        ("payments_bad_last", Some(n - 1)),
    ] {
        let mut input = fields.clone();
        let mut out = vec![guard; n];
        let result = if let Some(index) = bad {
            input[index] = "1.2.3";
            Err(BatchError::Row {
                index,
                error: ConversionError::Invalid,
            })
        } else {
            Ok(())
        };
        let written = bad.unwrap_or(n);
        assert_eq!(T::batch_parse_exact(&input, &mut out), result);
        assert_eq!(out[..written], expected[..written]);
        assert!(out[written..].iter().all(|&x| x == guard));
        // Denominator counts visited rows, including the invalid field.
        let visited = bad.map_or(n, |index| index + 1);
        let label = format!("{name}_batch_{n}");
        measure::run(&label, visited, || {
            assert_eq!(T::batch_parse_exact(black_box(&input), &mut out), result);
            black_box(&out);
            Ok(())
        })?;
    }
    Ok(())
}
