//! Replay offline reports. Preflight every answer before emitting any timings.

// Use the same code as the command-line examples, without calling their entry points.
#[allow(dead_code, unused_imports)]
#[path = "../../crates/numkit/examples/treasury_bills.rs"]
mod bills;
#[allow(dead_code, unused_imports)]
#[path = "../../crates/numkit/examples/clock_drift.rs"]
mod clock;
#[allow(dead_code, unused_imports)]
#[path = "../../crates/numkit/examples/fx_close.rs"]
mod fx;
#[allow(dead_code, unused_imports)]
#[path = "../../crates/numkit/examples/usage_invoice.rs"]
mod usage;

use numkit::{Fixed64, Fixed128, Rounding, Scaled256, read_cbor_decimal, write_cbor_decimal};

use super::measure;

// ECB quotes are foreign units per EUR. Divide once, directly to cents.
fn line64((amount, rate): (&str, &str)) -> (i128, String) {
    let amount = Fixed64::<4>::parse_exact(amount).unwrap();
    let rate = Fixed64::<6>::parse_exact(rate).unwrap();
    let euros: Fixed64<2> = amount.checked_div_to(rate, Rounding::HalfEven).unwrap();
    (euros.raw().into(), format!("{euros:.2}"))
}

fn line128((amount, rate): (&str, &str)) -> (i128, String) {
    let amount = Fixed128::<4>::parse_exact(amount).unwrap();
    let rate = Fixed128::<6>::parse_exact(rate).unwrap();
    let euros: Fixed128<2> = amount.checked_div_to(rate, Rounding::HalfEven).unwrap();
    (euros.raw(), format!("{euros:.2}"))
}

// Inputs are ten-thousandths of a foreign unit and millionths of a unit
// per euro. Round their exact quotient to the nearest even cent.
fn cents(amount: i128, rate: i128) -> i128 {
    let n = amount.abs() * 10_000;
    let q = n / rate;
    let twice = 2 * (n % rate);
    let increment = twice > rate || (twice == rate && q % 2 != 0);
    amount.signum() * (q + i128::from(increment))
}

fn check_line(input: (&str, &str), expected: i128) {
    let sign = if expected < 0 { "-" } else { "" };
    let n = expected.abs();
    let text = format!("{sign}{}.{:02}", n / 100, n % 100);
    let reference = (expected, text);
    assert_eq!(line64(input), reference, "{input:?}");
    assert_eq!(line128(input), reference, "{input:?}");
}

pub(crate) fn run(wide_first: bool) -> Result<(), Box<dyn std::error::Error>> {
    let date = "2025-12-31".parse()?;
    assert_eq!(
        bills::audit(bills::SAMPLE)?,
        "matched\tsimple_yield\tquadratic_yield\n336\t323\t13\n"
    );
    assert_eq!(
        fx::close(fx::RATES, fx::LEDGER, date)?,
        include_str!("../../crates/numkit/examples/data/close.tsv")
    );
    assert_eq!(
        usage::invoice(usage::SAMPLE)?,
        include_str!("../../crates/numkit/examples/data/invoice.tsv")
    );
    assert_eq!(
        clock::report(clock::SAMPLE)?,
        include_str!("../../crates/numkit/examples/data/drift.tsv")
    );
    let rows = bills::SAMPLE
        .lines()
        .skip(1)
        .map(bills::parse_row)
        .collect::<Result<Vec<_>, _>>()?;
    assert_eq!(rows.iter().filter(|b| b.days == 183).count(), 3);
    let quotes = fx::RATES
        .lines()
        .skip(1)
        .flat_map(|line| line.split(',').skip(1).take(3))
        .collect::<Vec<_>>();
    assert_eq!(quotes.len(), 63);
    // Construct independent scaled integers directly from the ECB fields.
    let mut values = Vec::new();
    let mut messages = Vec::new();
    let mut lines = Vec::new();
    for &text in &quotes {
        let (whole, frac) = text.split_once('.').unwrap_or((text, ""));
        let raw = format!("{whole}{frac}").parse::<i64>()? * 10i64.pow(6 - frac.len() as u32);
        for (amount, units) in [
            ("12345.6789", 123_456_789),
            ("-18.20", -182_000),
            ("9000000", 90_000_000_000),
            ("0", 0),
        ] {
            let input = (amount, text);
            check_line(input, cents(units, raw.into()));
            lines.push(input);
        }
        let x = Fixed64::<6>::from_raw(raw);
        assert_eq!(Fixed64::<6>::parse_exact(text)?, x);
        let mut bytes = [0u8; 42];
        let n = write_cbor_decimal(&x, &mut bytes)?.len();
        let mut reference = vec![0xc4, 0x82, 0x25, 0x1a];
        reference.extend_from_slice(&u32::try_from(raw)?.to_be_bytes());
        assert_eq!(bytes[..n], reference);
        assert_eq!(
            read_cbor_decimal(&reference)?,
            Scaled256::from_i128(raw.into(), 6)
        );
        values.push(x);
        messages.push(reference);
    }
    // An artificial rate of two gives ties on both sides of zero,
    // including a negative half cent that rounds to unsigned zero.
    for (amount, expected) in [("0.01", 0), ("-0.01", 0), ("0.03", 2), ("-0.03", -2)] {
        let input = (amount, "2");
        check_line(input, expected);
        lines.push(input);
    }
    assert_eq!(lines.len(), 256);
    let fields = messages.iter().map(Vec::as_slice).collect::<Vec<_>>();
    measure("bill-quote", &rows, 4, |b| {
        bills::quote(b.days, b.year, b.discount).unwrap()
    });
    measure("bill-audit", &[bills::SAMPLE], 4, |s| {
        bills::audit(s).unwrap()
    });
    measure(
        "fx-close",
        &[(fx::RATES, fx::LEDGER)],
        128,
        |(rates, ledger)| fx::close(rates, ledger, date).unwrap(),
    );
    measure("usage-invoice", &[usage::SAMPLE], 256, |s| {
        usage::invoice(s).unwrap()
    });
    measure("clock-fit", &[clock::SAMPLE], 64, |s| {
        clock::report(s).unwrap()
    });
    let narrow = || measure("fx-line-fixed64", &lines, 128, line64);
    let wide = || measure("fx-line-fixed128", &lines, 128, line128);
    if wide_first {
        wide();
        narrow();
    } else {
        narrow();
        wide();
    }
    measure("ecb-parse", &quotes, 512, |s| {
        Fixed64::<6>::parse_exact(s).unwrap()
    });
    measure("ecb-cbor-write", &values, 512, |x| {
        let mut bytes = [0; 42];
        let n = write_cbor_decimal(&x, &mut bytes).unwrap().len();
        (bytes, n)
    });
    measure("ecb-cbor-read", &fields, 512, |s| {
        read_cbor_decimal(s).unwrap()
    });
    Ok(())
}
