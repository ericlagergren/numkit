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

use numkit::{Fixed64, Scaled256, read_cbor_decimal, write_cbor_decimal};

use super::measure;

pub(crate) fn run() -> Result<(), Box<dyn std::error::Error>> {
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
    for &text in &quotes {
        let (whole, frac) = text.split_once('.').unwrap_or((text, ""));
        let raw = format!("{whole}{frac}").parse::<i64>()? * 10i64.pow(6 - frac.len() as u32);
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
