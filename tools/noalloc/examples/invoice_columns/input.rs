//! Independent integer oracle and deliberately invalid null payloads.

use std::fmt::Write;

use super::Totals;

const QUOTES: &str = include_str!("../../../../crates/numkit/examples/data/ecb-dec-2025.csv");

#[derive(Clone, Copy, Debug)]
pub(super) enum Mask {
    Dense,
    Scattered,
    Clustered,
    Empty,
}

pub(super) struct Input {
    pub amounts: Vec<&'static str>,
    pub rates: Vec<&'static str>,
    pub valid: Vec<bool>,
}

pub(super) struct Reference {
    pub text: String,
    pub offsets: Vec<usize>,
    pub totals: Totals,
}

// Amounts in ten-thousandths, foreign units per euro in millionths.
// Round the signed ratio directly to cents, including both half-cent ties.
fn cents(amount: i128, quote: &str) -> i128 {
    let (a, b) = quote.split_once('.').unwrap_or((quote, ""));
    let rate = format!("{a}{b}").parse::<i128>().unwrap() * 10i128.pow(6 - b.len() as u32);
    let scaled = amount * 10_000;
    let q = scaled.div_euclid(rate);
    let twice = 2 * scaled.rem_euclid(rate);
    q + i128::from(twice > rate || twice == rate && q % 2 != 0)
}

pub(super) fn generate(n: usize, mask: Mask, original: bool) -> (Input, Reference) {
    let large = if original {
        ("9000000", 90_000_000_000)
    } else {
        ("90000", 900_000_000)
    };
    let mut lines = Vec::new();
    for rate in QUOTES
        .lines()
        .skip(1)
        .flat_map(|row| row.split(',').skip(1).take(3))
    {
        for (amount, raw) in [
            ("12345.6789", 123_456_789),
            ("-18.20", -182_000),
            large,
            ("0", 0),
        ] {
            lines.push((amount, rate, cents(raw, rate)));
        }
    }
    lines.extend([
        ("0.01", "2", 0),
        ("-0.01", "2", 0),
        ("0.03", "2", 2),
        ("-0.03", "2", -2),
    ]);
    assert_eq!(lines.len(), 256);

    let mut input = Input {
        amounts: Vec::with_capacity(n),
        rates: Vec::with_capacity(n),
        valid: Vec::with_capacity(n),
    };
    let mut output = Reference {
        text: String::new(),
        offsets: vec![0],
        totals: Totals::default(),
    };
    for i in 0..n {
        let valid = match mask {
            Mask::Dense => true,
            Mask::Scattered => i % 8 != 7,
            // The same number of nulls, in groups of 16 every 128 rows.
            Mask::Clustered => i % 128 >= 16 || i / 128 * 16 + i % 128 >= n / 8,
            Mask::Empty => false,
        };
        input.valid.push(valid);
        if valid {
            // Consume the same valid lines in both nullable layouts.
            let (amount, rate, euros) = lines[output.totals.count % lines.len()];
            input.amounts.push(amount);
            input.rates.push(rate);
            let m = euros.abs();
            let sign = if euros < 0 { "-" } else { "" };
            write!(output.text, "{sign}{}.{:02}", m / 100, m % 100).unwrap();
            output.totals.cents += euros;
            output.totals.count += 1;
        } else {
            let (amount, rate) = [("bad", "1"), ("1", "bad"), ("1", "0")][i % 3];
            input.amounts.push(amount);
            input.rates.push(rate);
        }
        output.offsets.push(output.text.len());
    }
    (input, output)
}
