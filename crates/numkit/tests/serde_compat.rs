//! JSON and Postcard corpus shared by the ordinary fixture test and
//! the cross-revision driver in tools/serde-compat.py.
#![cfg(all(feature = "apd", feature = "apr", feature = "serde"))]

use core::{fmt::Write, str::Lines};

use numkit::{
    Ball, Bid32, Complex, Context, Decimal, Dpd64, Dual, Fixed32, Fixed64, Fixed256, Interval,
    QuadraticSurd, Rational, Rational32, Rounding, Scaled128, Status,
};
use serde::{Serialize, de::DeserializeOwned};

type Result<T> = core::result::Result<T, Box<dyn std::error::Error>>;

/// One TSV row per case, preserving JSON spelling and full Postcard framing.
struct Wire<'a> {
    input: Option<Lines<'a>>,
    output: String,
}

impl Wire<'_> {
    /// When a peer file is supplied, decode *its* payloads. Keep local
    /// encodings for a separate byte-for-byte check after the reads.
    fn row(&mut self, name: &str, json: String, raw: Vec<u8>) -> Result<(String, Vec<u8>)> {
        write!(self.output, "{name}\t{json}\t")?;
        for b in &raw {
            write!(self.output, "{b:02x}")?;
        }
        self.output.push('\n');
        let Some(lines) = &mut self.input else {
            return Ok((json, raw));
        };
        let line = lines.next().ok_or("missing fixture row")?;
        let (label, fields) = line.split_once('\t').ok_or("missing label")?;
        assert_eq!(name, label);
        let (text, hex) = fields.split_once('\t').ok_or("missing hex payload")?;
        if !hex.is_ascii() || !hex.len().is_multiple_of(2) {
            return Err("invalid fixture hex".into());
        }
        let bytes = (0..hex.len())
            .step_by(2)
            .map(|i| u8::from_str_radix(&hex[i..i + 2], 16))
            .collect::<core::result::Result<Vec<_>, _>>()?;
        Ok((text.to_owned(), bytes))
    }

    /// Text can normalize a redundant DPD declet. Require the binary
    /// reader to preserve the declet as well as the displayed value.
    fn pair<T: Serialize + DeserializeOwned>(&mut self, name: &str, value: T) -> Result<[T; 2]> {
        let (json, bytes) = self.row(
            name,
            serde_json::to_string(&value)?,
            postcard::to_allocvec(&value)?,
        )?;
        let text: T = serde_json::from_str(&json)?;
        let (binary, tail) = postcard::take_from_bytes::<T>(&bytes)?;
        assert!(tail.is_empty(), "{name}");
        assert_eq!(serde_json::to_string(&text)?, json, "{name}");
        assert_eq!(serde_json::to_string(&binary)?, json, "{name}");
        assert_eq!(postcard::to_allocvec(&binary)?, bytes, "{name}");
        Ok([text, binary])
    }

    /// Require the same wire round trips for cases without additional
    /// type-specific checks.
    fn value<T: Serialize + DeserializeOwned>(&mut self, name: &str, value: T) -> Result<()> {
        self.pair(name, value).map(|_| ())
    }

    /// Each rejection row contains an invalid input for each reader.
    fn reject<T: DeserializeOwned>(
        &mut self,
        name: &str,
        json: String,
        raw: Vec<u8>,
    ) -> Result<()> {
        let (json, bytes) = self.row(name, json, raw)?;
        assert!(serde_json::from_str::<T>(&json).is_err(), "{name}");
        assert!(postcard::from_bytes::<T>(&bytes).is_err(), "{name}");
        Ok(())
    }

    fn malformed<T: DeserializeOwned>(&mut self, name: &str, fields: impl Serialize) -> Result<()> {
        self.reject::<T>(
            name,
            serde_json::to_string(&fields)?,
            postcard::to_allocvec(&fields)?,
        )
    }
}

/// Check that restored settings still govern arithmetic and flags.
fn settings(w: &mut Wire<'_>) -> Result<()> {
    for mode in [
        Rounding::HalfEven,
        Rounding::HalfUp,
        Rounding::HalfDown,
        Rounding::Down,
        Rounding::Up,
        Rounding::Ceiling,
        Rounding::Floor,
        Rounding::ZeroFiveUp,
        Rounding::HalfCeiling,
        Rounding::HalfFloor,
    ] {
        assert_eq!(w.pair(&format!("mode-{mode:?}"), mode)?, [mode; 2]);
    }
    for (bit, flag) in [
        Status::CLAMPED,
        Status::CONVERSION_SYNTAX,
        Status::DIVISION_BY_ZERO,
        Status::DIVISION_IMPOSSIBLE,
        Status::DIVISION_UNDEFINED,
        Status::INEXACT,
        Status::INVALID_OPERATION,
        Status::OVERFLOW,
        Status::ROUNDED,
        Status::SUBNORMAL,
        Status::UNDERFLOW,
        Status::INSUFFICIENT_STORAGE,
        Status::INVALID_CONTEXT,
        Status::LOST_DIGITS,
    ]
    .into_iter()
    .enumerate()
    {
        assert_eq!(w.pair(&format!("flag-{bit}"), flag)?, [flag; 2]);
    }
    w.value("flags-all", Status::ALL)?;
    let mut cx = Context::new(3)?
        .with_exponents(-3, 4)?
        .with_clamp(true)
        .with_rounding(Rounding::Floor)
        .with_traps(Status::INEXACT);
    cx.raise(Status::CLAMPED);
    for mut copy in w.pair("context-v1", cx)? {
        assert_eq!(
            copy.div(&Decimal::ONE, &Decimal::from(3)),
            Decimal::new(333, 3)
        );
        assert_eq!(copy.check(), Err(Status::INEXACT));
        assert_eq!(
            copy.clear_status(),
            Status::CLAMPED | Status::INEXACT | Status::ROUNDED
        );
        assert_eq!(
            copy.round(&"1e4".parse::<Decimal>()?).to_string(),
            "1.00E+4"
        );
    }
    for mut copy in w.pair("unlimited-v1", Context::UNLIMITED)? {
        assert!(copy.div(&Decimal::ONE, &Decimal::from(3)).is_nan());
        assert_eq!(copy.status(), Status::INVALID_OPERATION);
    }

    for (name, version, traps, flags) in [
        ("bad-version", 2u8, 0u16, 0u16),
        ("bad-traps", 1, 0x4000, 0),
        ("bad-status", 1, 0, 0x8000),
    ] {
        w.malformed::<Context>(
            name,
            (
                version,
                3u32,
                -3i64,
                4i64,
                true,
                false,
                Rounding::Floor,
                traps,
                flags,
            ),
        )?;
    }
    w.reject::<Rounding>("bad-mode", r#""Nearest""#.into(), vec![10])?;
    Ok(())
}

/// Encode known values locally and read the optional partner corpus.
///
/// # Errors
/// Returns the decoding error if a valid peer record is unreadable.
///
/// # Panics
/// Asserts the expected round trips, field order and rejections.
pub fn exercise(peer: Option<&str>) -> Result<String> {
    let mut w = Wire {
        input: peer.map(str::lines),
        output: String::new(),
    };
    settings(&mut w)?;
    w.value("fixed-cents", Fixed64::<2>::from_raw(-1))?;
    w.value("fixed-exponent", Fixed32::<-128>::from_raw(1))?;
    w.value("fixed-wide", Fixed256::<37>::MIN)?;
    w.value("scaled", Scaled128::new(i128::MIN, 5))?;
    let z = "-0.000".parse::<Decimal>()?;
    w.value("decimal-zero", z.clone())?;
    w.value(
        "decimal-scale",
        "-123456789012345678901234567890123456789.0100".parse::<Decimal>()?,
    )?;
    w.value("decimal-diagnostic", "-sNaN674".parse::<Decimal>()?)?;
    w.value("bid-zero", -Bid32::ZERO)?;
    let raw = Dpd64::from_bits(Dpd64::ZERO.to_bits() | 0x3ff);
    let nan = "-sNaN456".parse::<Dpd64>()?;
    let [text, binary] = w.pair("dpd-declet", raw)?;
    assert_ne!(text.to_bits(), raw.to_bits());
    assert_eq!(binary.to_bits(), raw.to_bits());
    w.value("dpd-special", nan)?;
    w.value("complex", Complex::new(Bid32::ONE, -Bid32::ZERO))?;
    w.value("dual", Dual::new(raw, nan))?;
    w.value(
        "interval",
        Interval::new(z.clone(), "3.2500".parse::<Decimal>()?)?,
    )?;
    w.value("ball", Ball::new(Decimal::ONE, z)?)?;
    w.value("rational-small", Rational32::new(-256, 257)?)?;
    // A numerator wider than 126 bytes uses the extended count.
    let wide: Rational = format!("-1{}/3", "0".repeat(310)).parse()?;
    w.value("rational-count", wide)?;
    w.value(
        "surd",
        QuadraticSurd::new(Rational::new(1, 2)?, -Rational::ONE, Rational::new(2, 3)?)?,
    )?;

    w.malformed::<Interval<Bid32>>("reversed-interval", (Bid32::ONE, Bid32::ZERO))?;
    w.malformed::<Ball<Bid32>>("negative-radius", (Bid32::ONE, -Bid32::ONE))?;
    w.malformed::<QuadraticSurd>(
        "square-radical",
        (Rational::ONE, Rational::new(4, 9)?, false),
    )?;
    w.reject::<Rational32>(
        "negative-zero-rational",
        r#""2/0""#.into(),
        vec![2, 0x80, 1],
    )?;
    w.reject::<Rational>("bad-rational", r#""1/0""#.into(), vec![3, 1, 2, 4])?;
    w.reject::<Fixed64<2>>("bad-fixed", r#""NaN""#.into(), vec![1, 0x40])?;
    if let Some(mut lines) = w.input {
        assert_eq!(lines.next(), None, "unexpected fixture row");
    }
    Ok(w.output)
}

#[test]
fn historical_serde() -> Result<()> {
    let fixture = include_str!("serde_compat.tsv");
    assert_eq!(exercise(Some(fixture))?, fixture);
    Ok(())
}
