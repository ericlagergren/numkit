//! Independent directed MPFR witnesses and libmpdec projections.

use super::{burst, recurrence};
use crate::{Context, Decimal, Rounding, Status};

/// A forced enclosure algorithm.
type Kernel = fn(&Decimal, usize, bool) -> Option<(Decimal, Decimal)>;
/// Fallible fixture parsing.
type Test = Result<(), Box<dyn std::error::Error>>;

/// Both sides of the dispatch.
const KERNELS: [(&str, Kernel); 2] = [("bit burst", burst::bounds), ("recurrence", recurrence)];

/// Order used by tools/transcendental.py.
const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Down,
    Rounding::Up,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
];

/// Restore compact digit runs in the large midpoint regression.
fn expand(mut field: &str) -> Result<String, Box<dyn std::error::Error>> {
    let mut expanded = String::new();
    while let Some((before, run)) = field.split_once('{') {
        let (count, after) = run.split_once('}').ok_or("missing run terminator")?;
        let (prefix, digit) = before
            .split_at_checked(before.len().saturating_sub(1))
            .ok_or("invalid digit run")?;
        let digit = digit.chars().next().ok_or("missing repeated digit")?;
        expanded.push_str(prefix);
        expanded.extend(core::iter::repeat_n(digit, count.parse()?));
        field = after;
    }
    expanded.push_str(field);
    Ok(expanded)
}

#[test]
fn directed_mpfr() -> Test {
    let mut count = 0;
    for line in include_str!("burst_vectors.txt").lines() {
        let mut fields = line.split_ascii_whitespace();
        let p = fields.next().ok_or("missing precision")?.parse()?;
        let emin = fields.next().ok_or("missing emin")?.parse()?;
        let emax = fields.next().ok_or("missing emax")?.parse()?;
        let clamp = match fields.next() {
            Some("0") => false,
            Some("1") => true,
            _ => return Err("invalid clamp".into()),
        };
        let w = fields.next().ok_or("missing work precision")?.parse()?;
        let x: Decimal = expand(fields.next().ok_or("missing input")?)?.parse()?;
        let mpfr_lo: Decimal = expand(fields.next().ok_or("missing lower bound")?)?.parse()?;
        let mpfr_hi: Decimal = expand(fields.next().ok_or("missing upper bound")?)?.parse()?;
        assert!(mpfr_lo < mpfr_hi);
        let magnitude = x.abs();
        for (name, kernel) in KERNELS {
            let (lo, hi) = kernel(&magnitude, w, x.neg).ok_or("missing kernel enclosure")?;
            assert!(lo <= mpfr_lo, "{name} lower bound for {x} at {w}");
            assert!(mpfr_hi <= hi, "{name} upper bound for {x} at {w}");
        }

        let cx = Context::new(p)?
            .with_exponents(emin, emax)?
            .with_clamp(clamp);
        // Group modes with identical projections to keep high-precision rows compact.
        let mut covered = 0;
        for field in fields {
            let (mask, projection) = field.split_once(':').ok_or("missing rounding mask")?;
            let mask: u16 = mask.parse()?;
            let (number, flags) = projection
                .split_once(':')
                .ok_or("missing result and status")?;
            let want: Decimal = expand(number)?.parse()?;
            let flags = Status(flags.parse()?);
            assert_eq!(covered & mask, 0);
            covered |= mask;
            for (i, mode) in MODES.into_iter().enumerate() {
                if mask & (1 << i) == 0 {
                    continue;
                }
                for (name, kernel) in KERNELS {
                    let mut cx = cx.with_rounding(mode);
                    let got = cx.exp_certified_using(&x, Context::MAX_PRECISION, kernel);
                    assert!(
                        got.total_cmp(&want).is_eq(),
                        "{name}, x={x}, p={p}, {mode:?}: {got} != {want}"
                    );
                    assert_eq!(cx.status(), flags, "{name}, x={x}, p={p}, {mode:?}");
                }
                count += 1;
            }
        }
        assert_eq!(covered, (1 << MODES.len()) - 1);
    }
    assert_eq!(count, 420);
    Ok(())
}

/// Model an enclosure attempt that cannot provision its workspace.
const fn refuse(_: &Decimal, _: usize, _: bool) -> Option<(Decimal, Decimal)> {
    None
}

#[test]
fn exact_and_extreme_inputs_precede_the_kernel() -> Test {
    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    for x in [Decimal::ZERO, -Decimal::ZERO] {
        let got = cx.exp_certified_using(&x, 4, refuse);
        assert_eq!(got.to_string(), "1.00");
        assert_eq!(cx.clear_status(), Status::CLAMPED);
    }
    let huge: Decimal = "1e999999999999999999".parse()?;
    assert_eq!(cx.exp_certified_using(&huge, 4, refuse), Decimal::INFINITY);
    assert_eq!(
        cx.clear_status(),
        Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
    );
    let zero = cx.exp_certified_using(&-huge, 4, refuse);
    assert_eq!(zero.to_string(), "0.0000");
    assert_eq!(
        cx.clear_status(),
        Status::UNDERFLOW | Status::SUBNORMAL | Status::CLAMPED | Status::INEXACT | Status::ROUNDED
    );
    let tiny: Decimal = "1e-999999999999999999".parse()?;
    cx.rounding = Rounding::Ceiling;
    assert_eq!(
        cx.exp_certified_using(&tiny, 4, refuse).to_string(),
        "1.001"
    );
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    cx.rounding = Rounding::Floor;
    assert_eq!(
        cx.exp_certified_using(&-tiny, 4, refuse).to_string(),
        "0.9999"
    );
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn undecided_enclosure_preserves_sticky_status() -> Test {
    let mut cx = Context::new(10)?.with_traps(Status::INSUFFICIENT_STORAGE);
    cx.raise(Status::CLAMPED);
    assert!(cx.exp_certified_using(&Decimal::ONE, 40, refuse).is_nan());
    assert_eq!(cx.check(), Err(Status::INSUFFICIENT_STORAGE));
    assert_eq!(cx.status(), Status::CLAMPED | Status::INSUFFICIENT_STORAGE);
    let x = "5e-50001".parse()?;
    for (_, kernel) in KERNELS {
        let mut cx = Context::new(50_001)?;
        assert!(cx.exp_certified_using(&x, 50_030, kernel).is_nan());
        assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn dispatch_by_working_places() -> Test {
    let x = Decimal::new(7, 1);
    for (w, expected) in [
        (1023, recurrence as Kernel),
        (1024, burst::bounds),
        (1025, burst::bounds),
    ] {
        for negative in [false, true] {
            let selected = super::signed_bounds(&x, w, negative).ok_or("dispatch")?;
            let forced = expected(&x, w, negative).ok_or("forced")?;
            assert!(selected.0.total_cmp(&forced.0).is_eq());
            assert!(selected.1.total_cmp(&forced.1).is_eq());
        }
    }
    Ok(())
}
