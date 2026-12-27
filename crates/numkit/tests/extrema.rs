//! IEEE 754-2019 extremum operations on every native word.
#![cfg(test)]

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, DecimalInterchange, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
    InterchangeContext, ParseError, Rounding, Status,
};

struct Operation<T> {
    name: &'static str,
    value: fn(T, T) -> T,
    flags: fn(T, T) -> (T, Status),
    context: fn(&mut InterchangeContext, T, T) -> T,
}

impl<T: DecimalInterchange + std::fmt::Display> Operation<T> {
    #[track_caller]
    fn check(&self, x: T, y: T, expected: T, status: Status) {
        let check_bits = |z: T| {
            assert_eq!(
                z.to_be_bytes().as_ref(),
                expected.to_be_bytes().as_ref(),
                "{}({x}, {y}) returned {z}, expected {expected}",
                self.name
            );
        };
        check_bits((self.value)(x, y));
        let (z, flags) = (self.flags)(x, y);
        check_bits(z);
        assert_eq!(flags, status, "{}({x}, {y})", self.name);
        let mut cx = InterchangeContext::new(Rounding::Floor);
        cx.traps = Status::INVALID_OPERATION;
        cx.raise(Status::INEXACT);
        check_bits((self.context)(&mut cx, x, y));
        assert_eq!(
            cx.check(),
            if status.contains(cx.traps) {
                Err(cx.traps)
            } else {
                Ok(())
            }
        );
        assert_eq!(cx.clear_status(), status | Status::INEXACT);
    }
}

// Numeric order, with a separate rank for absolute value. Ties go in
// total order, including cohorts of both signs of zero.
const VALUES: [(&str, u8); 20] = [
    ("-Infinity", 6),
    ("-1E90", 5),
    ("-10", 4),
    ("-2", 3),
    ("-2.0", 3),
    ("-1", 2),
    ("-1E-90", 1),
    ("-0E2", 0),
    ("-0", 0),
    ("-0.00", 0),
    ("0.00", 0),
    ("0", 0),
    ("0E2", 0),
    ("1E-90", 1),
    ("1", 2),
    ("2.0", 3),
    ("2", 3),
    ("10", 4),
    ("1E90", 5),
    ("Infinity", 6),
];

fn exercise<T: DecimalInterchange + std::fmt::Display>(
    ops: [Operation<T>; 8],
) -> Result<(), ParseError> {
    let parse = |s: &str| T::parse_round(s, Rounding::HalfEven).map(|v| v.0);
    let values = VALUES
        .into_iter()
        .map(|(s, rank)| Ok((parse(s)?, rank)))
        .collect::<Result<Vec<_>, ParseError>>()?;
    let payload = "9".repeat(T::DIGITS - 1);
    let signal = parse(&format!("-sNaN{payload}"))?;
    let quiet = parse(&format!("-NaN{payload}"))?;
    let other = parse("NaN42")?;
    let invalid = Status::INVALID_OPERATION;
    let tiny = T::MIN_POSITIVE_SUBNORMAL;
    let mut gda = InterchangeContext::default();
    for op in ops {
        let max = op.name.starts_with("max");
        let mag = op.name.contains("magnitude");
        let number = op.name.ends_with("number");
        let reference = match (max, mag) {
            (false, false) => InterchangeContext::min::<T>,
            (false, true) => InterchangeContext::min_mag,
            (true, false) => InterchangeContext::max,
            (true, true) => InterchangeContext::max_mag,
        };
        for (i, &(x, a)) in values.iter().enumerate() {
            for (j, &(y, b)) in values.iter().enumerate() {
                let order = if mag { (a, i).cmp(&(b, j)) } else { i.cmp(&j) };
                let expected = if max == order.is_gt() { x } else { y };
                op.check(x, y, expected, Status::EMPTY);
                assert!(reference(&mut gda, x, y).to_bits() == expected.to_bits());
            }
        }
        assert_eq!(gda.clear_status(), Status::EMPTY);
        for (nan, result, flags) in [(signal, quiet, invalid), (other, other, Status::EMPTY)] {
            for (x, y) in [(nan, T::MIN), (T::MIN, nan)] {
                op.check(x, y, if number { T::MIN } else { result }, flags);
                // GDA ignores a sole quiet NaN but propagates a signaling NaN.
                let expected = if flags == invalid { quiet } else { T::MIN };
                assert!(reference(&mut gda, x, y).to_bits() == expected.to_bits());
                assert_eq!(gda.clear_status(), flags);
            }
        }
        op.check(other, quiet, other, Status::EMPTY);
        op.check(quiet, other, quiet, Status::EMPTY);
        op.check(other, signal, quiet, invalid);
        op.check(signal, other, quiet, invalid);
        op.check(signal, T::SNAN, quiet, invalid);
        op.check(T::SNAN, signal, T::NAN, invalid);
        op.check(tiny, tiny, tiny, Status::SUBNORMAL);
        if number {
            op.check(tiny, signal, tiny, Status::SUBNORMAL | invalid);
        } else {
            op.check(tiny, signal, quiet, invalid);
        }
    }
    Ok(())
}

macro_rules! operation {
    ($ty:ty, $name:ident, $flags:ident) => {
        Operation {
            name: stringify!($name),
            value: <$ty>::$name,
            flags: <$ty>::$flags,
            context: InterchangeContext::$name,
        }
    };
}

macro_rules! words {
    ($($test:ident: $ty:ty),+) => {$(
        #[test]
        fn $test() -> Result<(), ParseError> {
            exercise([
                operation!($ty, minimum, minimum_with_status),
                operation!($ty, maximum, maximum_with_status),
                operation!($ty, minimum_number, minimum_number_with_status),
                operation!($ty, maximum_number, maximum_number_with_status),
                operation!($ty, minimum_magnitude, minimum_magnitude_with_status),
                operation!($ty, maximum_magnitude, maximum_magnitude_with_status),
                operation!($ty, minimum_magnitude_number, minimum_magnitude_number_with_status),
                operation!($ty, maximum_magnitude_number, maximum_magnitude_number_with_status),
            ])
        }
    )+};
}

words!(
    bid32: Bid32, bid64: Bid64, bid96: Bid96, bid128: Bid128, bid256: Bid256,
    dpd32: Dpd32, dpd64: Dpd64, dpd96: Dpd96, dpd128: Dpd128, dpd256: Dpd256
);

#[test]
fn canonical_at_compile_time() {
    const RAW: Dpd64 = Dpd64::from_bits(Dpd64::ZERO.to_bits() | 0x3ff);
    const VALUE: Dpd64 = RAW.maximum(Dpd64::ZERO);
    const RESULT: (Dpd64, Status) = RAW.minimum_number_with_status(Dpd64::SNAN);
    assert_ne!(RAW.to_bits(), RAW.canonical().to_bits());
    assert_eq!(VALUE.to_bits(), RAW.canonical().to_bits());
    assert_eq!(RESULT.0.to_bits(), RAW.canonical().to_bits());
    assert_eq!(RESULT.1, Status::INVALID_OPERATION);
}
