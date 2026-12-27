use super::{Compact64, ConversionError, Rounding, Scaled96, Scaled128, Value, Wide};

/// At the first candidate the magnitude fits u128 but exceeds the signed
/// limit. Compare the retry with one rounding of the original input. Two
/// hundred suffixes exercise every discarded pair at both quotient parities.
#[test]
fn retry_from_original() {
    fn check(
        base: i128,
        min: i32,
        max: i32,
        fit: impl Fn(Value, Option<Rounding>) -> Result<(i128, i32), ConversionError>,
    ) {
        for s in [min, min + 1, 0, max] {
            for suffix in 0..200 {
                let m = Wide::from(base) * Wide::from(100) + Wide::from(suffix);
                let q = base + suffix / 100;
                let rem = suffix % 100;
                for (neg, sign) in [(false, 1), (true, -1)] {
                    for tail in [false, true] {
                        let v = Value {
                            neg,
                            m,
                            e: -i64::from(s) - 1,
                            tail,
                        };
                        let up = rem > 50 || (rem == 50 && (tail || q % 2 == 1));
                        let rounded = if s == min {
                            Err(ConversionError::Range)
                        } else {
                            Ok((sign * (q + i128::from(up)), s - 1))
                        };
                        assert_eq!(fit(v, Some(Rounding::HalfEven)), rounded, "{v:?}");

                        // Losing a digit at the first cut takes precedence
                        // over signed overflow. A second cut requires room.
                        let exact = if tail || rem % 10 != 0 {
                            Err(ConversionError::Inexact)
                        } else if s == min {
                            Err(ConversionError::Range)
                        } else if rem != 0 {
                            Err(ConversionError::Inexact)
                        } else {
                            Ok((sign * q, s - 1))
                        };
                        assert_eq!(fit(v, None), exact, "{v:?}");
                    }
                }
            }
        }
    }
    check(4 * 10i128.pow(15), -128, 127, |v, r| {
        Compact64::fit(v, r).map(|z| (z.raw(), z.scale()))
    });
    check(4 * 10i128.pow(27), i32::MIN, i32::MAX, |v, r| {
        Scaled96::fit(v, r).map(|z| (z.raw(), z.scale()))
    });
    check(2 * 10i128.pow(37), i32::MIN, i32::MAX, |v, r| {
        Scaled128::fit(v, r).map(|z| (z.raw(), z.scale()))
    });
}
