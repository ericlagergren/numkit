//! Matched MPFR values, per-operation flags and deferred traps.
#![cfg(test)]
#![cfg(feature = "alloc")]

use numkit::{
    Rounding::{Ceiling, Down, Floor, HalfEven, Up},
    Status,
    binary::{Context, Float},
};

fn evaluate(cx: &mut Context, op: &str, inputs: &[Float]) -> Float {
    match (op, inputs) {
        ("plus", [x]) => cx.round(x),
        ("sqrt", [x]) => cx.sqrt(x),
        ("add", [x, y]) => cx.add(x, y),
        ("sub", [x, y]) => cx.sub(x, y),
        ("mul", [x, y]) => cx.mul(x, y),
        ("div", [x, y]) => cx.div(x, y),
        ("fmod", [x, y]) => cx.rem(x, y),
        ("hypot", [x, y]) => cx.hypot(x, y),
        ("fma", [x, y, z]) => cx.fma(x, y, z),
        _ => panic!("bad {op} fixture"),
    }
}

// MPFR subnormalization flags an exact subnormal, and may skip
// underflow when the first rounding already reaches a normal result.
// Numkit tests tininess on the exact value and requires inexactness.
fn status(op: &str, tiny: bool, flags: &str) -> Status {
    let mut result = if tiny {
        Status::SUBNORMAL
    } else {
        Status::EMPTY
    };
    for flag in flags.chars() {
        result |= match flag {
            '-' => Status::EMPTY,
            'i' => Status::ROUNDED | Status::INEXACT,
            'o' => Status::OVERFLOW,
            'u' if tiny => Status::EMPTY,
            'v' if op == "div" => Status::INVALID_OPERATION | Status::DIVISION_UNDEFINED,
            'v' => Status::INVALID_OPERATION,
            'z' => Status::DIVISION_BY_ZERO,
            _ => panic!("bad {op} flags {flags}"),
        };
    }
    if tiny && result.contains(Status::INEXACT) {
        result |= Status::UNDERFLOW;
    }
    result
}

#[test]
fn values_flags_and_traps() -> Result<(), Box<dyn std::error::Error>> {
    let traps = Status::OVERFLOW | Status::UNDERFLOW | Status::INVALID_OPERATION;
    let (mut count, mut exact_tiny, mut carry) = (0, 0, 0);
    for row in include_str!("binary_mpfr.txt").lines() {
        let fields: Vec<_> = row.split_ascii_whitespace().collect();
        let &[p, emin, emax, op, tiny, ref fields @ ..] = fields.as_slice() else {
            panic!("missing fields in {row}");
        };
        let base = Context::new(p.parse()?)?
            .with_exponents(emin.parse()?, emax.parse()?)?
            .with_traps(traps);
        let modes = [HalfEven, Floor, Ceiling, Down, Up];
        let (args, results) = fields.split_at(fields.len() - modes.len());
        let inputs = args
            .iter()
            .map(|s| s.parse::<Float>())
            .collect::<Result<Vec<_>, _>>()?;
        for (mode, reference) in modes.into_iter().zip(results) {
            let mut cx = base.with_rounding(mode);
            let value = evaluate(&mut cx, op, &inputs);
            let (expected, flags) = reference.split_once(':').unwrap();
            let expected = expected.parse::<Float>()?;
            if expected.is_nan() {
                assert!(value.is_nan() && !value.is_signaling(), "{row}");
            } else {
                assert!(
                    value.total_cmp(&expected).is_eq(),
                    "{row} {mode:?} returned {value}"
                );
            }
            let raised = status(op, tiny == "1", flags);
            assert_eq!(cx.status(), raised, "{row} {mode:?}");
            if tiny == "1" && !flags.contains('i') {
                assert_eq!(flags, "u");
                assert!(cx.is_subnormal(&value));
                exact_tiny += 1;
            }
            if tiny == "1" && !flags.contains('u') {
                assert_eq!(flags, "i");
                assert_eq!(value.precision(), 1);
                assert_eq!(value.exponent(), base.exponents().0);
                carry += 1;
            }
            let trapped = raised & traps;
            let outcome = if trapped.is_empty() {
                Ok(())
            } else {
                Err(trapped)
            };
            assert_eq!(cx.check(), outcome);
            // A second operation adds a nontrapping flag without erasing
            // the result or trap of the first one.
            assert_eq!(cx.div(&Float::ONE, &Float::ZERO), Float::INFINITY);
            assert_eq!(cx.check(), outcome);
            assert_eq!(cx.clear_status(), raised | Status::DIVISION_BY_ZERO);
            assert_eq!(cx.check(), Ok(()));
            assert_eq!(cx.status(), Status::EMPTY);
            count += 1;
        }
    }
    assert_eq!((count, exact_tiny, carry), (975, 50, 30));
    Ok(())
}

/// MPFR polar results use the requested context. The complex methods
/// use the default 53-bit context and the nearest-even MPC references.
#[test]
fn polar_values_and_exact_roots() -> Result<(), Box<dyn std::error::Error>> {
    let (mut scalar, mut complex, mut roots) = (0, 0, 0);
    for row in include_str!("binary_mpc.txt").lines() {
        let fields: Vec<_> = row.split_ascii_whitespace().collect();
        let &[bits, x, y, re, im, ref pairs @ ..] = fields.as_slice() else {
            panic!("missing fields in {row}");
        };
        let z = numkit::Complex::new(x.parse::<Float>()?, y.parse::<Float>()?);
        let base = Context::new(bits.parse()?)?.with_traps(Status::INEXACT);
        if (re, im) != ("-", "-") {
            assert_eq!(base.precision(), 53);
            let w = z.try_sqrt()?;
            assert!(w.re.total_cmp(&re.parse()?).is_eq(), "{row}");
            assert!(w.im.total_cmp(&im.parse()?).is_eq(), "{row}");
            roots += 1;
        }
        let modes = [HalfEven, Floor, Ceiling, Down, Up];
        let (pairs, extra) = pairs.as_chunks::<2>();
        assert!(extra.is_empty());
        assert_eq!(pairs.len(), modes.len());
        for (mode, pair) in modes.into_iter().zip(pairs) {
            for (op, reference) in ["atan2", "hypot"].into_iter().zip(pair) {
                let (word, flags) = reference.split_once(':').unwrap();
                let want: Float = word.parse()?;
                let mut cx = base.with_rounding(mode);
                let value = if op == "atan2" {
                    cx.atan2(&z.im, &z.re)
                } else {
                    cx.hypot(&z.re, &z.im)
                };
                assert!(
                    value.total_cmp(&want).is_eq(),
                    "{op} {mode:?} returned {value} instead of {want} for {row}"
                );
                let raised = status(op, false, flags);
                let outcome = if raised.contains(Status::INEXACT) {
                    Err(Status::INEXACT)
                } else {
                    Ok(())
                };
                assert_eq!(cx.check(), outcome, "{op} {mode:?} {row}");
                assert_eq!(cx.clear_status(), raised, "{op} {mode:?} {row}");
                assert_eq!(cx.check(), Ok(()));
                scalar += 1;

                if base.precision() == 53 && mode == HalfEven {
                    let got = if op == "atan2" {
                        z.try_arg()?
                    } else {
                        z.try_abs()?
                    };
                    assert!(got.total_cmp(&want).is_eq(), "{op} {row}");
                    complex += 1;
                }
            }
        }
    }
    assert_eq!((scalar, complex, roots), (1560, 104, 16));
    Ok(())
}
