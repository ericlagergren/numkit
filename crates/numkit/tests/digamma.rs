//! Independent checks of the logarithmic derivative of gamma.
#![cfg(test)]
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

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

fn decimal(s: &str) -> Decimal {
    s.parse().unwrap()
}

#[test]
fn directed_mpfr() {
    let mut count = 0;
    for row in include_str!("digamma.txt").lines() {
        let mut fields = row.split_whitespace();
        let x = decimal(fields.next().unwrap());
        let reference = decimal(fields.next().unwrap());
        assert!(fields.next().is_none());
        for p in [7, 34, 100] {
            for mode in MODES {
                let mut cx = Context::new(p).unwrap().with_rounding(mode);
                let expected = cx.round(&reference);
                cx.clear_status();
                let result = cx.digamma(&x);
                assert_eq!(result, expected, "{x} {p} {mode:?}");
                assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
                count += 1;
            }
        }
    }
    assert_eq!(count, 720);
}

#[test]
fn poles_and_limits() {
    let mut cx = Context::new(8).unwrap();
    for x in [-Decimal::INFINITY, Decimal::from(-4), decimal("sNaN3")] {
        assert!(cx.digamma(&x).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    assert_eq!(cx.digamma(&Decimal::ZERO), -Decimal::INFINITY);
    assert_eq!(cx.digamma(&-Decimal::ZERO), Decimal::INFINITY);
    assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
    assert_eq!(cx.digamma(&Decimal::INFINITY), Decimal::INFINITY);
    assert_eq!(cx.digamma(&decimal("NaN37")).to_string(), "NaN37");
    assert_eq!(cx.clear_status(), Status::EMPTY);
    {
        let mut exact_or_large = Context::UNLIMITED;
        assert!(exact_or_large.digamma(&Decimal::ONE).is_nan());
        assert_eq!(exact_or_large.status(), Status::INSUFFICIENT_STORAGE);
    }
}

#[test]
fn asymptotic_side_at_zero() {
    let mut cx = Context::new(4).unwrap().with_rounding(Rounding::Floor);
    assert_eq!(cx.digamma(&decimal("1e-20000")), decimal("-1.001e20000"));
    assert_eq!(cx.digamma(&decimal("-1e-20000")), decimal("9.999e19999"));
    cx.traps = Status::INEXACT;
    assert_eq!(
        cx.checked(|c| c.digamma(&Decimal::ONE)),
        Err(Status::INEXACT)
    );
}

#[test]
fn exact_reciprocal_near_negative_pole() {
    let mut exact = Context::UNLIMITED;
    let mut cx = Context::new(4).unwrap().with_rounding(Rounding::Ceiling);
    let h = decimal("1e-30000");
    let left = exact.sub(&-Decimal::ONE, &h);
    let right = exact.add(&-Decimal::ONE, &h);
    assert_eq!(cx.digamma(&left), decimal("1.001e30000"));
    assert_eq!(cx.digamma(&right), decimal("-9.999e29999"));
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
}

#[test]
fn reciprocal_at_the_exponent_limit() {
    let mut cx = Context::new(34).unwrap();
    let rounded = Status::ROUNDED | Status::INEXACT;
    for x in ["-1e-1000000000000000100", "-3e-1000000000000000100"] {
        assert_eq!(cx.digamma(&decimal(x)), Decimal::INFINITY);
        assert_eq!(cx.clear_status(), rounded | Status::OVERFLOW);
    }

    // The negative Euler constant correction keeps the exact result
    // below the next decade even though the reciprocal alone overflows.
    let mut cx = Context::new(4).unwrap().with_rounding(Rounding::Floor);
    assert_eq!(
        cx.digamma(&decimal("-1e-1000000000000000000")),
        decimal("9.999e999999999999999999")
    );
    assert_eq!(cx.clear_status(), rounded);

    let a = decimal("1.000000000000000000000001e-1000000000000000000");
    cx.traps = Status::OVERFLOW;
    assert_eq!(cx.checked(|c| c.digamma(&a)), Err(Status::OVERFLOW));
    // Old overflow is sticky, but the opposite sign rounds inward.
    assert_eq!(
        cx.checked(|c| c.digamma(&-a)),
        Ok(decimal("9.999e999999999999999999"))
    );
    assert_eq!(cx.status(), rounded | Status::OVERFLOW);
}

#[test]
fn directed_pole_cutovers_and_subnormal_results() {
    let mut count = 0;
    for row in include_str!("digamma_poles.txt").lines() {
        let mut fields = row.split_whitespace();
        let p = fields.next().unwrap().parse().unwrap();
        let limit: i64 = fields.next().unwrap().parse().unwrap();
        let input = decimal(fields.next().unwrap());
        for mode in MODES {
            let (value, mask) = fields.next().unwrap().split_once(':').unwrap();
            let tiny = Status::SUBNORMAL | Status::UNDERFLOW;
            let flags = Status::INEXACT
                | Status::ROUNDED
                | match mask {
                    "288" => Status::EMPTY,
                    "416" => Status::OVERFLOW,
                    "1824" => tiny,
                    "1825" => tiny | Status::CLAMPED,
                    _ => panic!("unexpected reference flags {mask}"),
                };
            let mut cx = Context::new(p)
                .unwrap()
                .with_exponents(-limit, limit)
                .unwrap()
                .with_clamp(true)
                .with_rounding(mode);
            assert_eq!(cx.digamma(&input).to_string(), value, "{input} {mode:?}");
            assert_eq!(cx.status(), flags, "{input} {mode:?}");
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 320);
}

#[test]
fn sparse_reciprocal_at_the_overflow_boundary() {
    // Scale the magnitude down by 10^N. For u=10^-k, the reciprocal
    // 1/(1+u) lies between 1-u and 1-u/2. The correction is < 10^-N.
    // Even at p=17 this puts ψ strictly above the overflow midpoint
    // in magnitude, but strictly below the next decade.
    const N: i64 = 1_000_000_000_000_000_000;
    let inexact = Status::INEXACT | Status::ROUNDED;
    for p in [1, 4, 17] {
        let max = decimal(&format!("{}E{}", "9".repeat(p), N - p as i64));
        let mut cases = Vec::new();
        for k in [20, 24, 25, 26, 28, 40, 60, 100] {
            let a = decimal(&format!("1.{:0k$}E-{N}", 1));
            cases.extend([(a.clone(), false), (-a, false)]);
        }
        // At exactly 10^-N the negative correction puts only the
        // positive input above the boundary in magnitude. Just below
        // 10^-N both reciprocals are definitely outside the range.
        let a = decimal(&format!("1E-{N}"));
        let b = decimal(&format!("9.{}E-{}", "9".repeat(99), N + 1));
        cases.extend([
            (a.clone(), true),
            (-a, false),
            (b.clone(), true),
            (-b, true),
        ]);
        for (x, outside) in cases {
            let neg = !x.is_sign_negative();
            for mode in MODES {
                let carry = match mode {
                    Rounding::Down | Rounding::ZeroFiveUp => false,
                    Rounding::Floor => neg,
                    Rounding::Ceiling => !neg,
                    _ => true,
                };
                let magnitude = if carry {
                    Decimal::INFINITY
                } else {
                    max.clone()
                };
                let flags = if outside || carry {
                    inexact | Status::OVERFLOW
                } else {
                    inexact
                };
                let want = if neg { -magnitude } else { magnitude };
                for clamp in [false, true] {
                    let mut cx = Context::new(p)
                        .unwrap()
                        .with_clamp(clamp)
                        .with_rounding(mode);
                    assert_eq!(
                        cx.digamma(&x).to_string(),
                        want.to_string(),
                        "{x} {p} {mode:?}"
                    );
                    assert_eq!(cx.status(), flags, "{x} {p} {mode:?}");
                }
            }
        }
    }
}
