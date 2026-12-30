//! Certified arbitrary-base logarithms against exact ratios and directed MPFR vectors.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal as D, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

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

#[test]
fn directed_mpfr() -> Test {
    let mut count = 0;
    for row in include_str!("log_base.txt").lines() {
        let mut fields = row.split_whitespace();
        let p = fields.next().unwrap().parse()?;
        let [x, b, lo, hi] = [(); 4].map(|_| fields.next().unwrap().parse::<D>().unwrap());
        let choices = fields.next().unwrap();
        assert_eq!(choices.len(), 10);
        for (mode, choice) in MODES.into_iter().zip(choices.bytes()) {
            let expected = match choice {
                b'L' => &lo,
                b'U' => &hi,
                _ => panic!("invalid reference"),
            };
            let mut c = Context::new(p)?.with_rounding(mode);
            let actual = c.log_base_certified(&x, &b);
            assert!(
                actual.total_cmp(expected).is_eq(),
                "{x} {b} {mode:?} {actual} {expected}"
            );
            assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
            count += 1;
        }
    }
    assert_eq!(count, 1000);
    Ok(())
}

#[test]
fn rational_classification_and_ties() -> Test {
    for (x, b, n, d) in [
        ("2", "8", 1, 3),
        ("10", "100", 1, 2),
        ("2", "0.25", -1, 2),
        ("0.04", "5", -2, 1),
        ("0.625", "0.390625", 1, 2),
        ("12.2500", "3.500", 2, 1),
        ("27", "6561", 3, 8),
        ("32", "16", 5, 4),
        ("0.00032", "0.0016", 5, 4),
        ("1e999999999999999996", "1e-333333333333333332", -3, 1),
    ] {
        let (x, b) = (x.parse::<D>()?, b.parse::<D>()?);
        for mode in MODES {
            for p in [1, 2, 80] {
                let mut c = Context::new(p)?.with_rounding(mode);
                let mut want = c;
                let expected = want.div(&D::from(n), &D::from(d));
                let actual = c.log_base_certified(&x, &b);
                assert_eq!(actual, expected, "{x} {b} {mode:?}");
                assert_eq!(c.status(), want.status(), "{x} {b} {mode:?}");
            }
        }
    }
    let mut c = Context::UNLIMITED;
    assert_eq!(
        c.log_base_certified(&D::from(3), &D::from(81)),
        D::new(25, 2)
    );
    assert_eq!(c.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn domain_and_exhaustion() -> Test {
    let mut c = Context::new(12)?.with_traps(Status::INSUFFICIENT_STORAGE);
    let two = D::from(2);
    let half = D::new(5, 1);
    for b in [D::ZERO, D::ONE, D::from(-1), D::INFINITY, D::NEG_INFINITY] {
        assert!(c.log_base_certified(&D::ONE, &b).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    assert_eq!(c.log_base_certified(&D::ONE, &half).to_string(), "-0");
    assert_eq!(c.log_base_certified(&D::INFINITY, &half), D::NEG_INFINITY);
    assert_eq!(c.log_base_certified(&"-0".parse()?, &half), D::INFINITY);
    assert_eq!(c.log_base_certified(&D::ZERO, &two), D::NEG_INFINITY);
    assert_eq!(c.status(), Status::EMPTY);
    assert!(c.log_base_certified(&D::NEG_INFINITY, &two).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert_eq!(
        c.log_base_certified(&D::ONE, &"sNaN42".parse()?)
            .to_string(),
        "NaN42"
    );
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    let near = format!("1.{}1", "0".repeat(149)).parse::<D>()?;
    for (x, b) in [(&near, &two), (&two, &near)] {
        assert!(c.log_base_certified(x, b).is_finite());
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    let long = format!("1.{}1", "0".repeat(4095)).parse::<D>()?;
    assert_eq!(c.log_base_certified(&long, &long), D::ONE);
    // ln(1 + 10^-4096) differs from 10^-4096 only past 4,000 digits.
    assert_eq!(
        c.log_base_certified(&long, &two).to_string(),
        "1.44269504089E-4096"
    );
    Ok(())
}

#[test]
fn extreme_results_have_only_final_flags() -> Test {
    let mut c = Context::new(5)?.with_exponents(-2, 2)?;
    let x = D::from(2);
    let near = "1.00000000001".parse::<D>()?;
    assert_eq!(c.log_base_certified(&x, &near), D::INFINITY);
    assert_eq!(
        c.status(),
        Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
    );
    assert_eq!(c.log_base_certified(&near, &x), D::ZERO);
    assert!(
        c.status()
            .contains(Status::UNDERFLOW | Status::SUBNORMAL | Status::OVERFLOW)
    );
    Ok(())
}

#[test]
fn clamp_and_exact_output_policy() -> Test {
    let mut c = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    let two = D::from(2);
    assert_eq!(c.log_base_certified(&two, &two).to_string(), "1.00");
    assert_eq!(c.clear_status(), Status::CLAMPED);
    assert_eq!(
        c.log_base_certified(&D::ONE, &D::new(5, 1)).to_string(),
        "-0.00"
    );
    assert_eq!(c.clear_status(), Status::CLAMPED);
    let mut exact = Context::UNLIMITED;
    let mut reference = exact;
    let expected = reference.div(&D::ONE, &D::from(3));
    let got = exact.log_base_certified(&two, &D::from(8));
    assert!(got.total_cmp(&expected).is_eq());
    assert_eq!(exact.clear_status(), reference.status());
    assert!(exact.log_base_certified(&two, &D::from(3)).is_nan());
    assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn classify_tenths_by_exact_power_identities() -> Test {
    // Among 0.1 through 5.0 each prime has exponent in [-1, 4]. If
    // log_b(x) = n/d is rational, a prime dividing b's numerator or
    // denominator shows that |n| and d in lowest terms are at most four.
    // Check x^d = b^n by clearing powers of ten, without factoring.
    for a in 1_i128..=50 {
        for b in (1_i128..=50).filter(|&b| b != 10) {
            let x = D::new(a, 1);
            let base = D::new(b, 1);
            let mut cx = Context::new(7)?;
            let z = cx.log_base_certified(&x, &base);
            let ratio = (1..=4).find_map(|d| {
                (0..=4).find_map(|n| {
                    if a.pow(d) * 10_i128.pow(n) == b.pow(n) * 10_i128.pow(d) {
                        Some((D::from(n), D::from(d)))
                    } else if a.pow(d) * b.pow(n) == 10_i128.pow(n + d) {
                        Some((-D::from(n), D::from(d)))
                    } else {
                        None
                    }
                })
            });
            if let Some((n, d)) = ratio {
                let mut expected = Context::new(7)?;
                assert_eq!(z, expected.div(&n, &d), "{x} {base}");
                assert_eq!(cx.status(), expected.status(), "{x} {base}");
            } else {
                assert!(z.is_finite(), "{x} {base} → {z}");
                assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED, "{x} {base}");
            }
        }
    }
    Ok(())
}

#[test]
fn arbitrary_base_respects_the_destination() -> Test {
    let mut cx = Context::new(3)?.with_rounding(Rounding::Ceiling);
    assert_eq!(cx.log_base(&D::from(2), &D::from(10)), D::new(302, 3));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    // GDA log10 itself rounds to nearest even.
    assert_eq!(cx.log10(&D::from(2)), D::new(301, 3));

    let mut clamp = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    assert_eq!(clamp.log_base(&D::from(2), &D::from(2)).to_string(), "1.00");
    assert_eq!(clamp.clear_status(), Status::CLAMPED);
    assert_eq!(clamp.log_base(&D::ONE, &D::new(5, 1)).to_string(), "-0.00");
    assert_eq!(clamp.status(), Status::CLAMPED);
    Ok(())
}
