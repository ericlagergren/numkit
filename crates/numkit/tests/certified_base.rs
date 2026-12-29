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
                let actual = c.log_base_certified_with_limit(&x, &b, 0);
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
        assert!(c.log_base_certified_with_limit(x, b, 100).is_nan());
        assert_eq!(c.check(), Err(Status::INSUFFICIENT_STORAGE));
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        assert!(c.log_base_certified_with_limit(x, b, 200).is_finite());
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    let too_long = format!("1.{}1", "0".repeat(4095)).parse::<D>()?;
    assert!(c.log_base_certified(&too_long, &two).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert_eq!(c.log_base_certified(&too_long, &too_long), D::ONE);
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
            let z = cx.log_base_certified_with_limit(&x, &base, 0);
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
                assert!(z.is_nan(), "{x} {base} → {z}");
                assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE, "{x} {base}");
            }
        }
    }
    Ok(())
}

#[test]
fn common_power_at_coefficient_limit() -> Test {
    // 3^8584 has exactly 4,096 digits. Its exponent and the exponent
    // of the base approach the representational limits proportionally.
    let coefficient = numkit::BigUint::from(3u8).pow(8584);
    let mut c = Context::UNLIMITED;
    for sign in [-1, 1] {
        let e = sign * ((numkit::MAX_EXPONENT - 4096) / 8584);
        let x = format!("{coefficient}e{}", 8584 * e).parse::<D>()?;
        let b = format!("3e{e}").parse::<D>()?;
        assert_eq!(x.precision(), 4096);
        assert_eq!(c.log_base_certified_with_limit(&x, &b, 0), D::from(8584));
        assert_eq!(c.clear_status(), Status::EMPTY);
        let off = format!("{coefficient}e{}", 8584 * e + 1).parse::<D>()?;
        assert!(c.log_base_certified_with_limit(&off, &b, 0).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        let over = (&coefficient * 3u8).to_string().parse::<D>()?;
        assert_eq!(over.precision(), 4097);
        assert!(
            c.log_base_certified_with_limit(&over, &D::from(3), 0)
                .is_nan()
        );
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}
