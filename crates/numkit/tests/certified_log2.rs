//! Directed Decimal base-two logarithms against independent Arb bounds.
#![cfg(feature = "alloc")]

use numkit::{BigUint, Context, Decimal, Rounding, Status};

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
fn independent_bounds_and_flags() -> Test {
    let mut count = 0;
    for line in include_str!("certified_log2.txt").lines() {
        let [arg, lo, hi]: [&str; 3] = line
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "bad fixture")?;
        let x = if let Some(delta) = arg.strip_prefix("shift=") {
            let mut exact = Context::UNLIMITED;
            let value = exact.add(&Decimal::ONE, &delta.parse::<Decimal>()?);
            assert!(value.precision() > 4096);
            value
        } else {
            arg.parse()?
        };
        let lo: Decimal = lo.parse()?;
        let hi: Decimal = hi.parse()?;
        for mode in MODES {
            for mut c in [
                Context::new(34)?.with_rounding(mode),
                Context::new(128)?.with_rounding(mode),
                Context::new(4)?.with_exponents(-6, 6)?.with_rounding(mode),
            ] {
                let mut oracle = c;
                let expected = oracle.round(&lo);
                let flags = oracle.clear_status();
                assert!(expected.total_cmp(&oracle.round(&hi)).is_eq());
                assert_eq!(flags, oracle.status());
                let actual = c.log2_certified(&x);
                assert!(
                    expected.total_cmp(&actual).is_eq(),
                    "{arg} {c:?} got {actual} expected {expected}"
                );
                assert_eq!(c.status(), flags, "{arg} {mode:?}");
            }
        }
        count += 1;
    }
    assert_eq!(count, 12);
    Ok(())
}

#[test]
fn exact_powers_beyond_the_general_coefficient_test() -> Test {
    let large = Decimal::from(BigUint::from(1u8) << 16000usize);
    let small: Decimal = format!("{}00e-7002", BigUint::from(5u8).pow(7000)).parse()?;
    assert!(large.precision().min(small.precision()) > 4096);
    for (x, n) in [
        (large, 16000),
        (small, -7000),
        ("32768.000".parse()?, 15),
        ("0.00003051757812500".parse()?, -15),
    ] {
        let mut exact = Context::UNLIMITED;
        assert_eq!(exact.log2_certified(&x), Decimal::from(n));
        assert_eq!(exact.status(), Status::EMPTY);
        for mode in MODES {
            let mut c = Context::new(1)?.with_rounding(mode);
            let mut oracle = c;
            let expected = oracle.round(&Decimal::from(n));
            assert!(c.log2_certified(&x).total_cmp(&expected).is_eq());
            assert_eq!(c.status(), oracle.status());
        }
    }
    Ok(())
}

#[test]
fn domain_limits_and_traps() -> Test {
    let mut c = Context::new(5)?.with_traps(Status::INVALID_OPERATION);
    for (x, expected) in [
        ("0", "-Infinity"),
        ("-0.0", "-Infinity"),
        ("Infinity", "Infinity"),
        ("1.000", "0"),
        ("-NaN42", "-NaN42"),
    ] {
        assert_eq!(c.log2_certified(&x.parse()?).to_string(), expected);
        assert_eq!(c.status(), Status::EMPTY);
    }
    for (x, expected) in [("-1", "NaN"), ("-Infinity", "NaN"), ("sNaN7", "NaN7")] {
        assert_eq!(c.log2_certified(&x.parse()?).to_string(), expected);
        assert_eq!(c.check(), Err(Status::INVALID_OPERATION));
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    let mut small = c.with_exponents(0, 4)?.with_traps(Status::UNDERFLOW);
    // Exact nonzero logarithms are integers, so even at Emin=0 they
    // are normal. The two smaller magnitudes are inexact subnormals.
    for (x, n) in [("2", 1), ("0.5", -1)] {
        assert_eq!(small.log2_certified(&x.parse()?), Decimal::from(n));
        assert_eq!(small.status(), Status::EMPTY);
    }
    for x in ["1.5", "0.75"] {
        small.raise(Status::DIVISION_BY_ZERO);
        assert!(small.log2_certified(&x.parse()?).is_finite());
        assert_eq!(small.check(), Err(Status::UNDERFLOW));
        assert_eq!(
            small.clear_status(),
            Status::DIVISION_BY_ZERO
                | Status::UNDERFLOW
                | Status::SUBNORMAL
                | Status::INEXACT
                | Status::ROUNDED
        );
    }
    for mut c in [Context::UNLIMITED, Context::new(Context::MAX_PRECISION)?] {
        assert!(c.log2_certified(&Decimal::from(3)).is_nan());
        assert_eq!(c.status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}
