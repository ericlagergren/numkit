//! Unique rounding and containment with arbitrary-precision endpoints.
#![cfg(all(feature = "apd", feature = "apr"))]

use numkit::{Context, ConversionError, Decimal, Fixed32, Interval, Rational, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn unique_rounding() -> Test {
    // Values in [1, 2] have a spacing of 0.1 at precision two.
    for mode in [
        Rounding::HalfEven,
        Rounding::HalfUp,
        Rounding::HalfDown,
        Rounding::HalfCeiling,
        Rounding::HalfFloor,
        Rounding::Up,
        Rounding::Down,
        Rounding::Floor,
        Rounding::Ceiling,
        Rounding::ZeroFiveUp,
    ] {
        let mut cx = Context::new(2)?.with_rounding(mode);
        cx.traps = Status::INEXACT;
        cx.raise(Status::OVERFLOW);
        for sign in [-1, 1] {
            let rounded = |n: i32| {
                let (q, r) = (n / 10, n % 10);
                let up = r != 0
                    && match mode {
                        Rounding::HalfEven => r > 5 || (r == 5 && q % 2 == 1),
                        Rounding::HalfUp => r >= 5,
                        Rounding::HalfDown => r > 5,
                        Rounding::HalfCeiling => r > 5 || (r == 5 && sign > 0),
                        Rounding::HalfFloor => r > 5 || (r == 5 && sign < 0),
                        Rounding::Up => true,
                        Rounding::Down => false,
                        Rounding::Floor => sign < 0,
                        Rounding::Ceiling => sign > 0,
                        Rounding::ZeroFiveUp => q % 5 == 0,
                    };
                Decimal::new(i128::from(sign * (q + i32::from(up))), 1)
            };
            for n in 100..200 {
                let a = sign * n;
                let b = sign * (n + 1);
                let x = Interval::new(
                    Fixed32::<2>::from_raw(a.min(b)),
                    Fixed32::<2>::from_raw(a.max(b)),
                )?;
                let expected = (rounded(n) == rounded(n + 1)).then(|| rounded(n));
                assert_eq!(x.try_round_with(&cx)?, expected, "{mode:?} {x}");
            }
        }
        assert_eq!(cx.status(), Status::OVERFLOW);
        assert_eq!(cx.check(), Ok(()));
    }
    Ok(())
}

#[test]
fn limits_and_signed_zero() -> Test {
    let cx = Context::new(3)?.with_exponents(-2, 3)?.with_clamp(true);
    let near = Interval::new(Decimal::new(-1, 6), Decimal::new(1, 6))?;
    assert_eq!(near.try_round_with(&cx)?, None);
    let neg = Interval::new(Decimal::new(-1, 6), -Decimal::ZERO)?;
    let zero = neg.try_round_with(&cx)?.unwrap();
    assert!(zero.is_zero() && zero.is_sign_negative());
    assert_eq!(zero.exponent(), cx.etiny());
    let sub = Interval::new(Decimal::new(99, 6), Decimal::new(101, 6))?;
    assert_eq!(sub.try_round_with(&cx)?, Some(Decimal::new(1, 4)));
    let clamped = Interval::singleton(Decimal::new(1, -3))?;
    assert_eq!(clamped.try_round_with(&cx)?.unwrap().exponent(), 1);
    let big = Interval::singleton(Decimal::new(1, -4))?;
    assert_eq!(
        big.try_round_with(&cx.with_rounding(Rounding::Down)),
        Err(ConversionError::Range)
    );
    assert!(cx.status().is_empty());
    let mut exact = Context::UNLIMITED;
    let a = Interval::singleton("1e999999999999999".parse()?)?;
    let b = Interval::singleton(Decimal::ONE)?;
    assert_eq!(a.add_with(&b, &mut exact), Err(ConversionError::Range));
    assert!(exact.status().contains(Status::INSUFFICIENT_STORAGE));
    let sum = a.add_with(&b, &mut Context::new(3)?)?;
    assert_eq!(
        sum.into_bounds(),
        (
            "1e999999999999999".parse()?,
            "1.01e999999999999999".parse()?
        )
    );
    Ok(())
}

#[test]
fn corner_conditions() -> Test {
    let a = Interval::new(Decimal::ONE, Decimal::from(3))?;
    let b = Interval::new(Decimal::from(3), Decimal::from(4))?;
    let mut cx = Context::new(2)?
        .with_rounding(Rounding::HalfDown)
        .with_traps(Status::INEXACT);
    cx.raise(Status::OVERFLOW);
    // Both bounds are exact, but the corner at 1/3 raises flags.
    assert_eq!(
        a.div_with(&b, &mut cx)?.into_bounds(),
        (Decimal::new(25, 2), Decimal::ONE)
    );
    assert_eq!(
        cx.status(),
        Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
    );
    assert_eq!(cx.rounding, Rounding::HalfDown);
    assert_eq!(cx.traps, Status::INEXACT);
    Ok(())
}

#[test]
fn point_corners_keep_distinct_representations() -> Test {
    let one = Interval::singleton(Decimal::ONE)?;
    let zeros = Interval::new(Decimal::ZERO, "-0.00".parse()?)?;
    let quanta = Interval::new(Decimal::ONE, "1.000".parse()?)?;
    for (a, b) in [(&one, &zeros), (&zeros, &one)] {
        let mut cx = Context::new(2)?;
        let (lo, hi) = a.mul_with(b, &mut cx)?.into_bounds();
        assert!(lo.total_cmp(zeros.as_bounds().1).is_eq());
        assert!(hi.total_cmp(zeros.as_bounds().0).is_eq());
        assert!(cx.status().is_empty());
    }
    for (a, b) in [(&one, &quanta), (&quanta, &one)] {
        let mut cx = Context::new(2)?;
        let (lo, hi) = a.mul_with(b, &mut cx)?.into_bounds();
        assert!(lo.total_cmp(&Decimal::ONE).is_eq());
        assert!(hi.total_cmp(&Decimal::ONE).is_eq());
        assert_eq!(cx.status(), Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn point_corners_propagate_overflow() -> Test {
    let point = Interval::singleton(Decimal::from(2))?;
    let range = Interval::new(Decimal::new(1, 3), Decimal::from(900))?;
    for (a, b) in [(&point, &range), (&range, &point)] {
        let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
        cx.raise(Status::CLAMPED);
        assert_eq!(a.mul_with(b, &mut cx), Err(ConversionError::Range));
        assert_eq!(
            cx.status(),
            Status::CLAMPED
                | Status::SUBNORMAL
                | Status::OVERFLOW
                | Status::INEXACT
                | Status::ROUNDED
        );
    }
    Ok(())
}

#[test]
fn rational_containment() -> Test {
    let check = |bounds: Interval<Decimal>, exact: Rational| -> Test {
        let (lo, hi) = bounds.as_bounds();
        assert!(
            lo.to_rational()? <= exact && hi.to_rational()? >= exact,
            "{bounds} vs {exact}"
        );
        Ok(())
    };
    for precision in [2, 7, 32] {
        let mut work = Context::new(precision)?;
        let c = Rational::new(-17, 13)?;
        let z = Interval::from_rational(&c, &mut work)?;
        for n in -7..=7 {
            let a = Rational::new(n, 11)?;
            let x = Interval::from_rational(&a, &mut work)?;
            check(x.clone(), a.clone())?;
            if n >= 0 {
                let (lo, hi) = x.sqrt_with(&mut work)?.into_bounds();
                let (lo, hi) = (lo.to_rational()?, hi.to_rational()?);
                assert!(lo >= Rational::ZERO && &lo * &lo <= a && &hi * &hi >= a);
            }
            for m in [-13, -1, 3, 17] {
                let b = Rational::new(m, 7)?;
                let y = Interval::from_rational(&b, &mut work)?;
                check(x.add_with(&y, &mut work)?, &a + &b)?;
                check(x.sub_with(&y, &mut work)?, &a - &b)?;
                check(x.mul_with(&y, &mut work)?, &a * &b)?;
                check(x.div_with(&y, &mut work)?, a.checked_div(&b)?)?;
                check(x.mul_add_with(&y, &z, &mut work)?, &a * &b + &c)?;
            }
        }
    }
    Ok(())
}
