//! Directed hyperbolic functions on finite decimal intervals.
#![cfg(feature = "alloc")]

use numkit::{Context, ConversionError, Decimal as D, Interval, Rounding, Status};

type I = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn directed_mpfr_images() -> Test {
    let mut count = 0;
    for line in include_str!("interval_inverse.txt").lines() {
        let mut row = line.split_whitespace();
        let [op, a, b, _, _, lo, hi] = [(); 7].map(|_| row.next().unwrap_or_default());
        let evaluate = match op {
            "sinh" => I::sinh_with,
            "cosh" => I::cosh_with,
            _ => continue,
        };
        let x = I::new(a.parse()?, b.parse()?)?;
        let (lo, hi) = (lo.parse()?, hi.parse()?);
        for p in [7, 16, 34, 70] {
            let mut cx = Context::new(p)?
                .with_rounding(Rounding::ZeroFiveUp)
                .with_traps(Status::INEXACT);
            cx.raise(Status::OVERFLOW);
            let lower = cx.with_rounding(Rounding::Floor).round(&lo);
            let upper = cx.with_rounding(Rounding::Ceiling).round(&hi);
            let expected = I::new(lower, upper)?;
            assert_eq!(evaluate(&x, &mut cx)?, expected, "{p} {line}");
            assert_eq!(cx.rounding, Rounding::ZeroFiveUp);
            assert_eq!(cx.check(), Err(Status::INEXACT));
            assert!(cx.status().contains(Status::OVERFLOW | Status::ROUNDED));
            count += 1;
        }
    }
    assert_eq!(count, 16);
    Ok(())
}

#[test]
fn signed_zero_and_tiny_arguments() -> Test {
    let mut exact = Context::UNLIMITED;
    let zero = I::new(-D::ZERO, D::ZERO)?;
    let (lo, hi) = zero.sinh_with(&mut exact)?.into_bounds();
    assert!(lo.is_zero() && lo.is_sign_negative());
    assert!(hi.is_zero() && !hi.is_sign_negative());
    assert_eq!(zero.cosh_with(&mut exact)?, I::singleton(D::ONE)?);
    assert!(exact.status().is_empty());

    let mut cx = Context::new(5)?;
    for k in [5, 500] {
        let a = D::new(1, k);
        let next = D::new(10001, k + 4);
        let positive = I::singleton(a.clone())?;
        let negative = I::singleton(-&a)?;
        let bounds = I::new(a.clone(), next.clone())?;
        assert_eq!(positive.sinh_with(&mut cx)?, bounds);
        assert_eq!(negative.sinh_with(&mut cx)?, I::new(-next, -a)?);
        let cosh = I::new(D::ONE, D::new(10001, 4))?;
        assert_eq!(positive.cosh_with(&mut cx)?, cosh);
        assert_eq!(negative.cosh_with(&mut cx)?, cosh);
    }
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn range_and_precision_limits() -> Test {
    // exp(7) exceeds 999.999 but both half sums fit.
    let x = I::singleton(D::from(7))?;
    let mut cx = Context::new(6)?.with_exponents(-2, 2)?;
    let sinh = I::new(D::new(548316, 3), D::new(548317, 3))?;
    let cosh = I::new(D::new(548317, 3), D::new(548318, 3))?;
    assert_eq!(x.sinh_with(&mut cx)?, sinh);
    assert_eq!(x.cosh_with(&mut cx)?, cosh);
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(cx.exponents(), (-2, 2));

    let tiny = I::singleton(D::new(-1, 500))?;
    let (lo, hi) = tiny.sinh_with(&mut cx)?.into_bounds();
    assert_eq!(lo, D::new(-1, 7));
    assert!(hi.is_zero() && hi.is_sign_negative());
    assert!(cx.clear_status().contains(Status::UNDERFLOW));

    let large = I::singleton(D::from(10))?;
    assert_eq!(large.sinh_with(&mut cx), Err(ConversionError::Range));
    assert!(cx.clear_status().contains(Status::OVERFLOW));
    let huge = I::singleton(D::new(1, -19))?;
    assert_eq!(huge.cosh_with(&mut cx), Err(ConversionError::Range));
    assert!(cx.clear_status().contains(Status::OVERFLOW));

    for mut limited in [Context::UNLIMITED, Context::new(100_001)?] {
        assert_eq!(x.cosh_with(&mut limited), Err(ConversionError::Range));
        assert_eq!(limited.status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}
