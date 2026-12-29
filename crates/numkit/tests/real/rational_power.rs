//! Integer inequalities and exact roots for rational powers.
use core::cmp::Ordering;

use numkit::{
    ConversionError, Decimal, FloatContext, Rational as Q, Rounding, binary,
    real::{Real, RealEndpoint, RealError},
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn exact_roots<T: RealEndpoint + core::fmt::Debug>() -> Test {
    let cx = T::Context::new(16)?;
    for (n, m, q, expected) in [(27, -1, 3, 3), (81, -5, 4, 243), (49, -3, 2, 343)] {
        for base in [
            Real::<T>::from(Q::new(1, n)?),
            Real::from(1) / Real::from(n as i32),
        ] {
            let x = base.pow(Real::from(Q::new(m, q)?));
            let mut e = x.evaluator();
            e.refine_with(&cx)?;
            assert_eq!(e.progress().series_terms, 0);
            assert!(e.bounds().ok_or("missing root")?.is_singleton());
            for mode in [Rounding::Floor, Rounding::Ceiling] {
                assert_eq!(
                    e.try_round_with(&cx.with_rounding(mode))?,
                    Some(T::from(expected))
                );
            }
        }
    }
    // The base enclosure still has width. Recover its exact value before
    // discarding a denominator larger than any machine-sized root index.
    let n = 3i128.pow(30);
    let unit = Real::<T>::from(Q::new(1, n as u128)?) * Real::from(Q::from_integer(n));
    assert!(!unit.bounds_with(&cx)?.is_singleton());
    let ratio = Q::from_ratio(
        ((numkit::BigUint::ONE << 164usize) + 1u8).into(),
        numkit::BigUint::ONE << 182usize,
    )?;
    let mut e = unit.pow(Real::from(ratio)).evaluator();
    assert!(e.step_with_budget(5)?);
    assert_eq!(e.try_round_with(&cx)?, Some(T::ONE));
    // Independent of the root and sign of the exponent, pow has a
    // strictly positive domain. Failed children must still be observed.
    for base in [Real::<T>::from(-8), Real::from(0), Real::from(-1).sqrt()] {
        for (m, q) in [(0, 1), (1, 3), (-1, 1 << 32), (1 << 63, 1)] {
            assert_eq!(
                base.clone().pow(Real::from(Q::new(m, q)?)).sign(),
                Err(RealError::Domain)
            );
        }
    }
    assert_eq!(
        Real::<T>::from(1).pow(Real::from(-1).sqrt()).sign(),
        Err(RealError::Domain)
    );
    assert_eq!(Real::<T>::from(-8).nth_root(3).sign()?, Ordering::Less);
    Ok(())
}

fn wide<T: RealEndpoint + core::fmt::Debug>(to_q: fn(&T) -> Result<Q, ConversionError>) -> Test {
    let cx = T::Context::new(128)?;
    // For m < N, the binomial terms after the linear one are positive,
    // and the kth term is at most (m/N)^k.
    let n = 1i128 << 60;
    for m in [(1i128 << 31) - 1, 1 << 31, (1 << 31) + 1] {
        let mut lower = Q::new(n + m, n as u128)?;
        let mut upper = Q::new(n, (n - m) as u128)?;
        for sign in [1, -1] {
            if sign < 0 {
                (lower, upper) = (upper.checked_recip()?, lower.checked_recip()?);
            }
            let base = Real::<T>::from(Q::new((n + 1).pow(2), n.pow(2) as u128)?);
            for exponent in [
                Real::from(Q::new(sign * m, 2)?),
                Real::from(Q::from_integer(3 * sign * m)) / Real::from(6),
            ] {
                let mut e = base.clone().pow(exponent).evaluator();
                e.refine_with(&cx)?;
                assert_eq!(e.progress().series_terms, 0);
                let (lo, hi) = e.bounds().ok_or("wide numerator")?.as_bounds();
                assert!(lower <= to_q(lo)? && to_q(hi)? <= upper);
            }
        }
    }
    // The denominator is one away from a perfect cube in either direction.
    for n in [26, 28] {
        let x = Real::<T>::from(Q::new(1, n)?).pow(Real::from(Q::new(-1, 3)?));
        let bounds = x.bounds_with(&cx)?;
        let (lo, hi) = bounds.as_bounds();
        let (a, b) = (to_q(lo)?, to_q(hi)?);
        let cube = Q::from_integer(n as i128);
        assert!(&a * &a * &a < cube && &b * &b * &b > cube);
    }
    // (1+1/(2q))^q < 2 by the same geometric bound.
    // (1+2/q)^q > 3 by the strict binomial lower bound.
    for q in [(1i128 << 32) - 1, 1 << 32, (1 << 32) + 1] {
        let lower = Q::new(2 * q + 1, (2 * q) as u128)?;
        let upper = Q::new(q + 2, q as u128)?;
        let x = Real::<T>::from(3).pow(Real::from(Q::new(1, q as u128)?));
        let bounds = x.bounds_with(&cx)?;
        let (lo, hi) = bounds.as_bounds();
        assert!(!bounds.is_singleton());
        assert!(lower <= to_q(lo)? && to_q(hi)? <= upper);
    }
    Ok(())
}

fn interrupt<T: RealEndpoint + core::fmt::Debug>(cx: T::Context) -> Test {
    let mut e = Real::<T>::from(3)
        .pow(Real::from(Q::from_integer(-(1 << 100))))
        .evaluator();
    assert!(!e.step_with_budget(5)?);
    assert!(e.bounds().is_none());
    assert_eq!(e.progress().reductions, 2);
    // Retain the operands and retry the entire power. The two failed
    // attempts spend 2 and 4 reductions without shortening the final 100.
    assert!(!e.step_with_budget(5)?);
    assert_eq!(e.progress().reductions, 6);
    assert!(e.step_with_budget(110)?);
    assert_eq!(e.progress().reductions, 106);
    assert_eq!(e.progress().passes, 1);
    assert_eq!(e.progress().series_terms, 0);
    assert_eq!(e.progress().nodes_evaluated, 5);
    let (lo, hi) = e.bounds().ok_or("underflow")?.as_bounds();
    assert_eq!(lo, &T::ZERO);
    assert!(hi > &T::ZERO);
    assert_eq!(e.try_sign()?, Some(Ordering::Greater));
    assert_eq!(
        e.try_round_with(&cx.with_rounding(Rounding::Floor))?,
        Some(T::ZERO)
    );
    assert_eq!(
        e.try_round_with(&cx.with_rounding(Rounding::Ceiling))?,
        Some(T::unit(14)?)
    );
    let mut big = Real::<T>::from(3)
        .pow(Real::from(Q::from_integer(1 << 100)))
        .evaluator();
    assert_eq!(
        big.step(),
        Err(RealError::Arithmetic(ConversionError::Range))
    );
    Ok(())
}

#[test]
fn decimal() -> Test {
    exact_roots::<Decimal>()?;
    interrupt::<Decimal>(numkit::Context::new(5)?.with_exponents(-10, 10)?)?;
    wide(Decimal::to_rational)
}

#[test]
fn binary() -> Test {
    exact_roots::<binary::Float>()?;
    interrupt::<binary::Float>(binary::Context::new(5)?.with_exponents(-10, 10)?)?;
    wide(binary::Float::to_rational)
}

#[test]
fn equivalent_exponents() -> Test {
    for (literal, m, q) in [
        ("1073741824.50000", 2147483649, 2),
        ("-1073741824.50000", -2147483649, 2),
        ("0.000000000232830643653869628906250000", 1, 1u128 << 32),
    ] {
        let padded = literal.parse::<Decimal>()?;
        let r = Q::new(m, q)?;
        assert_eq!(padded.to_rational()?, r);
        let cx = numkit::Context::new(48)?;
        let base = Real::<Decimal>::from(9);
        let expected = base.clone().pow(Real::from(r.clone())).bounds_with(&cx)?;
        for exponent in [
            Real::try_from(padded)?,
            Real::from(Q::from_integer(m)) / Real::from(Q::from_integer(q as i128)),
        ] {
            assert_eq!(base.clone().pow(exponent).bounds_with(&cx)?, expected);
        }
        let two = binary::Float::from_parts(
            m < 0,
            (m.unsigned_abs() * 8).into(),
            -3 - i64::from(q.trailing_zeros()),
        )?;
        assert_eq!(two.to_rational()?, r);
        let cx = binary::Context::new(96)?;
        let base = Real::<binary::Float>::from(9);
        assert_eq!(
            base.clone().pow(Real::from(r)).bounds_with(&cx)?,
            base.pow(Real::try_from(two)?).bounds_with(&cx)?
        );
    }
    Ok(())
}
