//! Integer inequalities and exact roots for rational powers.
use core::cmp::Ordering;

use numkit::{
    BigUint, ConversionError, Decimal, FloatContext, Rational as Q, Rounding, binary,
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
        ((BigUint::ONE << 164usize) + 1u8).into(),
        BigUint::ONE << 182usize,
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

/// Non-perfect roots must retain the wide numerator in the directed loop.
fn wide_near_misses<T: RealEndpoint + core::fmt::Debug>(
    to_q: fn(&T) -> Result<Q, ConversionError>,
) -> Test {
    let cx = T::Context::new(128)?;
    let n = 1i128 << 60;
    let base = Real::<T>::from(Q::new(n + 1, n as u128)?);
    // (1 + 1/(3N))² < 1 + 1/N < (1 + 1/(2N))².
    // Apply a binomial lower bound and a geometric upper bound.
    for m in [(1i128 << 31) + 1, (1 << 32) + 1] {
        let lower = Q::new(3 * n + m, (3 * n) as u128)?;
        let upper = Q::new(2 * n, (2 * n - m) as u128)?;
        for (m, lower, upper) in [
            (m, lower.clone(), upper.clone()),
            (-m, upper.checked_recip()?, lower.checked_recip()?),
        ] {
            for exponent in [
                Real::from(Q::new(m, 2)?),
                Real::from(Q::from_integer(3 * m)) / Real::from(6),
            ] {
                let mut e = base.clone().pow(exponent).evaluator();
                e.refine_with(&cx)?;
                assert_eq!(e.progress().series_terms, 0);
                let (lo, hi) = e.bounds().ok_or("wide irrational power")?.as_bounds();
                assert!(lower < to_q(lo)? && to_q(hi)? < upper);
            }
        }
    }
    Ok(())
}

/// Cancel wide exponents before materializing the inner power's fraction.
fn nested<T: RealEndpoint + core::fmt::Debug>(
    from_parts: fn(bool, BigUint, i64) -> Result<T, ConversionError>,
    radix: u8,
) -> Test {
    let cx = T::Context::new(16)?;
    let common = Real::<T>::from_exact(T::unit(-450_000_000)?)?;
    for q in [(1u64 << 32) - 1, 1 << 32, (1 << 32) + 1, 1u64 << 50] {
        let padded = Real::from_exact(from_parts(false, (q * u64::from(radix)).into(), -1)?)?;
        let integer = Real::from(Q::from_integer(i128::from(q)));
        // Both products can have rounded coefficients, but their
        // unoccupied radix positions must cancel before division.
        let numerator = common.clone() * Real::from(3);
        let denominator = common.clone() * (Real::from(3) * integer.clone());
        let arithmetic = numerator / denominator;
        let base = Real::<T>::from(3).pow(padded);
        assert!(!base.bounds_with(&cx)?.is_singleton());
        for exponent in [
            Real::from(Q::new(1, u128::from(q))?),
            Real::from(1) / integer,
            arithmetic,
        ] {
            let mut e = base.clone().pow(exponent.clone()).evaluator();
            e.refine_with(&cx)?;
            let bounds = e.bounds().ok_or("cancelled power")?;
            assert!(bounds.is_singleton() && bounds.contains(T::from(3)));
            assert_eq!(e.progress().series_terms, 0);
            for mode in [Rounding::Floor, Rounding::Ceiling] {
                assert_eq!(e.try_round_with(&cx.with_rounding(mode))?, Some(T::from(3)));
            }
        }
    }
    Ok(())
}

/// The logarithmic fallback must use the reassociated operands even if
/// it cannot take an exact or native root.
fn nested_below_range<T: RealEndpoint + core::fmt::Debug>(
    to_q: fn(&T) -> Result<Q, ConversionError>,
) -> Test {
    let cx = T::Context::new(192)?;
    let n = 1i128 << 100;
    let base = Real::<T>::from(3).pow(Real::from(Q::from_integer(-n)));
    assert!(base.bounds_with(&cx)?.as_bounds().0.is_zero());

    for q in [n - 1, n + 1] {
        // The exponent after reassociation is -1 ± 1/q. Bound 3^(1/q)
        // using (1 + 1/(2q))^q < 2 and (1 + 2/q)^q > 3.
        let low = Q::new(2 * q + 1, (2 * q) as u128)?;
        let high = Q::new(q + 2, q as u128)?;
        let three = Q::from_integer(3);
        let (low, high) = if q > n {
            (low.checked_div(&three)?, high.checked_div(&three)?)
        } else {
            (
                (&high * &three).checked_recip()?,
                (&low * &three).checked_recip()?,
            )
        };
        let value = base.clone().pow(Real::from(Q::new(1, q as u128)?));
        let bounds = value.bounds_with(&cx)?;
        let (lo, hi) = bounds.as_bounds();
        assert!(low < to_q(lo)? && to_q(hi)? < high);
    }
    Ok(())
}

/// Adding an exact zero must preserve the other operand's symbolic scale.
fn scaled_zero<T: RealEndpoint + core::fmt::Debug>() -> Test {
    let cx = T::Context::new(64)?;
    let q = (1i128 << 32) + 1;
    let common = Real::<T>::from_exact(T::unit(-450_000_000)?)?;
    let a = common.clone() * Real::from(Q::new(3, 7)?);
    let b = common * Real::from(Q::new(3 * q, 7)?);
    let z = Real::from(4) - Real::from(2) * Real::from(2);
    let base = Real::<T>::from(3).pow(Real::from(Q::from_integer(q)));
    for r in [
        (a.clone() + z.clone()) / b.clone(),
        (z.clone() + a.clone()) / b.clone(),
        (a.clone() - z.clone()) / b.clone(),
        (z - a) / -b,
    ] {
        let bounds = base.clone().pow(r).bounds_with(&cx)?;
        assert!(bounds.is_singleton() && bounds.contains(T::from(3)));
    }
    Ok(())
}

/// Pure radix powers keep a single significant digit even in exact work.
fn compact_unlimited<T: RealEndpoint + core::fmt::Debug>(
    from_parts: fn(bool, BigUint, i64) -> Result<T, ConversionError>,
    radix: i32,
) -> Test {
    let cx = T::Context::UNLIMITED;
    let padded = Real::<T>::from_exact(from_parts(
        false,
        (radix * radix).unsigned_abs().into(),
        -1,
    )?)?;
    for base in [Real::<T>::from(radix), padded] {
        for n in [16_384, -16_384, 1i64 << 40, -(1i64 << 40)] {
            let value = base.clone().pow(Real::from(Q::from_integer(i128::from(n))));
            let bounds = value.bounds_with(&cx)?;
            assert!(bounds.is_singleton());
            let lo = bounds.as_bounds().0;
            assert_eq!(lo.precision(), 1);
            assert_eq!(lo.exponent(), n);
        }
    }
    let tiny = Real::<T>::from_exact(T::unit(450_000_000)?)?;
    assert_eq!(
        Real::<T>::from(radix).pow(tiny).bounds_with(&cx),
        Err(RealError::Arithmetic(ConversionError::Invalid))
    );
    Ok(())
}

/// Verify a non-radix root of a compact leaf without opening its shift.
fn scaled<T: RealEndpoint + core::fmt::Debug>(
    from_parts: fn(bool, BigUint, i64) -> Result<T, ConversionError>,
    p: usize,
) -> Test {
    let cx = T::Context::new(p)?;
    let coefficient = 3u64.pow(18);
    let shift = 4_294_967_301;
    for exponent in [shift, -shift] {
        let base = from_parts(false, coefficient.pow(2).into(), 2 * exponent)?;
        let expected = from_parts(false, coefficient.into(), exponent)?;
        let x = Real::<T>::from_exact(base)?;
        assert!(!x.bounds_with(&cx)?.is_singleton());
        let root = x.pow(Real::from(Q::new(1, 2)?));
        let mut e = root.evaluator();
        e.refine_with(&cx)?;
        assert_eq!(e.progress().series_terms, 0);
        assert_eq!(
            e.try_round_with(&cx.with_rounding(Rounding::Floor))?,
            Some(expected.clone())
        );
        assert_eq!(
            e.try_round_with(&cx.with_rounding(Rounding::Ceiling))?,
            Some(expected)
        );
    }
    Ok(())
}

fn pure_radix_range<T: RealEndpoint + core::fmt::Debug>(dest: T::Context) -> Test {
    let huge = BigUint::ONE << 160usize;
    let exponent = Q::from_ratio(huge.into(), BigUint::ONE)?;
    let base = Real::<T>::from_exact(T::unit(-2)?)?;
    assert_eq!(
        base.clone()
            .pow(Real::from(exponent.clone()))
            .evaluator()
            .step(),
        Err(RealError::Arithmetic(ConversionError::Range))
    );

    // A subtraction can give the expression an unknown construction-time
    // sign. The completed power still proves strict positivity.
    let tiny = (base - Real::from_exact(T::unit(-1)?)?).pow(Real::from(-&exponent));
    let pure = Real::<T>::from_exact(T::unit(-2)?)?.pow(Real::from(-exponent));
    for power in [tiny, pure] {
        let mut e = power.evaluator();
        e.step()?;
        let (lo, hi) = e.bounds().ok_or("tiny power")?.as_bounds();
        assert_eq!(*lo, T::ZERO);
        assert!(*hi > T::ZERO);
        assert_eq!(e.try_sign()?, Some(Ordering::Greater));

        assert_eq!(
            e.try_round_with(&dest.with_rounding(Rounding::Floor))?,
            Some(T::ZERO)
        );
        assert_eq!(
            e.try_round_with(&dest.with_rounding(Rounding::Ceiling))?,
            Some(T::unit(dest.precision() as i64 - 1 - dest.exponents().0)?)
        );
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
    wide(Decimal::to_rational)?;
    wide_near_misses(Decimal::to_rational)?;
    nested(Decimal::from_parts, 10)?;
    nested_below_range(Decimal::to_rational)?;
    scaled_zero::<Decimal>()?;
    compact_unlimited(Decimal::from_parts, 10)?;
    scaled(Decimal::from_parts, 12)?;
    pure_radix_range::<Decimal>(numkit::Context::new(10)?.with_exponents(-10, 10)?)
}

#[test]
fn binary() -> Test {
    exact_roots::<binary::Float>()?;
    interrupt::<binary::Float>(binary::Context::new(5)?.with_exponents(-10, 10)?)?;
    wide(binary::Float::to_rational)?;
    wide_near_misses(binary::Float::to_rational)?;
    nested(binary::Float::from_parts, 2)?;
    nested_below_range(binary::Float::to_rational)?;
    scaled_zero::<binary::Float>()?;
    compact_unlimited(binary::Float::from_parts, 2)?;
    scaled(binary::Float::from_parts, 40)?;
    pure_radix_range::<binary::Float>(binary::Context::new(10)?.with_exponents(-10, 10)?)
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
