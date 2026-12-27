//! Pearson correlation checked against exact pair differences.
use numkit::{
    Bid32, Bid256, ConversionError, Dpd64, ExactRegression, Fixed64, Fixed256, Rounding, Scaled128,
    Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;
type F = Fixed64<2>;

/// Compare squares at adjacent grid points and the midpoint. The regression
/// fixture has at most nine rows with coordinates bounded by 1,000,004.
fn reference(rows: &[[i64; 2]]) -> Option<(i64, i64, i64)> {
    let (mut xx, mut xy, mut yy) = (0i128, 0i128, 0i128);
    for [x, y] in rows {
        for [a, b] in rows {
            let (dx, dy) = (i128::from(x - a), i128::from(y - b));
            xx += dx * dx;
            xy += dx * dy;
            yy += dy * dy;
        }
    }
    if xx == 0 || yy == 0 {
        return None;
    }
    let n = 10_000 * xy * xy;
    let d = xx * yy;
    let lo = (n / d).isqrt();
    let hi = lo + i128::from(lo * lo * d != n);
    let half = (2 * lo + 1).pow(2) * d;
    let nearest = if 4 * n > half || (4 * n == half && lo % 2 != 0) {
        hi
    } else {
        lo
    };
    Some(if xy < 0 {
        (-nearest as i64, -hi as i64, -lo as i64)
    } else {
        (nearest as i64, lo as i64, hi as i64)
    })
}

#[test]
fn pair_differences_and_partitions() -> Test {
    for line in include_str!("regression.txt").lines() {
        let data = line
            .split_whitespace()
            .skip(6)
            .map(str::parse::<i64>)
            .collect::<Result<Vec<_>, _>>()?;
        let (rows, rest) = data.as_chunks::<2>();
        assert!(rows.len() >= 2 && rest.is_empty());
        let expected = reference(rows);
        for i in 0..=rows.len() {
            let (a, b) = rows.split_at(i);
            let mut first = ExactRegression::<F>::new();
            let mut last = ExactRegression::<F, 4>::new();
            for [x, y] in a {
                first.push(F::from_raw(*x), F::from_raw(*y))?;
            }
            for [x, y] in b.iter().rev() {
                last.push(F::from_raw(*x), F::from_raw(*y))?;
            }
            first.merge(&last)?;
            let Some((nearest, floor, ceil)) = expected else {
                assert_eq!(first.correlation(), Err(ConversionError::DivisionByZero));
                continue;
            };
            assert_eq!(first.correlation()?.raw(), nearest, "{line}");
            for (mode, want) in [(Rounding::Floor, floor), (Rounding::Ceiling, ceil)] {
                let (v, flags) = first.correlation_round(mode)?;
                assert_eq!(v.raw(), want, "{line}");
                assert_eq!(flags.contains(Status::INEXACT), floor != ceil);
            }
            let want = if floor == ceil {
                Ok(F::from_raw(nearest))
            } else {
                Err(ConversionError::Inexact)
            };
            assert_eq!(first.correlation_exact(), want);
        }
    }
    Ok(())
}

#[test]
fn zero_variance_and_zero_correlation() -> Test {
    let mut fit = ExactRegression::<Bid32>::new();
    assert_eq!(fit.correlation(), Err(ConversionError::Invalid));
    fit.push(Bid32::ONE, Bid32::ONE)?;
    assert_eq!(
        fit.correlation_exact(),
        Err(ConversionError::DivisionByZero)
    );
    fit.push(Bid32::ONE, -Bid32::ONE)?;
    assert_eq!(fit.correlation(), Err(ConversionError::DivisionByZero));
    fit.push(-Bid32::ONE, Bid32::ZERO)?;
    assert_eq!(fit.correlation_exact()?, Bid32::ZERO);
    Ok(())
}

#[test]
fn half_ties_and_signed_exact_ratios() -> Test {
    type Z = Fixed64<0>;
    for sign in [-1, 1] {
        let mut fit = ExactRegression::<Z>::new();
        let mut ieee = ExactRegression::<Dpd64>::new();
        for (x, y) in [(0, 0), (0, sign), (1, sign)] {
            fit.push(Z::from_raw(x), Z::from_raw(y))?;
            ieee.push(x.to_string().parse()?, y.to_string().parse()?)?;
        }
        assert_eq!(fit.correlation()?, Z::ZERO);
        assert_eq!(fit.correlation_round(Rounding::HalfUp)?.0.raw(), sign);
        assert_eq!(fit.correlation_exact(), Err(ConversionError::Inexact));
        let half = "0.5".parse::<Dpd64>()?;
        assert_eq!(ieee.correlation_exact()?, half.with_sign(sign < 0));
    }
    Ok(())
}

#[test]
fn wide_root_and_full_count() -> Test {
    type T = Fixed256<76>;
    let one = "1".parse::<T>()?;
    let mut three = ExactRegression::<T>::new();
    three.push("-1".parse()?, T::ZERO)?;
    three.push(T::ZERO, T::ZERO)?;
    three.push(one, one)?;
    let mut state = three.clone();
    for _ in 1..32 {
        state.merge(&state.clone())?;
        state.merge(&state.clone())?;
        state.merge(&three)?;
    }
    assert_eq!(state.len(), u64::MAX);
    // Python math.isqrt(3 * 10**152 // 4) for sqrt(3)/2.
    let below = "0.8660254037844386467637231707529361834714026269051903140279034897259665084544"
        .parse::<T>()?;
    let above = below.checked_add(T::from_i128(1))?;
    assert_eq!(state.correlation()?, below);
    assert_eq!(state.correlation_round(Rounding::Ceiling)?.0, above);
    assert_eq!(state.correlation_exact(), Err(ConversionError::Inexact));
    assert_eq!(state.merge(&three), Err(ConversionError::Range));
    assert_eq!(state.correlation()?, three.correlation()?);
    Ok(())
}

#[test]
fn near_perfect_and_subnormal() -> Test {
    let h = "1e1000000".parse::<Bid256>()?;
    let t = "1e-1000000".parse::<Bid256>()?;
    // The middle row takes r strictly above -1 by less than an ulp.
    let mut fit = ExactRegression::<Bid256>::new();
    fit.push(-h, h)?;
    fit.push(h, -h)?;
    assert_eq!(fit.correlation_exact()?, -Bid256::ONE);
    fit.push(Bid256::ZERO, t)?;
    assert_eq!(fit.correlation_exact(), Err(ConversionError::Inexact));
    assert_eq!(fit.correlation()?, -Bid256::ONE);
    assert_eq!(
        fit.correlation_round(Rounding::Ceiling)?.0,
        (-Bid256::ONE).next_up()
    );

    // The sign of the middle row survives extreme cancellation.
    let mut fit = ExactRegression::<Bid256>::new();
    fit.push(-h, Bid256::ONE)?;
    fit.push(t, "-2".parse()?)?;
    fit.push(h, Bid256::ONE)?;
    let (v, flags) = fit.correlation_round(Rounding::Floor)?;
    assert_eq!(v, -Bid256::MIN_POSITIVE_SUBNORMAL);
    assert!(flags.contains(Status::INEXACT | Status::UNDERFLOW));
    assert!(fit.correlation()?.is_zero());
    assert!(fit.correlation()?.is_sign_negative());
    Ok(())
}

#[test]
fn exact_over_the_full_runtime_scale_span() -> Test {
    let mut fit = ExactRegression::<Scaled128>::new();
    for scale in [i32::MIN, 0, i32::MAX] {
        fit.push(Scaled128::new(7, scale), Scaled128::new(-5, scale))?;
    }
    assert_eq!(fit.correlation_exact()?, Scaled128::new(-1, 0));
    Ok(())
}
