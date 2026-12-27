//! Numerical checks for the decimal callback solver and its stopping contract.
#![cfg(feature = "alloc")]

use numkit::{
    BrentStop, Context, ConversionError, Decimal as D, Interval, MAX_PRECISION, Rounding, Status,
    d64, dec,
};

type Result = core::result::Result<(), Box<dyn std::error::Error>>;

#[test]
fn cosine_fixed_point() -> Result {
    // Independent interval Newton inclusion on [0,1]. There -2 <= f' <= -1.
    // The alternating series bounds cos(1/2) between 7/8 and
    // 7/8 + 1/384 < 0.878. The Newton image is strictly interior.
    let half = Interval::singleton(dec!(0.5 as d64))?;
    let cos = Interval::new(dec!(0.875 as d64), dec!(0.878 as d64))?;
    let derivative = Interval::new(dec!(-2 as d64), -d64::ONE)?;
    let image = half.try_sub(cos.try_sub(half)?.try_div(derivative)?)?;
    assert!(image.lower() > d64::ZERO && image.upper() < d64::ONE);

    let tolerance = D::new(1, 35);
    // Guard digits for cosine keep the residual informative even when
    // the abscissa is within one working-precision step of the root.
    let mut guard = Context::new(80)?;
    let r = D::brent(D::ZERO, D::ONE, 50, &tolerance, 20, |cx, x| {
        let cos = guard.cos(x);
        Ok(cx.sub(&cos, x))
    })?;
    // mpmath findroot(lambda x: cos(x)-x, (0, 1)) at 110 digits.
    let root = "0.73908513321516064165531208767387340401341175890075746496568063577328465488354759459937610693176653184980124664".parse::<D>()?;
    assert_eq!(r.stop, BrentStop::Tolerance, "{r:?}");
    assert!(r.bracket.contains(root.clone()));
    assert!(r.bracket.width_with(&mut Context::new(55)?)? <= tolerance);
    let mut cx = Context::new(50)?;
    let cos = guard.cos(&r.estimate);
    assert_eq!(r.residual, cx.sub(&cos, &r.estimate));

    // Rounding cosine at the same precision as this estimate hides
    // the residual. The zero stop reports the callback's observation.
    let z = D::brent(r.estimate, D::ONE, 50, &tolerance, 0, |cx, x| {
        let cos = cx.cos(x);
        Ok(cx.sub(&cos, x))
    })?;
    assert_eq!(z.stop, BrentStop::Zero);
    assert!(z.residual.is_zero());
    assert_ne!(z.estimate, root);
    Ok(())
}

#[test]
fn endpoints_and_fresh_contexts() -> Result {
    let x = D::new(1234567, 6);
    for (left, right, calls) in [
        (x.clone(), x.clone(), 1),
        (x.clone(), D::from(2), 1),
        (D::ONE, x.clone(), 2),
    ] {
        let mut count = 0;
        let r = D::brent(left, right, 3, &D::ZERO, 0, |cx, v| {
            count += 1;
            assert_eq!(cx.precision(), 3);
            assert_eq!(cx.status(), Status::EMPTY);
            assert_eq!(cx.rounding, Rounding::HalfEven);
            cx.rounding = Rounding::Floor;
            cx.raise(Status::INEXACT);
            Ok(cx.sub(v, &x))
        })?;
        assert_eq!(count, calls);
        assert_eq!(r.stop, BrentStop::Zero);
        assert_eq!(r.iterations, 0);
        assert_eq!(r.estimate, x);
        assert!(r.residual.is_zero());
        assert_eq!(r.bracket, Interval::singleton(x.clone())?);
    }
    Ok(())
}

#[test]
fn interpolation_and_budget() -> Result {
    // A secant reaches the root immediately, before a midpoint would.
    let r = D::brent(D::ZERO, D::from(9), 20, &D::ZERO, 1, |cx, x| {
        Ok(cx.sub(x, &D::from(2)))
    })?;
    assert_eq!(r.stop, BrentStop::Zero);
    assert_eq!(r.estimate, D::from(2));
    assert_eq!(r.iterations, 1);

    let two = D::from(2);
    let mut previous = Interval::new(D::ONE, two.clone())?;
    for n in 0..=6 {
        let mut calls = 0;
        let r = D::brent(D::ONE, two.clone(), 32, &D::ZERO, n, |_, x| {
            calls += 1;
            Ok(x * x - &two)
        })?;
        assert_eq!(r.stop, BrentStop::Limit);
        assert_eq!(r.iterations, n);
        assert_eq!(calls, n + 2);
        assert!(previous.encloses(r.bracket.clone()));
        let (lo, hi) = r.bracket.as_bounds();
        let left = lo * lo - &two;
        let right = hi * hi - &two;
        assert!(left < D::ZERO && right > D::ZERO);
        assert_eq!(r.residual, &r.estimate * &r.estimate - &two);
        assert!(r.residual.abs() <= left.abs() && r.residual.abs() <= right.abs());
        if n == 2 {
            // Inverse quadratic interpolation at (1, -1), (2, 2) and
            // (4/3, -2/9) gives 149/105, distinct from the secant.
            assert!(hi > &D::new(14190, 4) && hi < &D::new(14191, 4));
        }
        previous = r.bracket;
    }
    Ok(())
}

#[test]
fn unsafe_quadratic_trial_falls_back_to_bisection() -> Result {
    // For x^4 - 1/16 the first secant step is 1/16. The two nearly
    // equal negative ordinates put the quadratic trial beyond one.
    let r = D::brent(D::ZERO, D::ONE, 20, &D::ZERO, 2, |_, x| {
        let square = x * x;
        Ok(&square * &square - D::new(625, 4))
    })?;
    assert_eq!(r.stop, BrentStop::Limit);
    assert_eq!(r.bracket, Interval::new(D::new(625, 4), D::new(53125, 5))?);
    Ok(())
}

#[test]
fn flat_odd_root() -> Result {
    let root = D::new(123456789, 9);
    let tol = D::new(1, 20);
    let r = D::brent(D::ZERO, D::ONE, 30, &tol, 250, |cx, x| {
        let t = cx.sub(x, &root);
        Ok(cx.powi(&t, 3))
    })?;
    assert!(matches!(r.stop, BrentStop::Zero | BrentStop::Tolerance));
    assert!(r.bracket.contains(root));
    assert!(r.bracket.width_with(&mut Context::new(35)?)? <= tol);
    Ok(())
}

#[test]
fn extreme_exponents() -> Result {
    // Both the interval width and the difference of function values overflow.
    let large: D = "9e999999999999999999".parse()?;
    let r = D::brent(-&large, large, 20, &D::ZERO, 1, |_, x| Ok(x.clone()))?;
    assert_eq!(r.stop, BrentStop::Zero);
    assert!(r.estimate.is_zero());

    // A plain (a + b)/2 would overflow here.
    for (lo, hi, root) in [
        (
            "6e999999999999999999",
            "9e999999999999999999",
            "7.5e999999999999999999",
        ),
        (
            "1e-999999999999999999",
            "8e-999999999999999999",
            "2e-999999999999999999",
        ),
        ("-1e1000000000000", "1e-1000000000000", "0"),
    ] {
        let root = root.parse::<D>()?;
        let r = D::brent(lo.parse()?, hi.parse()?, 20, &D::ZERO, 1, |cx, x| {
            Ok(cx.sub(x, &root))
        })?;
        assert_eq!(r.stop, BrentStop::Zero, "{r:?}");
        assert_eq!(r.estimate, root);
    }
    Ok(())
}

#[test]
fn width_and_resolution() -> Result {
    for (hi, stop) in [
        (D::from(2), BrentStop::Tolerance),
        (D::new(2049, 3), BrentStop::Limit),
    ] {
        // Width 1.049 rounds to 1.0 at precision two, but upward to 1.1.
        let r = D::brent(D::ONE, hi, 2, &D::ONE, 0, |cx, x| {
            Ok(cx.sub(x, &D::new(15, 1)))
        })?;
        assert_eq!(r.stop, stop);
    }
    let r = D::brent(D::ONE, D::new(11, 1), 2, &D::ZERO, 8, |cx, x| {
        Ok(cx.sub(x, &D::new(105, 2)))
    })?;
    assert_eq!(r.stop, BrentStop::Resolution);
    assert_eq!(r.iterations, 0);
    assert!(r.bracket.contains(D::new(105, 2)));
    Ok(())
}

#[test]
fn invalid_inputs_and_callback_errors() {
    use ConversionError::{DivisionByZero, Invalid, NonFinite, Range};
    for (a, b, prec, tol, err) in [
        (D::ONE, D::ZERO, 16, D::ZERO, Invalid),
        (D::ZERO, D::ONE, 16, -D::ONE, Invalid),
        (D::ZERO, D::ONE, 0, D::ZERO, Range),
        (D::ZERO, D::ONE, MAX_PRECISION + 1, D::ZERO, Range),
        (D::ZERO, D::INFINITY, 16, D::ZERO, NonFinite),
        (D::NAN, D::ONE, 16, D::ZERO, NonFinite),
        (D::ZERO, D::ONE, 16, D::NAN, NonFinite),
    ] {
        assert_eq!(
            D::brent(a, b, prec, &tol, 10, |_, _| Err(DivisionByZero)),
            Err(err)
        );
    }
    for upper in [D::ONE, D::from(2)] {
        assert_eq!(
            D::brent(D::ONE, upper, 16, &D::ZERO, 10, |_, x| Ok(x.clone())),
            Err(Invalid)
        );
    }
    for (value, err) in [
        (Ok(D::NAN), NonFinite),
        (Ok(D::INFINITY), NonFinite),
        (Err(DivisionByZero), DivisionByZero),
    ] {
        let r = D::brent(-D::ONE, D::ONE, 16, &D::ZERO, 10, |_, x| {
            if x.is_zero() {
                value.clone()
            } else {
                Ok(x.clone())
            }
        });
        assert_eq!(r, Err(err));
    }
}
