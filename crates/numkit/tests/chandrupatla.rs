//! Trial sequences and sign-bracket checks for Chandrupatla's method.
#![cfg(feature = "solve")]

use numkit::{
    BracketStop, BracketedRoot, Context,
    ConversionError::{Inexact, Invalid, NonFinite},
    Decimal as D, Status,
};
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn scipy_quadratic_probes() -> Test {
    // scipy.optimize.elementwise.find_root 1.17.0, all tolerances zero,
    // x² - 2 on [0,2], maxiter=6. The first quadratic probe is 148/105.
    let reference = [
        0.,
        2.,
        1.,
        1.5,
        1.4095238095238096,
        1.4142641817017396,
        1.4142135574926131,
        core::f64::consts::SQRT_2,
    ];
    let mut seen = Vec::new();
    let result: BracketedRoot = D::chandrupatla(D::ZERO, D::from(2), 50, &D::ZERO, 6, |cx, x| {
        assert_eq!(cx.precision(), 50);
        assert_eq!(cx.status(), Status::EMPTY);
        seen.push(x.to_f64().value());
        let square = cx.mul(x, x);
        cx.raise(Status::INEXACT);
        Ok(cx.sub(&square, &D::from(2)))
    })?;
    assert_eq!(result.stop, BracketStop::Limit);
    assert_eq!(result.iterations, 6);
    assert_eq!(seen.len(), reference.len());
    for (x, y) in seen.iter().zip(reference) {
        assert!((x - y).abs() < 2e-15, "{seen:?}");
    }
    Ok(())
}

#[test]
fn bracket_contracts_for_each_budget_and_sign_orientation() -> Test {
    let target = D::from(7);
    let mut exact = Context::UNLIMITED;
    for neg in [false, true] {
        let mut width = D::from(4);
        for limit in 0..=11 {
            let mut calls = 0;
            let r = D::chandrupatla(D::ZERO, D::from(4), 42, &D::ZERO, limit, |_, x| {
                calls += 1;
                let square = exact.mul(x, x);
                let y = exact.sub(&square, &target);
                Ok(if neg { -y } else { y })
            })?;
            assert_eq!(calls, r.iterations + 2);
            let (a, b) = r.bracket.as_bounds();
            assert!(exact.mul(a, a) < target);
            assert!(exact.mul(b, b) > target);
            let next = exact.sub(b, a);
            assert!(next <= width);
            width = next;
            let y = exact.mul(&r.estimate, &r.estimate);
            let residual = exact.sub(&y, &target);
            assert_eq!(r.residual, if neg { -residual } else { residual });
        }
    }
    Ok(())
}

#[test]
fn cosine_fixed_point_and_flat_sign_change() -> Test {
    let mut guard = Context::new(95)?;
    let tol = D::new(1, 31);
    let r = D::chandrupatla(D::ZERO, D::ONE, 55, &tol, 50, |cx, x| {
        let cos = guard.cos(x);
        Ok(cx.sub(&cos, x))
    })?;
    let known="0.73908513321516064165531208767387340401341175890075746496568063577328465488354759459937610693176653".parse::<D>()?;
    assert_eq!(r.stop, BracketStop::Tolerance);
    assert!(r.bracket.contains(known));
    assert!(r.bracket.width_with(&mut guard)? <= tol);
    // Repeated ordinates send the interpolation test to bisection.
    let step = D::chandrupatla(D::ZERO, D::ONE, 20, &D::ZERO, 4, |_, x| {
        Ok(if x < &D::new(6, 1) { -D::ONE } else { D::ONE })
    })?;
    assert_eq!(step.stop, BracketStop::Limit);
    assert_eq!(
        step.bracket.into_bounds(),
        (D::new(5625, 4), D::new(625, 3))
    );
    Ok(())
}

#[test]
fn zero_budget_endpoint_and_resolution() -> Test {
    let result = D::chandrupatla(D::ZERO, D::ONE, 4, &D::ZERO, 0, |_, x| Ok(x.clone()))?;
    assert_eq!(result.stop, BracketStop::Zero);
    assert_eq!(result.iterations, 0);
    let r = D::chandrupatla(D::ONE, D::from(2), 1, &D::ZERO, 5, |_, x| {
        Ok(x - &D::new(15, 1))
    })?;
    assert_eq!(r.stop, BracketStop::Resolution);
    assert_eq!(r.iterations, 0);
    Ok(())
}

#[test]
fn validate_arguments_and_propagate_callbacks() {
    assert_eq!(
        D::chandrupatla(D::ONE, D::ZERO, 16, &D::ZERO, 2, |_, _| panic!()),
        Err(Invalid)
    );
    assert_eq!(
        D::chandrupatla(D::ZERO, D::ONE, 16, &-D::ONE, 2, |_, _| panic!()),
        Err(Invalid)
    );
    assert_eq!(
        D::chandrupatla(D::ZERO, D::ONE, 16, &D::ZERO, 2, |_, _| Ok(D::ONE)),
        Err(Invalid)
    );
    assert_eq!(
        D::chandrupatla(D::ZERO, D::ONE, 16, &D::ZERO, 2, |_, _| Ok(D::NAN)),
        Err(NonFinite)
    );
    assert_eq!(
        D::chandrupatla(D::ZERO, D::ONE, 16, &D::ZERO, 2, |_, _| Err(Inexact)),
        Err(Inexact)
    );
}
