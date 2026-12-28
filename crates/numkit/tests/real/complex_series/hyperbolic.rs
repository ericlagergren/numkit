//! Unrotated Acb exponential witnesses for both hyperbolic series.
use numkit::Context;

use super::{
    Ball, D, G, P, RealError, Test, Z, check, check_value, corners, factorial, g, point, power,
    rect,
};

// Independent witnesses at w from all pairs of corners of exp(±w).
fn witnesses(w: (i32, i32)) -> Test<Vec<(G, G)>> {
    let data = include_str!("../complex_functions.txt");
    let negative = corners(data, (-w.0, -w.1), 0)?;
    let two = g(2, 0);
    let mut result = Vec::new();
    for pos in corners(data, w, 0)? {
        for neg in &negative {
            result.push((
                (&pos - neg).checked_div(&two)?,
                (&pos + neg).checked_div(&two)?,
            ));
        }
    }
    Ok(result)
}

#[test]
fn nonzero_constant_and_unequal_axis_radii() -> Test {
    // For P = c + az, coefficient n is a^n/n! times the corresponding
    // hyperbolic value at c. Odd n interchange the two functions.
    let family = P::new(&[
        rect("1.5", "0.5", "-1", "0")?,
        rect("1", "0", "-0.5", "0.5")?,
    ])?;
    for digits in [1, 36] {
        let (s, c) = family.sinh_cosh_series_at(6, digits)?;
        for y in [-1, 0] {
            let values = witnesses((1, y))?;
            for x in [1, 2] {
                let p = P::new(&[point(x, -1)?, point(1, y)?])?;
                let (sp, cp) = p.sinh_cosh_series_at(6, digits)?;
                for n in 0..=6 {
                    let factor = power(&g(x.into(), -1), n).checked_div(&g(factorial(n), 0))?;
                    for (a, b) in &values {
                        let (u, v) = if n % 2 == 0 { (a, b) } else { (b, a) };
                        let (sh, ch) = (u * &factor, v * &factor);
                        check(&s, n, &sh)?;
                        check(&sp, n, &sh)?;
                        check(&c, n, &ch)?;
                        check(&cp, n, &ch)?;
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn joint_tail_for_uncertain_quadratic_on_offset_box() -> Test {
    // P(z) = (1 + bi)z², b in [−1, 1]. The prefix in w = P(z)
    // ends at floor(order/2), so we can evaluate it exactly.
    let domain = rect("0.5", "0.5", "-0.5", "0.5")?;
    let zero = point(0, 0)?;
    let f = P::new(&[rect("1", "0", "0", "1")?, zero.clone(), zero])?;
    for digits in [1, 24] {
        let mut cx = Context::new(digits)?;
        for order in [0, 1, 2, 7, 12] {
            let (s, c, bound) = f.truncated_sinh_cosh_on(order, &domain, digits)?;
            let (sf, cf) = f.sinh_cosh_series_at(order, digits)?;
            assert_eq!(s, sf);
            assert_eq!(c, cf);
            assert!(bound > D::ZERO);
            let r = bound.to_rational()?;
            let squared = &r * &r;
            let pad = Ball::new(D::ZERO, bound)?;
            let error = Z::new(pad.clone(), pad);
            for (x, y) in [(1, 0), (0, -1), (1, -1)] {
                let z = point(x, y)?;
                let sv = s.evaluate_at(&z, digits)?.add_with(&error, &mut cx)?;
                let cv = c.evaluate_at(&z, digits)?.add_with(&error, &mut cx)?;
                let (u, v) = (x * x - y * y, 2 * x * y);
                for b in [-1, 0, 1] {
                    let w = (u - b * v, v + b * u);
                    let arg = g(w.0.into(), w.1.into());
                    let (mut sh, mut ch) = (g(0, 0), g(0, 0));
                    for k in 0..=order / 2 {
                        let term = power(&arg, k).checked_div(&g(factorial(k), 0))?;
                        if k % 2 == 0 {
                            ch += term;
                        } else {
                            sh += term;
                        }
                    }
                    for (a, b) in witnesses(w)? {
                        check_value(&sv, &a)?;
                        check_value(&cv, &b)?;
                        assert!((&a - &sh).norm_sqr() + (&b - &ch).norm_sqr() <= squared);
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn omitted_terms_affect_the_bound_at_maximum_degree() -> Test {
    let zero = point(0, 0)?;
    let one = point(1, 0)?;
    let mut terms = vec![zero; 65];
    terms[0] = one.clone();
    let f = P::new(&terms)?;
    // P = z^64. At |z| = 1 the residual bound is e up through
    // order 63 and e/2 at order 64.
    let (s, c, low) = f.truncated_sinh_cosh_on(63, &one, 20)?;
    assert!(s.coefficients().is_empty());
    assert_eq!(c.coefficients(), core::slice::from_ref(&one));
    assert!(low > D::new(271, 2) && low < D::new(272, 2));
    let (s, c, high) = f.truncated_sinh_cosh_on(64, &one, 20)?;
    assert_eq!(s, f);
    assert_eq!(c.coefficients(), &[one]);
    assert!(high > D::new(135, 2) && high < D::new(136, 2));
    Ok(())
}

#[test]
fn exact_shortcuts_and_limits() -> Test {
    let zero = point(0, 0)?;
    let constant = P::new(&[point(1, -1)?])?;
    let linear = P::new(&[point(1, 1)?, zero.clone()])?;
    let (s, c, tail) = P::new(&[])?.truncated_sinh_cosh_on(64, &zero, 4096)?;
    assert!(s.coefficients().is_empty());
    assert_eq!(c.coefficients(), &[point(1, 0)?]);
    assert_eq!(tail, D::ZERO);
    assert_eq!(
        constant.truncated_sinh_cosh_on(0, &point(1, 2)?, 8)?.2,
        D::ZERO
    );
    assert_eq!(linear.truncated_sinh_cosh_on(2, &zero, 8)?.2, D::ZERO);
    for (n, p) in [(65, 16), (usize::MAX, 1), (0, 0), (0, 4097)] {
        for f in [&constant, &linear] {
            assert_eq!(f.sinh_cosh_series_at(n, p), Err(RealError::Limit));
            assert_eq!(f.truncated_sinh_cosh_on(n, &zero, p), Err(RealError::Limit));
        }
    }
    for z in [
        rect("2147483649", "0", "0", "0")?,
        rect("0", "0", "-2147483649", "0")?,
    ] {
        let p = P::new(&[z])?;
        assert_eq!(p.sinh_cosh_series_at(0, 20), Err(RealError::Limit));
        assert_eq!(
            p.truncated_sinh_cosh_on(0, &zero, 20),
            Err(RealError::Limit)
        );
    }
    Ok(())
}
