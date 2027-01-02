//! Gaussian Taylor witnesses for paired sine and cosine tails.
use numkit::Context;

use super::{
    Ball, D, G, P, Q, RealError, Test, Z, check_value, corners, factorial, g, point, power, rect,
};

const DATA: &str = include_str!("../complex_functions.txt");

fn prefixes(w: (i32, i32), order: usize) -> Test<(G, G)> {
    let arg = g(w.0.into(), w.1.into());
    let (mut sin, mut cos) = (g(0, 0), g(0, 0));
    for k in 0..=order / 2 {
        let term = power(&arg, k).checked_div(&g(factorial(k), 0))?;
        match k % 4 {
            0 => cos += term,
            1 => sin += term,
            2 => cos -= term,
            _ => sin -= term,
        }
    }
    Ok((sin, cos))
}

#[test]
fn gaussian_quadratic_and_acb_values() -> Test {
    // P(z) = az² with a and z in [−1, 1]². The scalar prefix at w = az²
    // has degree floor(order/2). Test all pairs of Acb target corners.
    let domain = rect("0", "1", "0", "1")?;
    let zero = point(0, 0)?;
    let f = P::new(&[domain.clone(), zero.clone(), zero])?;
    for p in [1, 12, 36] {
        let mut cx = Context::new(p)?;
        for order in [0, 1, 2, 5, 10] {
            let (sin, cos, bound) = f.truncated_sin_cos_on(order, &domain, p)?;
            let (s, c) = f.sin_cos_series_at(order, p)?;
            assert_eq!(sin, s);
            assert_eq!(cos, c);
            assert!(bound > D::ZERO);
            let r = bound.to_rational()?;
            let squared = &r * &r;
            let pad = Ball::new(D::ZERO, bound)?;
            let error = Z::new(pad.clone(), pad);
            for x in -1..=1 {
                for y in -1..=1 {
                    let input = point(x, y)?;
                    let sv = sin.evaluate_at(&input, p)?.add_with(&error, &mut cx)?;
                    let cv = cos.evaluate_at(&input, p)?.add_with(&error, &mut cx)?;
                    let (u, v) = (x * x - y * y, 2 * x * y);
                    for (a, b) in [(0, 0), (-1, -1), (-1, 1), (1, -1), (1, 1)] {
                        let w = (a * u - b * v, a * v + b * u);
                        let (sp, cp) = prefixes(w, order)?;
                        let targets = corners(DATA, w, 2)?;
                        for st in corners(DATA, w, 1)? {
                            check_value(&sv, &st)?;
                            let ds = (&st - &sp).norm_sqr();
                            for ct in &targets {
                                check_value(&cv, ct)?;
                                assert!(&ds + (ct - &cp).norm_sqr() <= squared);
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn imaginary_growth_needs_amplification() -> Test {
    // At order zero P(z) = i + iz gives M = e(|sin i| + |cos i|) = e².
    // The actual joint error at z = 1 exceeds e.
    let i = point(0, 1)?;
    let f = P::new(&[i.clone(), i])?;
    let (_, _, bound) = f.truncated_sin_cos_on(0, &point(1, 0)?, 24)?;
    assert!(bound > D::new(738, 2) && bound < D::new(740, 2));
    // Lower bounds for the changes in Im(sin) and Re(cos) alone
    // give joint norm above sqrt(2.4² + 2.2²) > e.
    for a in corners(DATA, (0, 1), 1)? {
        for b in corners(DATA, (0, 2), 1)? {
            assert!(&b.im - &a.im > D::new(24, 1).to_rational()?);
        }
    }
    for a in corners(DATA, (0, 1), 2)? {
        for b in corners(DATA, (0, 2), 2)? {
            assert!(&b.re - &a.re > D::new(22, 1).to_rational()?);
        }
    }
    Ok(())
}

#[test]
fn unequal_degrees_and_maximum_product() -> Test {
    let i = point(0, 1)?;
    let zero = point(0, 0)?;
    let f = P::new(&[point(1, 0)?, zero.clone()])?;
    // For P = z and unit radius, only the higher of the two series
    // contributes to the residual, giving e/(order+1)!.
    for order in 0..=64 {
        let (s, c, bound) = f.truncated_sin_cos_on(order, &i, 24)?;
        let odd = order % 2;
        assert_eq!(s.coefficients().len(), order + odd);
        assert_eq!(c.coefficients().len(), order + 1 - odd);
        let mut scaled = bound.to_rational()?;
        for k in 1..=order + 1 {
            scaled *= Q::from_integer(k as i128);
        }
        assert!(scaled > D::new(271, 2).to_rational()?);
        assert!(scaled < D::new(272, 2).to_rational()?);
    }
    let mut terms = vec![zero; 65];
    terms[0] = point(1, 0)?;
    let high = P::new(&terms)?;
    let (s, c, bound) = high.truncated_sin_cos_on(64, &i, 24)?;
    assert_eq!(s.coefficients().len(), 65);
    assert_eq!(c.coefficients().len(), 1);
    assert!(bound > D::new(135, 2) && bound < D::new(136, 2));
    Ok(())
}

#[test]
fn shortcuts_preserve_resource_checks() -> Test {
    let zero = point(0, 0)?;
    let input = rect("2", "0.5", "-1", "0.5")?;
    let constant = P::new(core::slice::from_ref(&input))?;
    let linear = P::new(&[point(0, 1)?, point(1, 0)?])?;
    assert_eq!(constant.truncated_sin_cos_on(0, &input, 16)?.2, D::ZERO);
    assert_eq!(linear.truncated_sin_cos_on(2, &zero, 16)?.2, D::ZERO);
    for (order, p) in [(65, 1), (usize::MAX, 1), (0, 0), (0, usize::MAX)] {
        for f in [&constant, &linear] {
            assert_eq!(
                f.truncated_sin_cos_on(order, &zero, p),
                Err(RealError::Limit)
            );
        }
    }
    Ok(())
}
