//! Direct Taylor witnesses for complex exponential tails.
use numkit::Context;

use super::{
    Ball, D, P, RealError, Test, Z, check_value, corners, factorial, g, point, power, rect,
};

#[test]
fn gaussian_quadratic_and_acb_values() -> Test {
    // P(z) = az². The corners and center of both squares give Gaussian
    // integers P(z) in the Acb grid [−2, 2]².
    let domain = rect("0", "1", "0", "1")?;
    let zero = point(0, 0)?;
    let f = P::new(&[domain.clone(), zero.clone(), zero])?;
    let data = include_str!("../complex_functions.txt");
    for p in [1, 12, 36] {
        let mut cx = Context::new(p)?;
        for order in [0, 1, 2, 5, 10] {
            let (q, bound) = f.truncated_exp_on(order, &domain, p)?;
            assert_eq!(q, f.exp_series_at(order, p)?);
            assert!(bound > D::ZERO);
            let r = bound.to_rational()?;
            let squared = &r * &r;
            let pad = Ball::new(D::ZERO, bound)?;
            let error = Z::new(pad.clone(), pad);
            for x in -1..=1 {
                for y in -1..=1 {
                    let input = point(x, y)?;
                    let value = q.evaluate_at(&input, p)?.add_with(&error, &mut cx)?;
                    let (u, v) = (x * x - y * y, 2 * x * y);
                    for (a, b) in [(0, 0), (-1, -1), (-1, 1), (1, -1), (1, 1)] {
                        let w = (a * u - b * v, a * v + b * u);
                        let arg = g(w.0.into(), w.1.into());
                        let mut prefix = g(0, 0);
                        for k in 0..=order / 2 {
                            prefix += power(&arg, k).checked_div(&g(factorial(k), 0))?;
                        }
                        for target in corners(data, w, 0)? {
                            let diff = &target - &prefix;
                            assert!(diff.norm_sqr() <= squared);
                            check_value(&value, &target)?;
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn known_majorants_and_maximum_degree() -> Test {
    let i = point(0, 1)?;
    let zero = point(0, 0)?;
    let f = P::new(&[point(1, 0)?, zero.clone()])?;
    // exp(z) through degree 8 has majorant e/9! on the unit disk.
    let (_, bound) = f.truncated_exp_on(8, &i, 24)?;
    assert!(bound > "7.49e-6".parse::<D>()? && bound < "7.50e-6".parse::<D>()?);

    // The only high product in P'Q with P = z⁶⁴ and Q = 1 + z⁶⁴
    // contributes degree 128 after integration. The bound is e/2.
    let mut terms = vec![zero; 65];
    terms[0] = point(1, 0)?;
    let high = P::new(&terms)?;
    let (q, bound) = high.truncated_exp_on(64, &i, 24)?;
    assert_eq!(q.coefficients().len(), 65);
    assert!(bound > D::new(135, 2) && bound < D::new(136, 2));
    // At order zero, the high input term multiplies the constant of Q.
    let (_, constant) = high.truncated_exp_on(0, &i, 24)?;
    assert!(constant > D::new(271, 2) && constant < D::new(272, 2));
    Ok(())
}

#[test]
fn shortcuts_preserve_resource_checks() -> Test {
    let zero = point(0, 0)?;
    let input = rect("2", "0.5", "-1", "0.5")?;
    let constant = P::new(core::slice::from_ref(&input))?;
    let linear = P::new(&[point(0, 1)?, point(1, 0)?])?;
    assert_eq!(constant.truncated_exp_on(0, &input, 16)?.1, D::ZERO);
    assert_eq!(linear.truncated_exp_on(2, &zero, 16)?.1, D::ZERO);
    for (order, p) in [(65, 1), (usize::MAX, 1), (0, 0), (0, usize::MAX)] {
        for f in [&constant, &linear] {
            assert_eq!(f.truncated_exp_on(order, &zero, p), Err(RealError::Limit));
        }
    }
    Ok(())
}
