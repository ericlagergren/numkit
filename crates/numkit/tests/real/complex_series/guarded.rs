//! Exact Gaussian geometric and logarithmic witnesses.
use numkit::Context;

use super::{Ball, D, G, P, RealError, Test, Z, corners, g, point, power, rect};

const DATA: &str = include_str!("../complex_log.txt");

pub(super) fn enlarge((q, bound): (P, D), z: &Z, p: usize) -> Test<(Z, D)> {
    let pad = Ball::new(D::ZERO, bound.clone())?;
    let err = Z::new(pad.clone(), pad);
    let image = q.evaluate_at(z, p)?.add_with(&err, &mut Context::new(p)?)?;
    Ok((image, bound))
}

pub(super) fn verify((image, bound): &(Z, D), target: &G, prefix: &G) -> Test {
    let r = bound.to_rational()?;
    assert!((target - prefix).norm_sqr() <= &r * &r);
    for (axis, q) in [(&image.re, &target.re), (&image.im, &target.im)] {
        let center = axis.center().to_rational()?;
        let radius = axis.radius().to_rational()?;
        assert!(&center - &radius <= *q && *q <= center + radius);
    }
    Ok(())
}

#[test]
fn independent_reciprocal_and_acb_log_values() -> Test {
    // P(z) = c + az², c = ±2 ± 2i, a in [−1, 1]² and z in i[−1, 1].
    // At z = i choose a pointing into the same quadrant as c.
    let z = point(0, 1)?;
    let domain = rect("0", "0", "0", "1")?;
    let a = rect("0", "1", "0", "1")?;
    for (s, t) in [(1, 1), (1, -1), (-1, 1), (-1, -1)] {
        let c = (2 * s, 2 * t);
        let base = g(c.0.into(), c.1.into());
        let f = P::new(&[a.clone(), point(0, 0)?, point(c.0, c.1)?])?;
        for p in [1, 16, 36] {
            for order in [0, 1, 2, 5, 10] {
                let recip = enlarge(f.truncated_recip_on(order, &domain, p)?, &z, p)?;
                let log = enlarge(f.truncated_ln_on(order, &domain, p)?, &z, p)?;
                for (x, y) in [(0, 0), (s, 0), (0, t), (s, t)] {
                    let w = (c.0 - x, c.1 - y);
                    let value = g(w.0.into(), w.1.into());
                    let u = g(x.into(), y.into()).checked_div(&base)?;
                    let mut geometric = g(1, 0);
                    let mut correction = g(0, 0);
                    for k in 1..=order / 2 {
                        let term = power(&u, k);
                        geometric += &term;
                        correction += term.checked_div(&g(k as i128, 0))?;
                    }
                    let exact = g(1, 0).checked_div(&value)?;
                    verify(&recip, &exact, &geometric.checked_div(&base)?)?;
                    for origin in corners(DATA, c, 0)? {
                        let prefix = &origin - &correction;
                        for target in corners(DATA, w, 0)? {
                            verify(&log, &target, &prefix)?;
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn high_input_and_empty_log_prefix() -> Test {
    // P(z) = 1 − z⁶⁴/2. The log prefix at order zero is identically
    // zero, but P′ still contributes to the residual.
    let mut terms = vec![point(0, 0)?; 65];
    terms[0] = rect("-0.5", "0", "0", "0")?;
    terms[64] = point(1, 0)?;
    let f = P::new(&terms)?;
    let z = point(0, 1)?;
    let (q, bound) = f.truncated_ln_on(0, &z, 24)?;
    assert!(q.coefficients().is_empty());
    assert_eq!(bound, D::ONE);
    assert_eq!(f.truncated_recip_on(0, &z, 24)?.1, D::ONE);
    assert_eq!(f.truncated_ln_on(64, &z, 24)?.1, D::new(25, 2));
    assert_eq!(f.truncated_recip_on(64, &z, 24)?.1, D::new(5, 1));
    Ok(())
}

#[test]
fn strict_clearance_from_cut_and_pole() -> Test {
    let z = point(1, 0)?;
    let inside = rect("0.999", "0", "0", "0")?;
    let negative = P::new(&[point(0, -1)?, point(-2, 1)?])?;
    let positive = P::new(&[point(0, -1)?, point(2, 1)?])?;
    let pole = P::new(&[point(-1, 0)?, point(1, 0)?])?;
    // The unequal residual indices i = 1, j = 4 give weight 4/5.
    let half = rect("0.5", "0", "0", "0")?;
    let tail = pole.truncated_ln_on(4, &half, 24)?.1;
    assert!(tail > D::new(1249, 5) && tail < D::new(1251, 5));
    let zero = point(0, 0)?;
    assert_eq!(pole.truncated_recip_on(4, &zero, 24)?.1, D::ZERO);
    assert_eq!(pole.truncated_ln_on(4, &zero, 24)?.1, D::ZERO);
    for order in [0, 4] {
        let unknown = Err(RealError::Unresolved);
        assert_eq!(negative.truncated_ln_on(order, &z, 20), unknown);
        assert_eq!(pole.truncated_recip_on(order, &z, 20), unknown);
        assert_eq!(pole.truncated_ln_on(order, &z, 20), unknown);
        assert!(negative.truncated_ln_on(order, &inside, 20)?.1 > D::ZERO);
        assert!(negative.truncated_recip_on(order, &z, 20)?.1 > D::ZERO);
        assert!(positive.truncated_ln_on(order, &z, 20)?.1 > D::ZERO);
        assert!(pole.truncated_recip_on(order, &inside, 20)?.1 > D::ZERO);
        // The argument −1 is harmless, but the enclosing disk also
        // includes the pole at 1.
        let away = point(-1, 0)?;
        assert_eq!(pole.truncated_recip_on(order, &away, 20), unknown);
    }
    Ok(())
}

#[test]
fn constants_and_shortcuts_still_check_domains_and_limits() -> Test {
    let zero = point(0, 0)?;
    let one = point(1, 0)?;
    let c = P::new(&[point(-2, -1)?])?;
    let cut = P::new(&[point(-1, 0)?])?;
    let empty = P::new(&[])?;
    let touch = P::new(&[rect("1", "1", "0", "0")?])?;
    assert_eq!(c.truncated_ln_on(0, &one, 16)?.1, D::ZERO);
    assert_eq!(c.truncated_recip_on(0, &one, 16)?.1, D::ZERO);
    let bad = P::new(&[rect("-2", "1", "-1", "1")?])?;
    let fail = Err(RealError::Domain);
    assert_eq!(cut.truncated_ln_on(0, &zero, 16), fail);
    assert_eq!(empty.truncated_recip_on(0, &zero, 16), fail);
    let uncertain = Err(RealError::Unresolved);
    assert_eq!(bad.truncated_ln_on(0, &zero, 16), uncertain);
    assert_eq!(touch.truncated_ln_on(0, &zero, 16), uncertain);
    assert_eq!(touch.truncated_recip_on(0, &zero, 16), uncertain);
    for (n, p) in [(65, 1), (usize::MAX, 2), (0, 0), (0, usize::MAX)] {
        let limit = Err(RealError::Limit);
        assert_eq!(c.truncated_ln_on(n, &zero, p), limit);
        assert_eq!(c.truncated_recip_on(n, &zero, p), limit);
    }
    Ok(())
}
