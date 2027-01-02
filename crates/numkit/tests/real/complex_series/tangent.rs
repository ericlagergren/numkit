//! Check formal and analytic tangent quotients independently of series division.

use numkit::Context;

use super::{Ball, D, G, P, RealError, Test, Z, check, check_value, corners, g, point, rect};

// T′ = a(1 ± T²) for P = c + az. Match ascending powers.
fn coefficients(t0: G, a: &G, sign: i128, order: usize) -> Test<Vec<G>> {
    let mut terms = vec![t0];
    for k in 0..order {
        let mut next = if k == 0 { g(1, 0) } else { g(0, 0) };
        for (u, v) in terms.iter().zip(terms.iter().rev()) {
            next += (u * v) * g(sign, 0);
        }
        terms.push((next * a).checked_div(&g(k as i128 + 1, 0))?);
    }
    Ok(terms)
}

#[test]
fn ode_at_uncertain_nonreal_center() -> Test {
    let family = P::new(&[
        rect("1.5", "0.5", "-1", "0")?,
        rect("1.005", "0.005", "0.995", "0.005")?,
    ])?;
    let data = include_str!("../complex_tangents.txt");
    for digits in [1, 30] {
        let t = family.tan_series_at(4, digits)?;
        let h = family.tanh_series_at(4, digits)?;
        for (series, index, sign) in [(&t, 0, 1), (&h, 1, -1)] {
            for value in corners(data, (1, 1), index)? {
                for x in [1, 2] {
                    let terms = coefficients(value.clone(), &g(x, -1), sign, 4)?;
                    for (k, c) in terms.iter().enumerate() {
                        check(series, k, c)?;
                    }
                }
            }
        }
    }
    Ok(())
}

// Independent Acb corners at 1, using sine/cosine or exp(±1).
fn witnesses(hyperbolic: bool) -> Test<Vec<G>> {
    let data = include_str!("../complex_functions.txt");
    let (left, right) = if hyperbolic {
        (corners(data, (1, 0), 0)?, corners(data, (-1, 0), 0)?)
    } else {
        (corners(data, (1, 0), 1)?, corners(data, (1, 0), 2)?)
    };
    let mut values = Vec::new();
    for a in &left {
        for b in &right {
            values.push(if hyperbolic {
                (a - b).checked_div(&(a + b))?
            } else {
                a.checked_div(b)?
            });
        }
    }
    Ok(values)
}

#[test]
fn sparse_prefix_on_nonpoint_domain() -> Test {
    // P = az² with a in [−1,1]. At z = 1, a = ±1, compare
    // with the exact prefix evaluated as a Gaussian rational.
    let zero = point(0, 0)?;
    let p = P::new(&[rect("0", "1", "0", "0")?, zero.clone(), zero])?;
    let domain = rect("0", "1", "0", "0.1")?;
    let unit = point(1, 0)?;
    for hyperbolic in [false, true] {
        let values = witnesses(hyperbolic)?;
        let sign = if hyperbolic { -1 } else { 1 };
        for (n, digits) in [(8, 1), (11, 28), (18, 28)] {
            let (t, bound) = if hyperbolic {
                p.truncated_tanh_on(n, &domain, digits)?
            } else {
                p.truncated_tan_on(n, &domain, digits)?
            };
            let formal = if hyperbolic {
                p.tanh_series_at(n, digits)?
            } else {
                p.tan_series_at(n, digits)?
            };
            assert_eq!(t, formal);
            let square = bound.to_rational()?.checked_powi(2)?;
            let pad = Ball::new(D::ZERO, bound)?;
            let error = Z::new(pad.clone(), pad);
            let image = t
                .evaluate_at(&unit, digits)?
                .add_with(&error, &mut Context::new(digits)?)?;
            for a in [-1, 1] {
                let factor = g(a, 0);
                let terms = coefficients(g(0, 0), &factor, sign, n / 2)?;
                let mut prefix = g(0, 0);
                for (k, c) in terms.iter().enumerate() {
                    check(&t, 2 * k, c)?;
                    prefix += c.clone();
                }
                for value in &values {
                    let truth = value * &factor;
                    check_value(&image, &truth)?;
                    assert!((truth - &prefix).norm_sqr() <= square);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn uncertain_complex_center_and_offset_box() -> Test {
    // Includes P = 1 + i − z at z = i/2. Acb at 384 bits, cap 12,
    // tan(P) and (exp(2P) − 1)/(exp(2P) + 1) through degree nine.
    // Round each modulus of the omitted terms up to 12 places.
    let p = P::new(&[
        rect("-1", "0.001", "0", "0.001")?,
        rect("1", "0.001", "1", "0.001")?,
    ])?;
    let domain = rect("0", "0.01", "0.49", "0.01")?;
    let (t, b) = p.truncated_tan_on(9, &domain, 24)?;
    let (h, c) = p.truncated_tanh_on(9, &domain, 24)?;
    assert_eq!(t, p.tan_series_at(9, 24)?);
    assert_eq!(h, p.tanh_series_at(9, 24)?);
    assert!(b >= D::new(314176633, 12) && b < D::ONE);
    assert!(c >= D::new(162728039, 12) && c < D::ONE);
    Ok(())
}

#[test]
fn high_input_and_product_terms() -> Test {
    let zero = point(0, 0)?;
    let unit = point(1, 0)?;
    for hyperbolic in [false, true] {
        // tanh(iw) = i tan(w), with w = 1 + z^64/10.
        let (a, c) = if hyperbolic {
            (rect("0", "0", "0.1", "0")?, point(0, 1)?)
        } else {
            (rect("0.1", "0", "0", "0")?, unit.clone())
        };
        let mut terms = vec![zero.clone(); 65];
        terms[0] = a;
        terms[64] = c;
        let f = P::new(&terms)?;
        let tail = |n| {
            if hyperbolic {
                f.truncated_tanh_on(n, &unit, 24)
            } else {
                f.truncated_tan_on(n, &unit, 24)
            }
        };
        let (q, low) = tail(63)?;
        assert_eq!(q.coefficients().len(), 1);
        // tan(1.1)−tan(1) > 0.407.
        assert!(low > D::new(407, 3));
        let (q, high) = tail(64)?;
        assert_eq!(q.coefficients().len(), 65);
        // tan(1.1)−tan(1)−sec²(1)/10 > 0.064. Omitting
        // T_64 C_64 z^128 would yield a bound below 0.05.
        assert!(high > D::new(64, 3) && high < D::new(125, 3));
    }
    Ok(())
}

#[test]
fn poles_inside_a_constant_or_a_covering_disk() -> Test {
    let zero = point(0, 0)?;
    let z = P::new(&[point(1, 0)?, zero.clone()])?;
    let real = rect("1.57", "0.01", "0", "0")?;
    let imag = rect("0", "0", "1.57", "0.01")?;
    let c = P::new(core::slice::from_ref(&real))?;
    let h = P::new(core::slice::from_ref(&imag))?;
    assert_eq!(c.tan_series_at(0, 24), Err(RealError::Unresolved));
    assert_eq!(h.tanh_series_at(0, 24), Err(RealError::Unresolved));
    assert_eq!(c.truncated_tan_on(0, &zero, 24), Err(RealError::Unresolved));
    assert_eq!(
        h.truncated_tanh_on(0, &zero, 24),
        Err(RealError::Unresolved)
    );
    // Even when the point itself is safe, its disk can contain a pole.
    for domain in [real, imag, point(2, 0)?, point(0, 2)?] {
        assert_eq!(
            z.truncated_tan_on(10, &domain, 20),
            Err(RealError::Unresolved)
        );
        assert_eq!(
            z.truncated_tanh_on(10, &domain, 20),
            Err(RealError::Unresolved)
        );
    }
    let near = P::new(&[
        rect("1e-12", "0", "0", "0")?,
        rect("1.57079632679", "0", "0", "0")?,
    ])?;
    assert!(near.truncated_tan_on(3, &point(1, 0)?, 32)?.1 > D::ZERO);
    Ok(())
}

#[test]
fn constants_zero_radius_and_limits() -> Test {
    let zero = point(0, 0)?;
    let one = point(1, 0)?;
    let constant = P::new(&[point(1, 1)?])?;
    let linear = P::new(&[one.clone(), zero.clone()])?;
    let empty = P::new(&[])?;
    for method in [P::truncated_tan_on, P::truncated_tanh_on] {
        assert_eq!(method(&constant, 0, &one, 24)?.1, D::ZERO);
        assert_eq!(method(&linear, 7, &zero, 16)?.1, D::ZERO);
        assert_eq!(method(&empty, 64, &zero, 4096)?, (empty.clone(), D::ZERO));
        for (order, digits) in [
            (65, 1),
            (usize::MAX, 4096),
            (0, usize::MAX),
            (1, 0),
            (3, usize::MAX),
        ] {
            assert_eq!(
                method(&constant, order, &zero, digits),
                Err(RealError::Limit)
            );
            assert_eq!(linear.tan_series_at(order, digits), Err(RealError::Limit));
            assert_eq!(linear.tanh_series_at(order, digits), Err(RealError::Limit));
        }
    }
    Ok(())
}
