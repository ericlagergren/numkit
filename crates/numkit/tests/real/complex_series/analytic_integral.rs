//! Exponential path integrals against independent primitives and series.
use super::{
    Complex, D, G, P, RealError, Test, check_value, corners, factorial, g, point, power, rect,
};

const EXP: &str = include_str!("../complex_functions.txt");

fn endpoint(x: i32, y: i32) -> Complex<D> {
    Complex::new(D::from(x), D::from(y))
}

fn affine_targets(from: (i32, i32), to: (i32, i32), slope: &G) -> Test<Vec<G>> {
    let mut values = Vec::new();
    let start = corners(EXP, from, 0)?;
    let end = corners(EXP, to, 0)?;
    for a in &start {
        for b in &end {
            values.push((b - a).checked_div(slope)?);
        }
    }
    Ok(values)
}

#[test]
fn affine_primitive_and_uncertain_slopes() -> Test {
    let a = endpoint(-1, 0);
    let b = endpoint(1, 1);
    let shifted = P::new(&[point(1, 0)?, point(0, 1)?])?;
    let broad = P::new(&[rect("0", "1", "0", "1")?, point(0, 0)?])?;
    // For exp(z+i) use the differences of the Acb endpoint values.
    let targets = affine_targets((-1, 1), (1, 2), &g(1, 0))?;
    for p in [1, 16, 36] {
        for order in [0, 8, 16] {
            let value = shifted.integral_exp_between(&a, &b, order, p)?;
            let reverse = shifted.integral_exp_between(&b, &a, order, p)?;
            for target in &targets {
                check_value(&value, target)?;
                check_value(&reverse, &-target)?;
            }
            if p > 1 && order == 16 {
                assert!(value.re.radius() < &D::new(1, 10));
                assert!(value.im.radius() < &D::new(1, 10));
            }
            let image = broad.integral_exp_between(&a, &b, order, p)?;
            // At zero slope the integrand is one.
            check_value(&image, &g(2, 1))?;
            for x in -1..=1 {
                for y in -1..=1 {
                    if x == 0 && y == 0 {
                        continue;
                    }
                    // The primitive of exp(cz) is exp(cz)/c.
                    let slope = g(x.into(), y.into());
                    let samples = affine_targets((-x, -y), (x - y, x + y), &slope)?;
                    for sample in samples {
                        check_value(&image, &sample)?;
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn quadratic_exponential_on_two_axes() -> Test {
    // From −d to d, integrate exp(a z²) by its scalar series. For
    // unit a and d, terms beyond k = 24 sum to less than 4/(51·25!).
    for (x, y) in [(1, 0), (0, 1)] {
        let f = P::new(&[point(x, y)?, point(0, 0)?, point(0, 0)?])?;
        for (u, v) in [(1, 0), (0, 1)] {
            let d = g(u.into(), v.into());
            let arg = g(x.into(), y.into()) * &d * &d;
            let mut target = g(0, 0);
            for k in 0..=24 {
                let divisor = factorial(k) * (2 * k + 1) as i128;
                let term = power(&arg, k) * g(2, 0);
                target += term.checked_div(&g(divisor, 0))?;
            }
            target *= &d;
            let from = endpoint(-u, -v);
            let to = endpoint(u, v);
            for order in [0, 1, 8, 16] {
                let value = f.integral_exp_between(&from, &to, order, 24)?;
                for (s, t) in [(-4, -4), (-4, 4), (4, -4), (4, 4)] {
                    let delta = g(s, t).checked_div(&g(51 * factorial(25), 0))?;
                    check_value(&value, &(&target + delta))?;
                }
                if order == 16 {
                    assert!(value.re.radius() < &D::new(2, 5));
                    assert!(value.im.radius() < &D::new(2, 5));
                }
            }
        }
    }
    Ok(())
}

#[test]
fn short_displacement_empty_polynomial_and_limits() -> Test {
    let f = P::new(&[])?;
    let a = Complex::new("1e40".parse()?, "-1e40".parse()?);
    let b = Complex::new(
        "10000000000000000000000000000000000000001".parse()?,
        "-10000000000000000000000000000000000000002".parse()?,
    );
    let value = f.integral_exp_between(&a, &b, 64, 1)?;
    assert_eq!(value, point(1, -2)?);
    let unit = f.integral_exp_between(&a, &b, 0, 4096)?;
    assert_eq!(unit, point(1, -2)?);
    let g = P::new(&[point(1, 1)?, point(-1, 0)?])?;
    assert_eq!(g.integral_exp_between(&a, &a, 0, 1)?, point(0, 0)?);
    for (n, p) in [(65, 1), (usize::MAX, 1), (0, 0), (1, usize::MAX)] {
        let invalid = g.integral_exp_between(&a, &a, n, p);
        assert_eq!(invalid, Err(RealError::Limit));
    }
    for x in [D::NAN, D::INFINITY, -D::INFINITY] {
        let bad = Complex::new(D::ZERO, x);
        let domain = Err(RealError::Domain);
        assert_eq!(f.integral_exp_between(&bad, &a, 0, 8), domain);
        assert_eq!(f.integral_exp_between(&b, &bad, 0, 8), domain);
    }
    Ok(())
}
