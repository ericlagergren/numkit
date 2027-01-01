//! Independent binomial expansions with Acb point constants.
use numkit::{
    Ball, Complex, Decimal as D, Rational as Q,
    real::{ComplexBallPolynomial as P, RealError},
};

#[path = "complex_series/guarded.rs"]
mod guarded;
#[path = "complex_series/roots.rs"]
mod roots;

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;
type Z = Complex<Ball<D>>;
type G = Complex<Q>;

#[path = "complex_series/inverse_tangents.rs"]
mod inverse_tangents;

fn rect(x: &str, r: &str, y: &str, s: &str) -> Test<Z> {
    Ok(Z::new(
        Ball::new(x.parse()?, r.parse()?)?,
        Ball::new(y.parse()?, s.parse()?)?,
    ))
}

fn point(x: i32, y: i32) -> Test<Z> {
    Ok(Z::new(
        Ball::new(D::from(x), D::ZERO)?,
        Ball::new(D::from(y), D::ZERO)?,
    ))
}

fn g(x: i128, y: i128) -> G {
    G::new(Q::from_integer(x), Q::from_integer(y))
}

fn power(x: &G, n: usize) -> G {
    (0..n).fold(g(1, 0), |p, _| p * x)
}

fn factorial(n: usize) -> i128 {
    (1..=n as i128).product()
}

// For h = (1+i)z + (−1+2i)z², find coefficient n of h^j
// by choosing n−j quadratic factors among j factors.
fn binomial(n: usize, j: usize) -> G {
    let k = n - j;
    let choices = factorial(j) / (factorial(k) * factorial(j - k));
    g(choices, 0) * power(&g(1, 1), j - k) * power(&g(-1, 2), k)
}

fn corners(data: &str, c: (i32, i32), function: usize) -> Test<Vec<G>> {
    let prefix = format!("{} {} ", c.0, c.1);
    let row = data
        .lines()
        .find_map(|l| l.strip_prefix(prefix.as_str()))
        .ok_or("missing reference")?;
    let mut fields = row.split_whitespace().skip(4 * function);
    let mut next = || -> Test<Q> {
        Ok(fields
            .next()
            .ok_or("missing endpoint")?
            .parse::<D>()?
            .to_rational()?)
    };
    let (a, b, c, d) = (next()?, next()?, next()?, next()?);
    Ok(vec![
        G::new(a.clone(), c.clone()),
        G::new(a, d.clone()),
        G::new(b.clone(), c),
        G::new(b, d),
    ])
}

// Independent coefficients by substituting h into the ordinary scalar
// series about c. Only the transcendental constants need Acb bounds.
fn references(c: (i32, i32), n: usize) -> Test<[Vec<G>; 5]> {
    let values = include_str!("complex_functions.txt");
    let exp = corners(values, c, 0)?;
    let sin = corners(values, c, 1)?;
    let cos = corners(values, c, 2)?;
    let z = g(c.0.into(), c.1.into());
    let (mut r, mut l, mut e, mut s, mut t) = (g(0, 0), g(0, 0), g(0, 0), g(0, 0), g(0, 0));
    for j in n.div_ceil(2)..=n {
        let h = binomial(n, j);
        let signed = if j.is_multiple_of(2) { h.clone() } else { -&h };
        r += signed.checked_div(&power(&z, j + 1))?;
        if j != 0 {
            l -= signed.checked_div(&(g(j as i128, 0) * power(&z, j)))?;
        }
        let term = h.checked_div(&g(factorial(j), 0))?;
        e += &term;
        match j % 4 {
            0 => t += term,
            1 => s += term,
            2 => t -= term,
            _ => s -= term,
        }
    }
    let mut si = Vec::new();
    let mut co = Vec::new();
    for u in &sin {
        for v in &cos {
            si.push(u * &t + v * &s);
            co.push(v * &t - u * &s);
        }
    }
    Ok([
        vec![r],
        if n == 0 {
            corners(include_str!("complex_log.txt"), c, 0)?
        } else {
            vec![l]
        },
        exp.iter().map(|x| x * &e).collect(),
        si,
        co,
    ])
}

fn images(constant: Z, order: usize, digits: usize) -> Test<[P; 5]> {
    let f = P::new(&[point(-1, 2)?, point(1, 1)?, constant])?;
    let (sin, cos) = f.sin_cos_series_at(order, digits)?;
    Ok([
        f.recip_series_at(order, digits)?,
        f.ln_series_at(order, digits)?,
        f.exp_series_at(order, digits)?,
        sin,
        cos,
    ])
}

fn check(p: &P, n: usize, q: &G) -> Test {
    let zero = point(0, 0)?;
    let c = p.coefficients().iter().nth_back(n).unwrap_or(&zero);
    check_value(c, q)
}

fn check_value(c: &Z, q: &G) -> Test {
    for (axis, target) in [(&c.re, &q.re), (&c.im, &q.im)] {
        let mid = axis.center().to_rational()?;
        let radius = axis.radius().to_rational()?;
        assert!(
            &mid - &radius <= *target && *target <= mid + radius,
            "{target} outside {axis}"
        );
    }
    Ok(())
}

#[test]
fn independent_binomial_coefficients_and_acb_constants() -> Test {
    for digits in [1, 16, 60] {
        let broad = images(rect("1.5", "0.5", "1.5", "0.5")?, 6, digits)?;
        for c in [(1, 1), (1, 2), (2, 1), (2, 2), (-1, -1)] {
            let points = images(point(c.0, c.1)?, 6, digits)?;
            for n in 0..=6 {
                for (k, witnesses) in references(c, n)?.iter().enumerate() {
                    for q in witnesses {
                        check(&points[k], n, q)?;
                        if c.0 > 0 {
                            check(&broad[k], n, q)?;
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[path = "complex_series/analytic_integral.rs"]
mod analytic_integral;
#[path = "complex_series/paired_integrals.rs"]
mod paired_integrals;

#[test]
fn poles_and_nonanalytic_cut_including_order_zero() -> Test {
    for n in [0, 4] {
        for c in [point(0, 0)?, point(-1, 0)?, rect("-1", "1", "0", "0")?] {
            let p = P::new(&[point(1, 1)?, c])?;
            assert_eq!(p.ln_series_at(n, 18), Err(RealError::Domain));
        }
        let zero = P::new(&[])?;
        assert_eq!(zero.recip_series_at(n, 18), Err(RealError::Domain));
        assert_eq!(zero.exp_series_at(n, 18)?.coefficients(), &[point(1, 0)?]);
        let (s, t) = zero.sin_cos_series_at(n, 18)?;
        assert_eq!(s, zero);
        assert_eq!(t.coefficients(), &[point(1, 0)?]);
        let wide = P::new(&[point(0, 1)?, rect("0", "1", "0", "1")?])?;
        assert_eq!(wide.recip_series_at(n, 18), Err(RealError::Unresolved));
        assert_eq!(wide.ln_series_at(n, 18), Err(RealError::Unresolved));
        // The entire functions admit the choice f(z) = iz inside this box.
        let exp = wide.exp_series_at(n, 18)?;
        let (sin, cos) = wide.sin_cos_series_at(n, 18)?;
        check(&exp, 0, &g(1, 0))?;
        check(&sin, 0, &g(0, 0))?;
        check(&cos, 0, &g(1, 0))?;
        if n > 0 {
            check(&exp, 1, &g(0, 1))?;
            check(&sin, 1, &g(0, 1))?;
            check(&cos, 1, &g(0, 0))?;
        }
        let touch = P::new(&[rect("-2", "1", "0.25", "0.25")?])?;
        assert_eq!(touch.ln_series_at(n, 18), Err(RealError::Unresolved));
        assert!(!touch.recip_series_at(n, 18)?.coefficients().is_empty());
        let lower = P::new(&[point(1, 0)?, rect("-2", "1", "-1e-25", "0")?])?;
        assert!(!lower.ln_series_at(n, 18)?.coefficients().is_empty());
    }
    Ok(())
}

#[test]
fn constant_order_limits_and_geometric_series() -> Test {
    let f = P::new(&[point(0, -1)?, point(1, 0)?])?;
    let q = f.recip_series_at(64, 24)?;
    assert_eq!(q.coefficients().len(), 65);
    for (k, term) in q.coefficients().iter().rev().enumerate() {
        let (a, b) = [(1, 0), (0, 1), (-1, 0), (0, -1)][k % 4];
        assert_eq!(term, &point(a, b)?);
    }
    assert_eq!(f.recip_series_at(0, 24)?.coefficients(), &[point(1, 0)?]);
    assert!(f.ln_series_at(0, 24)?.coefficients().is_empty());
    for (order, p) in [(65, 1), (usize::MAX, 2), (1, 0), (1, usize::MAX)] {
        assert_eq!(f.recip_series_at(order, p), Err(RealError::Limit));
        assert_eq!(f.exp_series_at(order, p), Err(RealError::Limit));
        assert_eq!(f.ln_series_at(order, p), Err(RealError::Limit));
        assert_eq!(f.sin_cos_series_at(order, p), Err(RealError::Limit));
    }
    Ok(())
}

#[path = "complex_series/circular.rs"]
mod circular;
#[path = "complex_series/exponential.rs"]
mod exponential;
#[path = "complex_series/hyperbolic.rs"]
mod hyperbolic;
#[path = "complex_series/tangent.rs"]
mod tangent;
