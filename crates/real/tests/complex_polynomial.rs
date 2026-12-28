//! Independent Gaussian rational witnesses and exact polynomial identities.
use numkit::{Ball, Complex, Decimal as D, Rational as Q};
use numkit_real::{ComplexBallPolynomial as P, RealError};

#[path = "complex_polynomial/integral.rs"]
mod integral;
#[path = "complex_polynomial/winding.rs"]
mod winding;

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;
type Z = Complex<Ball<D>>;
type Gaussian = Complex<Q>;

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

fn endpoints(b: &Ball<D>) -> Test<[Q; 2]> {
    let c = b.center().to_rational()?;
    let r = b.radius().to_rational()?;
    Ok([&c - &r, c + r])
}

fn samples(z: &Z) -> Test<Vec<Gaussian>> {
    let mut result = vec![Gaussian::new(
        z.re.center().to_rational()?,
        z.im.center().to_rational()?,
    )];
    for x in endpoints(&z.re)? {
        for y in endpoints(&z.im)? {
            result.push(Gaussian::new(x.clone(), y));
        }
    }
    Ok(result)
}

// Check the stored center and radius exactly, independently of the
// production decimal endpoint rounding and containment methods.
fn check(z: &Z, w: &Gaussian) -> Test {
    for (axis, q) in [(&z.re, &w.re), (&z.im, &w.im)] {
        let [lo, hi] = endpoints(axis)?;
        assert!(&lo <= q && q <= &hi, "{q} outside {axis}");
    }
    Ok(())
}

fn check_coefficients(p: &P, expected: &[Gaussian]) -> Test {
    assert_eq!(p.coefficients().len(), expected.len());
    for (box_value, exact) in p.coefficients().iter().zip(expected) {
        check(box_value, exact)?;
    }
    Ok(())
}

#[path = "complex_polynomial/disk.rs"]
mod disk;
#[path = "complex_polynomial/graeffe.rs"]
mod graeffe;

#[test]
fn exact_gaussian_witnesses() -> Test {
    // f(z) = az² + bz + c and g(z) = dz + e. Choose independent
    // corners and centers for a, b, c and e, including the argument z = e.
    let a = rect("0", "0.1", "0.25", "0.25")?;
    let b = rect("1", "0.3", "-0.5", "0.2")?;
    let c = rect("0.5", "0.25", "0", "0.4")?;
    let d = rect("-0.5", "0", "1.25", "0")?;
    let e = rect("1", "0.125", "-0.2", "0.5")?;
    let f = P::new(&[a.clone(), b.clone(), c.clone()])?;
    let g = P::new(&[d.clone(), e.clone()])?;
    let (a_points, b_points, c_points, e_points) =
        (samples(&a)?, samples(&b)?, samples(&c)?, samples(&e)?);
    let d = &Gaussian::new(Q::new(-1, 2)?, Q::new(5, 4)?);
    for p in [1, 5, 24] {
        let (value, slope) = f.evaluate_with_derivative_at(&e, p)?;
        assert_eq!(value, f.evaluate_at(&e, p)?);
        let sum = f.add_at(&g, p)?;
        let diff = f.sub_at(&g, p)?;
        let product = f.mul_at(&g, p)?;
        let composed = f.compose_at(&g, p)?;
        let shifted = f.taylor_shift_at(&e, p)?;
        for order in 0..=3 {
            assert_eq!(
                f.mul_truncated_at(&g, order, p)?.coefficients(),
                &product.coefficients()[3 - order..]
            );
        }
        for a in &a_points {
            for b in &b_points {
                for c in &c_points {
                    for e in &e_points {
                        let ae = a * e;
                        let derivative = &ae + &ae + b;
                        let result = a * (e * e) + b * e + c;
                        check(&value, &result)?;
                        check(&slope, &derivative)?;
                        check_coefficients(&sum, &[a.clone(), b + d, c + e])?;
                        check_coefficients(&diff, &[a.clone(), b - d, c - e])?;
                        check_coefficients(&product, &[a * d, &ae + b * d, b * e + c * d, c * e])?;
                        check_coefficients(
                            &composed,
                            &[a * (d * d), d * &derivative, result.clone()],
                        )?;
                        check_coefficients(&shifted, &[a.clone(), derivative, result])?;
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn exact_composition_degree_drops_and_constants() -> Test {
    let zero = point(0, 0)?;
    let one = point(1, 0)?;
    let i = point(0, 1)?;
    let f = P::new(&[
        one.clone(),
        zero.clone(),
        one.clone(),
        zero.clone(),
        one.clone(),
    ])?;
    let g = P::new(&[one.clone(), zero.clone(), i.clone()])?;
    // (z² + i)⁴ + (z² + i)² + 1.
    let expected = P::new(&[
        one.clone(),
        zero.clone(),
        point(0, 4)?,
        zero.clone(),
        point(-5, 0)?,
        zero.clone(),
        point(0, -2)?,
        zero.clone(),
        one.clone(),
    ])?;
    assert_eq!(f.compose_at(&g, 8)?, expected);
    let empty = P::new(&[])?;
    assert_eq!(f.sub_at(&f, 8)?, empty);
    assert_eq!(P::new(&[zero.clone(), zero.clone()])?, empty);
    assert_eq!(
        P::new(&[zero.clone(), zero.clone(), i.clone()])?.coefficients(),
        core::slice::from_ref(&i)
    );
    assert_eq!(f.compose_at(&empty, 8)?.coefficients(), &[one]);
    assert_eq!(empty.compose_at(&g, 8)?, empty);
    assert_eq!(
        empty.evaluate_with_derivative_at(&i, 8)?,
        (zero.clone(), zero)
    );
    // Two independent copies of a non-singleton coefficient can differ.
    let uncertain = rect("0", "0.1", "0", "0.2")?;
    let p = P::new(&[uncertain.clone(), i])?;
    let delta = p.sub_at(&p, 12)?;
    assert_eq!(delta.coefficients().len(), 2);
    assert!(delta.coefficients()[0].contains_box(&uncertain));
    Ok(())
}

#[path = "complex_polynomial/radius.rs"]
mod radius;

#[test]
fn maximum_degree_precision_and_truncation() -> Test {
    let zero = point(0, 0)?;
    let one = point(1, 0)?;
    let i = point(0, 1)?;
    let mut coefficients = vec![zero; 66];
    assert_eq!(P::new(&coefficients), Err(RealError::Limit));
    coefficients.pop();
    coefficients[0] = one.clone();
    let f = P::new(&coefficients)?;
    let g = P::new(&[one.clone(), i.clone(), one.clone()])?;
    let empty = P::new(&[])?;
    assert_eq!(
        f.evaluate_with_derivative_at(&i, 12)?,
        (one, point(0, -64)?)
    );
    assert_eq!(f.mul_at(&g, 12), Err(RealError::Limit));
    assert_eq!(f.compose_at(&g, 12), Err(RealError::Limit));
    assert_eq!(f.mul_at(&empty, 12)?, empty);
    assert_eq!(f.mul_truncated_at(&g, 64, 12)?, f);
    assert_eq!(f.mul_truncated_at(&f, 64, 12)?, empty);
    assert_eq!(f.mul_truncated_at(&g, 65, 12), Err(RealError::Limit));
    assert_eq!(
        empty.mul_truncated_at(&empty, usize::MAX, 12),
        Err(RealError::Limit)
    );
    for p in [0, 4097, usize::MAX] {
        assert_eq!(empty.add_at(&empty, p), Err(RealError::Limit));
        assert_eq!(empty.mul_at(&empty, p), Err(RealError::Limit));
        assert_eq!(f.taylor_shift_at(&i, p), Err(RealError::Limit));
        assert_eq!(g.evaluate_at(&i, p), Err(RealError::Limit));
    }
    Ok(())
}

#[path = "complex_polynomial/product.rs"]
mod product;
