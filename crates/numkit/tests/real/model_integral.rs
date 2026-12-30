//! Definite integrals checked against exact moments and Arb primitives.

use numkit::{
    Ball, Context, ConversionError, Decimal as D,
    real::{BallPolynomial as Poly, Bounds, RealError},
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn point(x: i32) -> Test<Ball<D>> {
    Ok(Ball::new(D::from(x), D::ZERO)?)
}

fn monomial(order: usize, coefficient: Ball<D>) -> Test<Poly> {
    let mut coefficients = vec![point(0)?; order + 1];
    coefficients[0] = coefficient;
    Ok(Poly::new(&coefficients)?)
}

#[test]
fn every_moment_with_integer_witnesses() -> Test {
    for degree in 0..=64 {
        let n = degree as u32 + 1;
        let p = monomial(degree, point(n as i32)?)?;
        for (a, b) in [
            (-2_i128, -1_i128),
            (-1, -2),
            (-1, 2),
            (-2, 1),
            (-2, 2),
            (0, 1),
            (2, 1),
        ] {
            let expected = D::from(b.pow(n) - a.pow(n));
            for digits in [1, 9, 32] {
                let actual = p.integral_between(&D::from(a), &D::from(b), digits)?;
                assert!(
                    actual.contains(expected.clone()),
                    "degree={degree}, a={a}, b={b}"
                );
            }
        }
    }
    // Each coefficient is fixed across the whole interval.
    let uncertain = Ball::new(D::ZERO, D::from(4))?;
    let odd = monomial(63, uncertain)?;
    assert_eq!(
        odd.integral_between(&-D::ONE, &D::ONE, 1)?,
        Bounds::singleton(D::ZERO)?
    );
    Ok(())
}

#[test]
fn close_and_nearly_opposite_endpoints() -> Test {
    // Endpoint powers computed separately at working precision would
    // lose both of these differences.
    let a = D::new(1, -70);
    let b = &a + D::ONE;
    let p = monomial(7, point(1)?)?;
    let integral = p.integral_between(&a, &b, 6)?;
    let (lo, hi) = integral.as_bounds();
    assert!(lo >= &D::new(1, -490) && hi < &D::new(10001, -486));

    let a = D::new(1, -30);
    let b = &a + D::ONE;
    let p = monomial(63, point(1)?)?;
    let integral = p.integral_between(&-&a, &b, 6)?;
    let (lo, hi) = integral.as_bounds();
    assert!(lo >= &D::new(1, -1890) && hi < &D::new(10001, -1886));
    Ok(())
}

#[test]
fn signed_tail_and_domain_checks() -> Test {
    let a = D::new(25, 2);
    let b = D::new(375, 3);
    let domain = Bounds::new(a.clone(), D::new(5, 1))?;
    let p = Poly::new(&[point(-1)?, point(1)?])?;
    // Q=1 and tail in [1/4,1]. Restrict to a width of 1/8.
    let q = p.truncated_recip_on(0, &domain, 16)?;
    let exact_bound = Bounds::new(D::new(15625, 5), D::new(25, 2))?;
    assert_eq!(q.integral_between(&a, &b, 16)?, exact_bound);
    assert_eq!(q.integral_between(&b, &a, 16)?, exact_bound.try_neg()?);
    assert_eq!(
        q.integral_between(&a, &a, 4096)?,
        Bounds::singleton(D::ZERO)?
    );
    for outside in [D::ZERO, D::ONE, D::INFINITY, D::NAN] {
        assert_eq!(
            q.integral_between(&outside, &outside, 8),
            Err(RealError::Domain)
        );
        assert_eq!(q.integral_between(&b, &outside, 8), Err(RealError::Domain));
    }
    assert_eq!(
        q.integral_at(4097)?,
        Bounds::new(D::new(3125, 4), D::new(5, 1))?
    );
    for invalid in [0, Context::MAX_PRECISION + 1, usize::MAX] {
        assert_eq!(q.integral_at(invalid), Err(RealError::Limit));
        assert_eq!(p.integral_between(&a, &a, invalid), Err(RealError::Limit));
    }
    assert_eq!(p.integral_between(&a, &D::NAN, 8), Err(RealError::Domain));
    let huge: D = "1e900000000000000000".parse()?;
    assert_eq!(
        p.integral_between(&a, &huge, 8),
        Err(RealError::Arithmetic(ConversionError::Range))
    );
    let zero = Poly::new(&[])?;
    assert_eq!(
        zero.integral_between(&b, &a, 8)?,
        Bounds::singleton(D::ZERO)?
    );
    Ok(())
}

#[test]
fn signed_integrals_of_five_analytic_models() -> Test {
    let x = monomial(1, point(1)?)?;
    let p = Poly::new(&[point(1)?, point(1)?])?;
    let domain = Bounds::new(D::new(-5, 1), D::new(5, 1))?;
    for (order, digits) in [(0, 1), (3, 8), (16, 40)] {
        let (s, c) = x.truncated_sin_cos_on(order, &domain, digits)?;
        let models = [
            x.truncated_exp_on(order, &domain, digits)?,
            s,
            c,
            p.truncated_recip_on(order, &domain, digits)?,
            p.truncated_ln_on(order, &domain, digits)?,
        ];
        let mut checked = 0;
        for row in include_str!("model_integral.txt")
            .lines()
            .filter(|s| !s.starts_with('#') && !s.starts_with("pi/4"))
        {
            let mut cols = row.split_whitespace();
            let a = D::new(cols.next().ok_or("from")?.parse::<i128>()? * 125, 3);
            let b = D::new(cols.next().ok_or("to")?.parse::<i128>()? * 125, 3);
            for m in &models {
                let lo = cols.next().ok_or("lo")?.parse()?;
                let hi = cols.next().ok_or("hi")?.parse()?;
                let actual = m.integral_between(&a, &b, digits)?;
                assert!(actual.encloses(Bounds::new(lo, hi)?));
                if domain.as_bounds() == (&a, &b) {
                    assert_eq!(actual, m.integral_at(digits)?);
                }
                checked += 1;
            }
        }
        assert_eq!(checked, 35);
    }
    Ok(())
}

#[test]
fn two_shifted_panels_enclose_pi_over_four() -> Test {
    // Integrate 1/(1+x²) on [0,1] using two centered subintervals.
    let p = Poly::new(&[point(1)?, point(0)?, point(1)?])?;
    let panel = Bounds::new(D::new(-25, 2), D::new(25, 2))?;
    let mut sum = Bounds::singleton(D::ZERO)?;
    let mut cx = Context::new(60)?;
    for center in [D::new(25, 2), D::new(75, 2)] {
        let shifted = p.taylor_shift_at(&Ball::new(center, D::ZERO)?, 60)?;
        let q = shifted.truncated_recip_on(64, &panel, 60)?;
        sum = sum.add_with(&q.integral_at(60)?, &mut cx)?;
    }
    let mut cols = include_str!("model_integral.txt")
        .lines()
        .last()
        .ok_or("pi")?
        .split_whitespace();
    assert_eq!(cols.next(), Some("pi/4"));
    let lo = cols.next().ok_or("lower")?.parse()?;
    let hi = cols.next().ok_or("upper")?.parse()?;
    assert!(sum.encloses(Bounds::new(lo, hi)?));
    assert!(sum.width_with(&mut cx)? < D::new(1, 35), "{sum}");
    Ok(())
}
