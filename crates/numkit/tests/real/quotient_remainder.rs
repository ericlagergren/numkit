//! Independent values and signed analytic errors for 1/P and ln(P).

use numkit::{
    Ball, Context, Decimal as D,
    real::{BallPolynomial as Poly, Bounds, RealError},
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn point(x: i32) -> Test<Ball<D>> {
    Ok(Ball::new(D::from(x), D::ZERO)?)
}

#[test]
fn arb_values_and_signed_tails() -> Test {
    let uncertain = |r| Ball::new(D::ZERO, r);
    let p = Poly::new(&[
        uncertain(D::new(625, 4))?,
        point(0)?,
        point(0)?,
        uncertain(D::new(25, 2))?,
        uncertain(D::new(5, 1))?,
        Ball::new(D::new(15, 1), D::new(5, 1))?,
    ])?;
    let domain = Bounds::new(-D::ONE, D::new(75, 2))?;
    for digits in [1, 12, 50] {
        for order in [0, 2, 5, 8] {
            let q = p.truncated_recip_on(order, &domain, digits)?;
            let l = p.truncated_ln_on(order, &domain, digits)?;
            assert_eq!(q.polynomial(), &p.recip_series_at(order, digits)?);
            assert_eq!(l.polynomial(), &p.ln_series_at(order, digits)?);
            assert_eq!(q.domain(), &domain);
            assert_eq!(l.domain(), &domain);
            let qr = q.bounds_at(32, 2)?;
            let lr = l.bounds_at(32, 2)?;
            let mut checked = 0;
            for row in include_str!("quotient_remainder.txt")
                .lines()
                .filter(|r| !r.starts_with('#'))
            {
                let mut cols = row.split_whitespace();
                let i = cols.next().ok_or("sample")?.parse::<i128>()?;
                let (model, range) = match cols.next() {
                    Some("recip") => (&q, &qr),
                    Some("ln") => (&l, &lr),
                    _ => return Err("unknown function".into()),
                };
                let tag = cols.next().ok_or("order")?;
                let lo = cols.next().ok_or("lower")?.parse()?;
                let hi = cols.next().ok_or("upper")?.parse()?;
                let reference = Bounds::new(lo, hi)?;
                if tag == "value" {
                    let x = Bounds::singleton(D::new(125 * i, 3))?;
                    assert!(range.encloses(reference.clone()));
                    assert!(model.bounds_on(&x, 32, 0)?.encloses(reference));
                } else if tag.parse::<usize>()? == order {
                    assert!(model.tail().encloses(reference));
                } else {
                    continue;
                }
                checked += 1;
            }
            assert_eq!(checked, 36);
        }
    }
    Ok(())
}

#[test]
fn highest_degree_residual_and_empty_log_prefix() -> Test {
    // P = 1 − x⁶⁴/2. The only nonconstant power is dropped at order 63.
    let domain = Bounds::new(D::ZERO, D::ONE)?;
    let mut coefficients = vec![point(0)?; 65];
    coefficients[0] = Ball::new(D::new(-5, 1), D::ZERO)?;
    coefficients[64] = point(1)?;
    let p = Poly::new(&coefficients)?;
    let q = p.truncated_recip_on(63, &domain, 16)?;
    let l = p.truncated_ln_on(63, &domain, 16)?;
    assert_eq!(q.tail(), &domain);
    assert!(l.polynomial().coefficients().is_empty());
    assert_eq!(l.tail(), &Bounds::new(-D::ONE, D::ZERO)?);
    assert_eq!(l.bounds_at(16, 0)?, *l.tail());

    // At order 64 the product residual is x¹²⁸/4 for 1/P and
    // the integrated log residual before division is −x¹²⁸/8.
    let q = p.truncated_recip_on(64, &domain, 16)?;
    let l = p.truncated_ln_on(64, &domain, 16)?;
    assert_eq!(q.tail(), &Bounds::new(D::ZERO, D::new(5, 1))?);
    assert_eq!(l.tail(), &Bounds::new(D::new(-25, 2), D::ZERO)?);
    Ok(())
}

#[test]
fn signs_and_paths_through_zero() -> Test {
    let half = Bounds::new(D::ZERO, D::new(5, 1))?;
    let negative = Poly::new(&[point(1)?, point(-1)?])?;
    let q = negative.truncated_recip_on(3, &half, 16)?;
    assert_eq!(q.tail(), &Bounds::new(D::new(-125, 3), D::ZERO)?);
    assert_eq!(
        negative.truncated_ln_on(3, &half, 16),
        Err(RealError::Domain)
    );
    assert_eq!(
        q.bounds_on(&Bounds::singleton(D::ONE)?, 16, 0),
        Err(RealError::Domain)
    );

    // (2x−1)² is positive at zero and everywhere on [1,2], but
    // touches zero on the path to the expansion center.
    let away = Bounds::new(D::ONE, D::from(2))?;
    let pole = Poly::new(&[point(4)?, point(-4)?, point(1)?])?;
    assert_eq!(
        pole.truncated_recip_on(1, &away, 10),
        Err(RealError::Unresolved)
    );
    assert_eq!(
        pole.truncated_ln_on(1, &away, 10),
        Err(RealError::Unresolved)
    );

    // A Taylor prefix still has a finite residual bound outside
    // the radius of convergence. One split proves 1+x² ≥ 1.
    let wide = Bounds::new(D::from(-2), D::from(2))?;
    let positive = Poly::new(&[point(1)?, point(0)?, point(1)?])?;
    let q = positive.truncated_recip_on(2, &wide, 16)?;
    let l = positive.truncated_ln_on(2, &wide, 16)?;
    assert!(q.bounds_at(16, 1)?.contains(D::new(2, 1)));
    assert!(l.bounds_at(16, 1)?.contains(D::new(16094, 4)));
    Ok(())
}

#[test]
fn constant_intervals_zero_domain_and_limits() -> Test {
    let domain = Bounds::new(-D::ONE, D::ONE)?;
    let zero = Bounds::singleton(D::ZERO)?;
    let constant = Poly::new(&[Ball::new(D::from(2), D::ONE)?])?;
    let p = Poly::new(&[point(1)?, point(1)?])?;
    for (argument, interval) in [(&constant, &domain), (&p, &zero)] {
        assert_eq!(argument.truncated_recip_on(2, interval, 10)?.tail(), &zero);
        assert_eq!(argument.truncated_ln_on(2, interval, 10)?.tail(), &zero);
    }
    assert!(constant.truncated_recip_on(65, &domain, 4097).is_ok());
    for (n, digits) in [
        (i32::MAX as usize, 16),
        (1, 0),
        (0, Context::MAX_PRECISION + 1),
        (usize::MAX, usize::MAX),
    ] {
        assert_eq!(
            p.truncated_recip_on(n, &domain, digits),
            Err(RealError::Limit)
        );
        assert_eq!(p.truncated_ln_on(n, &domain, digits), Err(RealError::Limit));
    }
    let uncertain = Poly::new(&[Ball::new(D::ONE, D::ONE)?])?;
    let empty = Poly::new(&[])?;
    for (p, error) in [
        (empty, RealError::Domain),
        (uncertain, RealError::Unresolved),
    ] {
        assert_eq!(p.truncated_recip_on(0, &zero, 16), Err(error));
        assert_eq!(p.truncated_ln_on(0, &zero, 16), Err(error));
    }
    Ok(())
}
