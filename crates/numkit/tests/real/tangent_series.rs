//! Independent witnesses for the formal quotient and its signed residual.
use numkit::{
    Ball, Context, ConversionError, Decimal as D, Rational,
    real::{BallPolynomial as Poly, Bounds, RealError},
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn point(x: i32) -> Test<Ball<D>> {
    Ok(Ball::new(D::from(x), D::ZERO)?)
}

fn line() -> Test<Poly> {
    Ok(Poly::new(&[point(1)?, point(0)?])?)
}

#[test]
fn arb_coefficients_values_and_signed_errors() -> Test {
    let p = Poly::new(&[
        Ball::new(D::ZERO, D::new(625, 4))?,
        point(0)?,
        point(0)?,
        Ball::new(D::ZERO, D::new(25, 2))?,
        Ball::new(D::ZERO, D::new(5, 1))?,
        Ball::new(D::new(25, 2), D::new(125, 3))?,
    ])?;
    let domain = Bounds::new(-D::ONE, D::new(75, 2))?;
    for digits in [1, 12, 50] {
        for order in [0, 2, 5, 8] {
            let t = p.truncated_tan_on(order, &domain, digits)?;
            let h = p.truncated_tanh_on(order, &domain, digits)?;
            assert_eq!(t.polynomial(), &p.tan_series_at(order, digits)?);
            assert_eq!(h.polynomial(), &p.tanh_series_at(order, digits)?);
            assert_eq!(t.domain(), &domain);
            assert_eq!(h.domain(), &domain);
            let mut checked = 0;
            for row in include_str!("tangent_series.txt")
                .lines()
                .filter(|r| !r.starts_with('#'))
            {
                let mut cols = row.split_whitespace();
                let model = match cols.next() {
                    Some("tan") => &t,
                    Some("tanh") => &h,
                    _ => return Err("unknown function".into()),
                };
                let tag = cols.next().ok_or("tag")?;
                let i = cols.next().ok_or("index")?;
                let lo = cols.next().ok_or("lower")?.parse()?;
                let hi = cols.next().ok_or("upper")?.parse()?;
                let reference = Bounds::new(lo, hi)?;
                match tag {
                    "coeff" => {
                        let n = i.parse::<usize>()?;
                        if n > order {
                            continue;
                        }
                        let c = model
                            .polynomial()
                            .coefficients()
                            .iter()
                            .nth_back(n)
                            .ok_or("missing coefficient")?;
                        assert!(
                            c.interval_with(&mut { Context::UNLIMITED })?
                                .encloses(reference)
                        );
                    }
                    "value" => {
                        let x = Bounds::singleton(D::new(125 * i.parse::<i128>()?, 3))?;
                        assert!(model.bounds_on(&x, 32, 0)?.encloses(reference));
                    }
                    n if n.parse::<usize>()? == order => assert!(model.tail().encloses(reference)),
                    _ => continue,
                }
                checked += 1;
            }
            assert_eq!(checked, 2 * (order + 9));
        }
    }
    Ok(())
}

#[test]
fn odd_coefficients_and_tanh_outside_its_disk() -> Test {
    let x = line()?;
    let two = Bounds::singleton(D::from(2))?;
    // tanh has a complex pole at iπ/2. The finite residual at 2 is
    // still valid although no Taylor convergence is available there.
    let h = x.truncated_tanh_on(10, &two, 24)?;
    let t = x.tan_series_at(10, 24)?;
    for (p, alternating) in [(&t, false), (h.polynomial(), true)] {
        assert_eq!(p.coefficients().len(), 10);
        let mut terms = p.coefficients().iter().rev();
        for (k, (a, b)) in [(1, 1), (1, 3), (2, 15), (17, 315), (62, 2835)]
            .into_iter()
            .enumerate()
        {
            assert_eq!(terms.next(), Some(&point(0)?));
            let signed = if alternating && k % 2 == 1 { -a } else { a };
            let q = Rational::new(signed, b)?;
            let c = terms.next().ok_or("missing odd term")?;
            let (l, r) = c.interval_with(&mut { Context::UNLIMITED })?.into_bounds();
            assert!(l.to_rational()? <= q && q <= r.to_rational()?);
        }
    }
    assert!(
        h.bounds_at(24, 0)?
            .encloses(Bounds::new(D::new(96402758, 8), D::new(96402759, 8))?)
    );
    Ok(())
}

#[test]
fn guard_covers_the_entire_real_path() -> Test {
    let x = line()?;
    let near = "1.570796326794896619231321691639751442098584699687552910487";
    let left = Bounds::singleton(near.parse()?)?;
    assert_eq!(x.truncated_tan_on(2, &left, 1), Err(RealError::Unresolved));
    assert!(x.truncated_tan_on(2, &left, 70).is_ok());
    let close = Poly::new(&[Ball::new(near.parse()?, D::ZERO)?])?;
    assert_eq!(close.tan_series_at(2, 1), Err(RealError::Unresolved));
    assert!(close.tan_series_at(2, 70).is_ok());
    for d in [
        Bounds::new(D::ONE, D::from(2))?,
        Bounds::new(D::from(2), D::from(3))?,
        Bounds::singleton(D::from(-2))?,
        Bounds::singleton(D::from(7))?,
    ] {
        assert_eq!(x.truncated_tan_on(5, &d, 24), Err(RealError::Unresolved));
        assert!(x.truncated_tanh_on(5, &d, 24).is_ok());
    }
    let zero = Bounds::singleton(D::ZERO)?;
    let uncertain = Poly::new(&[Ball::new(D::new(15, 1), D::new(5, 1))?])?;
    assert_eq!(uncertain.tan_series_at(0, 24), Err(RealError::Unresolved));
    assert_eq!(
        uncertain.truncated_tan_on(0, &zero, 24),
        Err(RealError::Unresolved)
    );
    // A negative cosine throughout the segment is just as admissible.
    let negative = Poly::new(&[point(1)?, point(3)?])?;
    let d = Bounds::new(D::ZERO, D::new(25, 2))?;
    let model = negative.truncated_tan_on(6, &d, 16)?;
    assert!(
        model
            .bounds_on(&zero, 16, 0)?
            .contains(D::new(-14254654, 8))
    );
    assert_eq!(model.bounds_on(&left, 16, 0), Err(RealError::Domain));
    Ok(())
}

#[test]
fn degree_128_product_controls_the_signed_tail() -> Test {
    // P = 1/4 + x^64. At order 64 both C and T have two nonzero
    // coefficients. The only high term of CT is c_64 t_64 x^128.
    let mut terms = vec![point(0)?; 65];
    terms[0] = point(1)?;
    terms[64] = Ball::new(D::new(25, 2), D::ZERO)?;
    let p = Poly::new(&terms)?;
    let one = Bounds::singleton(D::ONE)?;
    for model in [
        p.truncated_tan_on(63, &one, 24)?,
        p.truncated_tanh_on(63, &one, 24)?,
    ] {
        assert_eq!(model.polynomial().coefficients().len(), 1);
        assert!(model.tail().as_bounds().1 > &D::ONE);
    }
    // The input-pair tails are symmetric. Subtracting the degree-128
    // term shifts the tangent residual up and the tanh residual down.
    let t = p.truncated_tan_on(64, &one, 24)?;
    let h = p.truncated_tanh_on(64, &one, 24)?;
    assert_eq!(t.polynomial().coefficients().len(), 65);
    assert_eq!(h.polynomial().coefficients().len(), 65);
    let (a, b) = t.tail().as_bounds();
    let (c, d) = h.tail().as_bounds();
    assert!(-a < *b);
    assert!(-c > *d);
    Ok(())
}

#[test]
fn zero_tail_and_limits() -> Test {
    let zero = Bounds::singleton(D::ZERO)?;
    let line = line()?;
    let huge = Bounds::singleton(D::new(1, -30))?;
    let empty = Poly::new(&[])?;
    assert_eq!(empty.tan_series_at(64, 4096)?, empty);
    assert_eq!(empty.tanh_series_at(64, 4096)?, empty);
    let wide = Poly::new(&[Ball::new(D::ZERO, D::from(100))?])?;
    let h = wide.truncated_tanh_on(3, &huge, 1)?;
    assert_eq!(h.tail(), &zero);
    assert_eq!(
        h.polynomial().coefficients(),
        &[Ball::new(D::ZERO, D::ONE)?]
    );
    assert_eq!(line.truncated_tan_on(1, &zero, 8)?.tail(), &zero);
    assert_eq!(line.truncated_tanh_on(1, &zero, 8)?.tail(), &zero);
    assert_eq!(
        line.truncated_tanh_on(0, &huge, 16),
        Err(RealError::Arithmetic(ConversionError::Range))
    );
    assert_eq!(empty.tan_series_at(65, 4097)?, empty);
    for (n, p) in [
        (i32::MAX as usize, 16),
        (1, 0),
        (4, Context::MAX_PRECISION + 1),
        (usize::MAX, usize::MAX),
    ] {
        assert_eq!(empty.tan_series_at(n, p), Err(RealError::Limit));
        assert_eq!(empty.tanh_series_at(n, p), Err(RealError::Limit));
        assert_eq!(empty.truncated_tan_on(n, &zero, p), Err(RealError::Limit));
        assert_eq!(empty.truncated_tanh_on(n, &zero, p), Err(RealError::Limit));
    }
    Ok(())
}
