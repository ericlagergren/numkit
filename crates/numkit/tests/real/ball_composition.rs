//! Coefficient and tail checks against exact rationals.

use numkit::{
    Ball, Context, ConversionError, Decimal, MAX_EXPONENT, Rational,
    real::{BallPolynomial, Bounds, RealError},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn point(n: i32) -> Result<Ball<Decimal>> {
    Ok(Ball::new(Decimal::from(n), Decimal::ZERO)?)
}

fn exact(coefficients: &[i32]) -> Result<BallPolynomial> {
    let c = coefficients
        .iter()
        .copied()
        .map(point)
        .collect::<Result<Vec<_>>>()?;
    Ok(BallPolynomial::new(&c)?)
}

#[test]
fn normalization_and_constant_cases() -> Result {
    let zero = exact(&[])?;
    assert_eq!(exact(&[0, 0])?, zero);
    let lead = Ball::new(Decimal::ZERO, Decimal::ONE)?;
    let p = BallPolynomial::new(&[point(0)?, lead.clone(), point(1)?])?;
    assert_eq!(p.coefficients(), &[lead, point(1)?]);
    let q = exact(&[0, 2, 1, -3])?;
    assert_eq!(q.compose_at(&zero, 16)?, exact(&[-3])?);
    assert_eq!(q.compose_at(&exact(&[1])?, 16)?, zero);
    assert_eq!(zero.compose_at(&q, 16)?, zero);
    assert_eq!(q.mul_at(&zero, 16)?, zero);
    assert_eq!(q.taylor_shift_at(&point(1)?, 16)?, exact(&[2, 5, 0])?);
    assert_eq!(q.mul_at(&exact(&[1, -1])?, 16)?, exact(&[2, -1, -4, 3])?);
    assert_eq!(q.mul_truncated_at(&exact(&[1, -1])?, 0, 16)?, exact(&[3])?);
    Ok(())
}

fn check(range: &Bounds, value: Rational) -> Result {
    let (lo, hi) = range.as_bounds();
    assert!(
        lo.to_rational()? <= value && value <= hi.to_rational()?,
        "{range} missed {value}"
    );
    Ok(())
}

fn coefficients(p: &BallPolynomial, ascending: &[i128], scale: u128) -> Result {
    assert!(p.coefficients().len() <= ascending.len());
    let mut balls = p.coefficients().iter().rev();
    for &n in ascending {
        if let Some(ball) = balls.next() {
            check(
                &ball.interval_with(&mut { Context::UNLIMITED })?,
                Rational::new(n, scale)?,
            )?;
        } else {
            assert_eq!(n, 0);
        }
    }
    Ok(())
}

// Each number is an integer multiple of 1/100. The leading outer ball
// straddles zero. Use the constant term of the inner polynomial as shift.
const RAW: [(i128, i128); 6] = [
    (0, 117),
    (-205, 3),
    (125, 15),
    (-171, 19),
    (22, 22),
    (204, 69),
];

fn inputs() -> Result<(BallPolynomial, BallPolynomial)> {
    let balls = RAW
        .map(|(c, r)| Ball::new(Decimal::new(c, 2), Decimal::new(r, 2)))
        .into_iter()
        .collect::<core::result::Result<Vec<_>, _>>()?;
    Ok((
        BallPolynomial::new(&balls[..3])?,
        BallPolynomial::new(&balls[3..])?,
    ))
}

fn corner(mask: usize) -> [i128; 6] {
    core::array::from_fn(|i| {
        let (c, r) = RAW[i];
        if mask & (1 << i) == 0 { c - r } else { c + r }
    })
}

#[test]
fn composition_and_shift_enclose_expanded_quadratics() -> Result {
    let (p, q) = inputs()?;
    for precision in [1, 4, 18] {
        let composed = p.compose_at(&q, precision)?;
        let shifted = p.taylor_shift_at(&q.coefficients()[2], precision)?;
        for mask in 0..64 {
            let [a, b, c, u, v, w] = corner(mask);
            let expanded = [
                a * w * w + 100 * b * w + 10_000 * c,
                2 * a * v * w + 100 * b * v,
                a * (v * v + 2 * u * w) + 100 * b * u,
                2 * a * u * v,
                a * u * u,
            ];
            coefficients(&composed, &expanded, 1_000_000)?;
            coefficients(
                &shifted,
                &[expanded[0], 200 * a * w + 10_000 * b, 10_000 * a],
                1_000_000,
            )?;
        }
    }
    Ok(())
}

#[test]
fn exact_products_retained_coefficients_and_discarded_values() -> Result {
    let (p, q) = inputs()?;
    let domain = Bounds::new(Decimal::new(-15, 1), Decimal::new(125, 2))?;
    for precision in [1, 4, 18] {
        for order in [0, 1, 2, 3, 4, 64] {
            let result = p.truncated_product_on(&q, order, &domain, precision)?;
            assert_eq!(result.domain(), &domain);
            assert_eq!(
                &p.mul_truncated_at(&q, order, precision)?,
                result.polynomial()
            );
            let full = result.bounds_at(precision, 1)?;
            if order >= 4 {
                assert_eq!(result.tail(), &Bounds::singleton(Decimal::ZERO)?);
                assert_eq!(result.polynomial(), &p.mul_at(&q, precision)?);
            }
            for mask in 0..64 {
                let [a, b, c, u, v, w] = corner(mask);
                let product = [
                    c * w,
                    b * w + c * v,
                    a * w + b * v + c * u,
                    a * v + b * u,
                    a * u,
                ];
                let count = (order + 1).min(5);
                coefficients(result.polynomial(), &product[..count], 10_000)?;
                for t in -6i128..=5 {
                    // Evaluate at t/4 over a common denominator of 10^4 · 4^4.
                    let terms = [
                        c * w * 256,
                        product[1] * t * 64,
                        product[2] * t * t * 16,
                        product[3] * t.pow(3) * 4,
                        a * u * t.pow(4),
                    ];
                    let all = (a * t * t + 4 * b * t + 16 * c) * (u * t * t + 4 * v * t + 16 * w);
                    let tail = terms[count..].iter().sum();
                    check(result.tail(), Rational::new(tail, 2_560_000)?)?;
                    check(&full, Rational::new(all, 2_560_000)?)?;
                }
            }
        }
    }
    Ok(())
}

#[test]
fn asymmetric_degrees_and_zero_crossings() -> Result {
    let one = exact(&[1])?;
    let cubic = exact(&[1, 2, 3, 4])?;
    let domain = Bounds::new(Decimal::from(-1), Decimal::from(2))?;
    for (a, b) in [(&one, &cubic), (&cubic, &one)] {
        let result = a.truncated_product_on(b, 2, &domain, 8)?;
        assert_eq!(
            result.tail(),
            &Bounds::new(-Decimal::ONE, Decimal::from(8))?
        );
        assert_eq!(result.polynomial(), &exact(&[2, 3, 4])?);
        let zero = Bounds::singleton(Decimal::ZERO)?;
        let at_zero = a.truncated_product_on(b, 0, &zero, 8)?;
        assert_eq!(at_zero.tail(), &zero);
        assert_eq!(
            at_zero.bounds_at(8, 0)?,
            Bounds::singleton(Decimal::from(4))?
        );
    }
    let square = exact(&[1, 0])?;
    assert_eq!(
        square.truncated_product_on(&square, 1, &domain, 8)?.tail(),
        &Bounds::new(Decimal::ZERO, Decimal::from(4))?
    );
    Ok(())
}

#[test]
fn high_degree_limits_and_overflow() -> Result {
    let mut high = vec![point(0)?; 65];
    high[0] = point(1)?;
    let x64 = BallPolynomial::new(&high)?;
    let x = exact(&[1, 0])?;
    let x2 = exact(&[1, 0, 0])?;
    assert_eq!(x64.compose_at(&x, 10)?, x64);
    assert_eq!(x64.compose_at(&x2, 10)?.coefficients().len(), 129);
    assert_eq!(x64.mul_at(&x, 10)?.coefficients().len(), 66);
    let domain = Bounds::singleton(Decimal::from(2))?;
    let result = x64.truncated_product_on(&x64, 64, &domain, 48)?;
    assert_eq!(result.polynomial(), &exact(&[])?);
    let power = "340282366920938463463374607431768211456".parse::<Decimal>()?;
    assert_eq!(result.bounds_at(48, 0)?, Bounds::singleton(power)?);
    assert_eq!(result.bounds_at(48, 17), Err(RealError::Limit));
    assert_eq!(BallPolynomial::new(&vec![point(0)?; 66])?, exact(&[])?);
    assert_eq!(x.mul_truncated_at(&x, usize::MAX, 8), Err(RealError::Limit));
    assert_eq!(
        x.truncated_product_on(&x, 65, &domain, 8)?
            .bounds_at(8, 0)?,
        Bounds::singleton(Decimal::from(4))?
    );
    assert_eq!(
        x.mul_at(&x, 4097)?,
        BallPolynomial::new(&[point(1)?, point(0)?, point(0)?])?
    );
    for digits in [0, Context::MAX_PRECISION + 1] {
        assert_eq!(x.mul_at(&x, digits), Err(RealError::Limit));
        assert_eq!(x.taylor_shift_at(&point(1)?, digits), Err(RealError::Limit));
    }
    let huge = Decimal::from_parts(false, 1u8.into(), MAX_EXPONENT)?;
    let outside = Bounds::singleton(huge.clone())?;
    assert_eq!(
        x.truncated_product_on(&x, 1, &outside, 16),
        Err(RealError::Arithmetic(ConversionError::Range))
    );
    let scale = BallPolynomial::new(&[Ball::new(huge, Decimal::ZERO)?, point(1)?])?;
    assert_eq!(scale.mul_truncated_at(&scale, 0, 16)?, exact(&[1])?);
    assert_eq!(
        scale.mul_at(&scale, 16),
        Err(RealError::Arithmetic(ConversionError::Range))
    );
    Ok(())
}
