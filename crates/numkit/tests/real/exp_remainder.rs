//! Independent checks of analytic tails and the full value enclosure.

use numkit::{
    Ball, Context, ConversionError, Decimal as D,
    real::{BallPolynomial as Poly, Bounds, RealError, TruncatedPolynomial, TruncatedProduct},
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn point(x: i32) -> Test<Ball<D>> {
    Ok(Ball::new(D::from(x), D::ZERO)?)
}

fn line() -> Test<Poly> {
    Ok(Poly::new(&[point(1)?, point(0)?])?)
}

#[test]
fn arb_values_and_actual_tails_at_sixteen_corners() -> Test {
    let uncertain = |radius| Ball::new(D::ZERO, radius);
    let p = Poly::new(&[
        uncertain(D::new(625, 4))?,
        point(0)?,
        point(0)?,
        uncertain(D::new(25, 2))?,
        uncertain(D::new(5, 1))?,
        uncertain(D::new(125, 3))?,
    ])?;
    let domain = Bounds::new(-D::ONE, D::new(75, 2))?;
    for digits in [1, 12, 50] {
        for order in [0, 2, 5, 8] {
            let model = p.truncated_exp_on(order, &domain, digits)?;
            assert_eq!(model.domain(), &domain);
            assert_eq!(model.polynomial(), &p.exp_series_at(order, digits)?);
            let full = model.bounds_at(32, 2)?;
            let mut checked = 0;
            for row in include_str!("exp_remainder.txt")
                .lines()
                .filter(|r| !r.starts_with('#'))
            {
                let mut cols = row.split_whitespace();
                let i = cols.next().ok_or("sample")?.parse::<i128>()?;
                let tag = cols.next().ok_or("order")?;
                let lo = cols.next().ok_or("lower")?.parse()?;
                let hi = cols.next().ok_or("upper")?.parse()?;
                let reference = Bounds::new(lo, hi)?;
                if tag == "exp" {
                    let x = Bounds::singleton(D::new(125 * i, 3))?;
                    assert!(full.encloses(reference.clone()));
                    assert!(model.bounds_on(&x, 32, 0)?.encloses(reference));
                } else if tag.parse::<usize>()? == order {
                    assert!(model.tail().encloses(reference));
                } else {
                    continue;
                }
                checked += 1;
            }
            assert_eq!(checked, 18);
        }
    }
    Ok(())
}

#[test]
fn highest_residual_degree_and_discarded_inputs() -> Test {
    let mut c = vec![point(0)?; 65];
    c[0] = point(1)?;
    let p = Poly::new(&c)?;
    let domain = Bounds::new(-D::ONE, D::ZERO)?;
    // P=x⁶⁴. The first model omits the whole nonconstant input.
    let low = p.truncated_exp_on(63, &domain, 16)?;
    assert_eq!(low.polynomial().coefficients(), &[point(1)?]);
    assert_eq!(low.tail().as_bounds().1, &"2.718281828459046".parse::<D>()?);
    // At order 64, Q=1+x⁶⁴ and P'Q−Q' = 64 x¹²⁷. Its integrated
    // coefficient is 1/2. An upper loop limit of 127 would miss it.
    let high = p.truncated_exp_on(64, &domain, 16)?;
    assert_eq!(
        high.tail().as_bounds().1,
        &"1.359140914229523".parse::<D>()?
    );
    assert!(
        high.bounds_on(&Bounds::singleton(-D::ONE)?, 16, 0)?
            .contains(D::new(2718, 3))
    );
    Ok(())
}

#[test]
fn linear_majorant_and_shifted_constant() -> Test {
    let p = line()?;
    let domain = Bounds::new(D::new(25, 2), D::ONE)?;
    // At radius one the bound for exp(x) is e/(n+1)!.
    let model = p.truncated_exp_on(8, &domain, 16)?;
    let (lo, hi) = model.tail().as_bounds();
    assert_eq!(lo, &-hi);
    assert!(*hi > D::new(749, 8) && *hi < D::new(750, 8));
    assert!(p.truncated_exp_on(64, &domain, 32)?.tail().as_bounds().1 < &D::new(1, 89));
    let shifted = Poly::new(&[point(1)?, point(-500)?])?;
    // The exponent's constant term cancels in the amplification factor.
    let tiny = shifted.truncated_exp_on(8, &domain, 32)?;
    let upper = tiny.tail().as_bounds().1;
    assert!(D::new(5, 223) < *upper && *upper < D::new(6, 223));
    Ok(())
}

#[test]
fn zero_remainders_and_restricted_evaluation() -> Test {
    let zero = Bounds::singleton(D::ZERO)?;
    let unit = Bounds::new(-D::ONE, D::ONE)?;
    let constant = Poly::new(&[Ball::new(D::ONE, D::ONE)?])?;
    let model = constant.truncated_exp_on(12, &unit, 12)?;
    assert_eq!(model.tail(), &zero);
    assert!(!model.polynomial().coefficients()[0].is_singleton());
    let x = line()?;
    assert_eq!(x.truncated_exp_on(2, &zero, 12)?.tail(), &zero);
    let product: TruncatedProduct = x.truncated_product_on(&x, 2, &unit, 12)?;
    let same: TruncatedPolynomial = product;
    assert_eq!(same.bounds_on(&zero, 12, 0)?, zero);
    let outside = Bounds::new(-D::ONE, D::new(1001, 3))?;
    assert_eq!(same.bounds_on(&outside, 12, 0), Err(RealError::Domain));
    assert_eq!(model.bounds_on(&outside, 12, 0), Err(RealError::Domain));
    Ok(())
}

#[test]
fn limits_and_overflow_are_explicit() -> Test {
    let x = line()?;
    let unit = Bounds::new(-D::ONE, D::ONE)?;
    assert!(x.truncated_exp_on(65, &unit, 4097).is_ok());
    for (order, p) in [
        (i32::MAX as usize, 16),
        (0, 0),
        (1, Context::MAX_PRECISION + 1),
        (usize::MAX, usize::MAX),
    ] {
        assert_eq!(x.truncated_exp_on(order, &unit, p), Err(RealError::Limit));
    }
    let model = x.truncated_exp_on(8, &unit, 32)?;
    assert_eq!(model.bounds_at(0, 0), Err(RealError::Limit));
    assert_eq!(model.bounds_on(&unit, 16, 17), Err(RealError::Limit));
    // exp(x) stays below 1 here. The absolute-change majorant overflows.
    let huge = Bounds::new(D::new(-1, -30), D::ZERO)?;
    assert_eq!(
        x.truncated_exp_on(1, &huge, 16),
        Err(RealError::Arithmetic(ConversionError::Range))
    );
    Ok(())
}
