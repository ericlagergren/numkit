//! Log-normal densities, support, turns and intermediate underflow.

use numkit::{Ball, Context, Decimal as D, MAX_EXPONENT};
use numkit_real::{Bounds, RealError, RealSet, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

fn pdf(x: &RealSet, mu: &D, sigma: &D, p: usize) -> Result<Bounds> {
    match x.lognormal_pdf_at(mu, sigma, p)? {
        SetImage::Defined(y) => Ok(y),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

#[test]
fn scalar_references_and_small_sigma() -> Result {
    let mut count = 0;
    for row in include_str!("../../numkit/tests/closed_distributions.txt").lines() {
        let Some(row) = row.strip_prefix("lognormal_pdf ") else {
            continue;
        };
        let mut fields = row.split_ascii_whitespace();
        let mut read = || -> Result<D> { Ok(fields.next().ok_or("missing field")?.parse()?) };
        let x = point(read()?)?;
        let mu = read()?;
        let sigma = read()?;
        let reference = Bounds::singleton(read()?)?;
        for p in [7, 34, 68] {
            let expected = reference.round_with(&mut Context::new(p)?)?;
            assert_eq!(pdf(&x, &mu, &sigma, p)?, expected, "{p} digits, {row}");
        }
        count += 1;
    }
    assert_eq!(count, 6);
    Ok(())
}

#[test]
fn independent_extrema_and_restored_underflow() -> Result {
    // Arb evaluates the Gaussian factor separately. For the penultimate
    // case it is below 10^(-10^18 - 10^7), but division restores the result.
    let mut count = 0;
    for row in include_str!("lognormal_pdf.txt").lines() {
        let mut fields = row.split_ascii_whitespace();
        let mut read = || -> Result<D> { Ok(fields.next().ok_or("missing field")?.parse()?) };
        let x = Bounds::new(read()?, read()?)?;
        let mu = read()?;
        let sigma = read()?;
        let min = Bounds::new(read()?, read()?)?;
        let max = Bounds::new(read()?, read()?)?;
        let outer = Bounds::new(min.as_bounds().0.clone(), max.as_bounds().1.clone())?;
        let inner = if min == max {
            min
        } else {
            Bounds::new(min.into_bounds().1, max.into_bounds().0)?
        };
        let interval = RealSet::from(x.clone());
        for p in [7, 34, 256] {
            let mut cx = Context::new(p)?;
            let expected = outer.round_with(&mut cx)?;
            assert_eq!(inner.round_with(&mut cx)?, expected);
            assert_eq!(pdf(&interval, &mu, &sigma, p)?, expected, "{p}, {x:?}");
            if x.is_singleton() {
                let ball = RealSet::from(Ball::new(x.as_bounds().0.clone(), D::ZERO)?);
                assert_eq!(pdf(&ball, &mu, &sigma, p)?, expected, "{p}, {x:?}");
            }
        }
        count += 1;
    }
    assert_eq!(count, 12);
    Ok(())
}

#[test]
fn support_and_uncertain_mode() -> Result {
    let huge = D::from_parts(false, 1u8.into(), MAX_EXPONENT + 1)?;
    let negative = RealSet::from(Ball::new(D::from(-2), D::ONE)?);
    let tangent = RealSet::from(Ball::new(-&huge, huge.clone())?);
    let left = RealSet::from(Bounds::new(-&huge, D::ZERO)?);
    let zero = Bounds::singleton(D::ZERO)?;
    for x in [negative, tangent, left, point(-D::ZERO)?] {
        assert_eq!(pdf(&x, &D::ZERO, &D::ONE, 16)?, zero);
    }
    let crossing = RealSet::from(Bounds::new(-huge, D::from(2))?);
    let right = RealSet::from(Ball::new(D::ONE, D::ONE)?);
    let mixed = RealSet::from(Ball::new(D::ZERO, D::from(2))?);
    let expected = Bounds::new(D::ZERO, D::new(24198, 5))?;
    for x in [crossing, right, mixed] {
        assert_eq!(pdf(&x, &D::ONE, &D::ONE, 5)?, expected);
    }
    // At working precision z(1) may round to −σ on either side
    // of the mode. The endpoint and peak both round to the same bin.
    let x = RealSet::from(Bounds::new(D::ONE, D::from(2))?);
    let reference = pdf(&x, &D::ONE, &D::ONE, 16)?;
    for mu in [
        format!("1.{}1", "0".repeat(199)),
        format!("0.{}", "9".repeat(200)),
    ] {
        assert_eq!(pdf(&x, &mu.parse()?, &D::ONE, 16)?, reference);
    }
    Ok(())
}

#[test]
fn far_tails_have_positive_upper_bounds() -> Result {
    let x = point(D::ONE)?;
    for p in [1, 16] {
        let tiny = Context::new(p)?.next_plus(&D::ZERO);
        let expected = Bounds::new(D::ZERO, tiny)?;
        for mu in ["-5e9", "4999999999", "5e9", "1e1000"] {
            assert_eq!(pdf(&x, &mu.parse()?, &D::ONE, p)?, expected);
        }
        assert_eq!(pdf(&x, &D::ONE, &D::new(1, 1000), p)?, expected);
    }
    Ok(())
}

#[test]
fn parameter_and_work_limits() -> Result {
    let x = RealSet::Empty;
    assert_eq!(x.lognormal_pdf_at(&D::ZERO, &D::ONE, 256)?, SetImage::Empty);
    for bad in [D::NAN, D::INFINITY, D::NEG_INFINITY] {
        assert_eq!(x.lognormal_pdf_at(&bad, &D::ONE, 8), Err(RealError::Domain));
    }
    for bad in [D::SNAN, D::INFINITY, -D::ONE, D::ZERO, -D::ZERO] {
        assert_eq!(
            x.lognormal_pdf_at(&D::ZERO, &bad, 8),
            Err(RealError::Domain)
        );
    }
    for p in [0, 257, usize::MAX] {
        assert_eq!(
            x.lognormal_pdf_at(&D::ZERO, &D::ONE, p),
            Err(RealError::Limit)
        );
    }
    let small = D::from_parts(false, 1u8.into(), -MAX_EXPONENT - 200)?;
    let one = point(D::ONE)?;
    assert_eq!(
        one.lognormal_pdf_at(&D::ZERO, &small, 8),
        Err(RealError::Limit)
    );
    Ok(())
}
