//! Directed Poisson probabilities for measured nonnegative rates.

use numkit::{Ball, Context, ConversionError, Decimal as D, MAX_EXPONENT};
use numkit_real::{Bounds, DecimalSet as RealSet, PartialRange, RealError, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(x) => Ok(x),
        other => Err(format!("expected defined image, got {other:?}").into()),
    }
}

#[test]
fn poisson_mass_recurrence_for_every_count() -> Result {
    // Independent ordering, using enough precision that the residual
    // probability at k = 63 still has more than 40 significant digits.
    let mut cx = Context::new(130)?;
    let rate = Bounds::singleton(D::from(2))?;
    let input = RealSet::from(rate.clone());
    let one = Bounds::singleton(D::ONE)?;
    let mut mass = Bounds::singleton(D::from(-2))?.exp_with(&mut cx)?;
    let mut sum = mass.clone();
    for k in 0..=63u32 {
        if k != 0 {
            let divisor = Bounds::singleton(D::from(k))?;
            mass = mass.mul_with(&rate, &mut cx)?.div_with(&divisor, &mut cx)?;
            sum = sum.add_with(&mass, &mut cx)?;
        }
        let residual = one.sub_with(&sum, &mut cx)?;
        let pmf = defined(input.poisson_pmf_at(k, 16)?)?;
        assert!(pmf.encloses(mass.clone()), "mass at {k}");
        let cdf = defined(input.poisson_cdf_at(k, 16)?)?;
        let sf = defined(input.poisson_sf_at(k, 16)?)?;
        assert!(cdf.encloses(sum.clone()), "CDF at {k}");
        assert!(sf.encloses(residual), "strict survival at {k}");
        assert!(*sf.as_bounds().0 > D::ZERO);
    }
    Ok(())
}

#[test]
fn independent_poisson_references() -> Result {
    let mut count = 0;
    for row in include_str!("../../numkit/tests/poisson_distribution.txt").lines() {
        let mut fields = row.split_ascii_whitespace();
        let rate: D = fields.next().ok_or("rate")?.parse()?;
        let k: u32 = fields.next().ok_or("count")?.parse()?;
        if k > 63 {
            continue;
        }
        let pmf: D = fields.next().ok_or("mass")?.parse()?;
        let cdf: D = fields.next().ok_or("CDF")?.parse()?;
        let sf: D = fields.next().ok_or("survival")?.parse()?;
        let input = RealSet::from(Bounds::singleton(rate)?);
        for p in [16, 34] {
            assert!(defined(input.poisson_pmf_at(k, p)?)?.contains(pmf.clone()));
            let low = defined(input.poisson_cdf_at(k, p)?)?;
            let high = defined(input.poisson_sf_at(k, p)?)?;
            assert!(low.contains(cdf.clone()));
            assert!(high.contains(sf.clone()));
            count += 3;
        }
    }
    assert_eq!(count, 48);
    Ok(())
}

#[test]
fn opposite_monotonicity_and_tiny_strict_tail() -> Result {
    let low = RealSet::from(Bounds::singleton(D::ONE)?);
    let high = RealSet::from(Bounds::singleton(D::from(10))?);
    let rates = RealSet::from(Ball::new(D::new(55, 1), D::new(45, 1))?);
    let cdf = defined(rates.poisson_cdf_at(3, 16)?)?;
    let sf = defined(rates.poisson_sf_at(3, 16)?)?;
    let cdf_lo = defined(high.poisson_cdf_at(3, 16)?)?.into_bounds().0;
    let cdf_hi = defined(low.poisson_cdf_at(3, 16)?)?.into_bounds().1;
    let sf_lo = defined(low.poisson_sf_at(3, 16)?)?.into_bounds().0;
    let sf_hi = defined(high.poisson_sf_at(3, 16)?)?.into_bounds().1;
    assert_eq!(cdf, Bounds::new(cdf_lo, cdf_hi)?);
    assert_eq!(sf, Bounds::new(sf_lo, sf_hi)?);

    let small = RealSet::from(Bounds::singleton(D::new(1, 120))?);
    let cdf = defined(small.poisson_cdf_at(63, 16)?)?;
    let sf = defined(small.poisson_sf_at(63, 16)?)?;
    assert!(cdf.contains(D::ONE));
    let reference: D = "7.881032213270322547983e-7770".parse()?;
    assert!(sf.contains(reference));
    assert!(*sf.as_bounds().0 > D::ZERO);
    Ok(())
}

#[test]
fn clip_invalid_endpoints_before_rounding() -> Result {
    let huge = D::from_parts(false, 1u8.into(), MAX_EXPONENT + 1)?;
    let interval = RealSet::from(Bounds::new(-&huge, D::ZERO)?);
    let ball = RealSet::from(Ball::new(-&huge, huge.clone())?);
    let zero = SetImage::Partial(PartialRange::Bounded(Bounds::singleton(D::ZERO)?));
    let one = SetImage::Partial(PartialRange::Bounded(Bounds::singleton(D::ONE)?));
    for input in [interval, ball] {
        assert_eq!(input.gamma_p_at(4, 16)?, zero);
        assert_eq!(input.gamma_q_at(4, 16)?, one);
        assert_eq!(input.poisson_cdf_at(3, 16)?, one);
        assert_eq!(input.poisson_sf_at(3, 16)?, zero);
    }

    // Only the invalid endpoint of this ball exceeds the exponent range.
    let c = D::from_parts(true, 9u8.into(), MAX_EXPONENT)?;
    let r = D::from_parts(false, 95u8.into(), MAX_EXPONENT - 1)?;
    let high = D::from_parts(false, 5u8.into(), MAX_EXPONENT - 1)?;
    let ball = RealSet::from(Ball::new(c, r)?);
    let clipped = RealSet::from(Bounds::new(D::ZERO, high)?);
    let range = defined(clipped.poisson_sf_at(0, 16)?)?;
    let expected = SetImage::Partial(PartialRange::Bounded(range));
    assert_eq!(ball.poisson_sf_at(0, 16)?, expected);

    // An unrepresentable valid endpoint remains an arithmetic error.
    let wide = RealSet::from(Ball::new(D::ZERO, huge)?);
    let error = RealError::Arithmetic(ConversionError::Range);
    assert_eq!(wide.poisson_cdf_at(0, 16), Err(error));
    Ok(())
}

#[test]
fn domain_and_parameter_limits() -> Result {
    let empty = RealSet::Empty;
    assert_eq!(empty.poisson_sf_at(63, 4096)?, SetImage::Empty);
    for (k, digits) in [(64, 7), (u32::MAX, 7), (1, 0), (1, 4097)] {
        assert_eq!(empty.poisson_cdf_at(k, digits), Err(RealError::Limit));
        assert_eq!(empty.poisson_sf_at(k, digits), Err(RealError::Limit));
    }
    let below = RealSet::from(Bounds::singleton(-D::ONE)?);
    assert_eq!(below.poisson_sf_at(0, 16)?, SetImage::Undefined);
    let zero = RealSet::from(Bounds::singleton(-D::ZERO)?);
    let all = Bounds::singleton(D::ONE)?;
    let none = Bounds::singleton(D::ZERO)?;
    assert_eq!(defined(zero.poisson_cdf_at(0, 16)?)?, all);
    assert_eq!(defined(zero.poisson_sf_at(0, 16)?)?, none);
    Ok(())
}

#[test]
fn mass_with_interior_mode_and_clipping() -> Result {
    let left = RealSet::from(Bounds::singleton(D::ONE)?);
    let right = RealSet::from(Bounds::singleton(D::from(3))?);
    let peak = RealSet::from(Bounds::singleton(D::from(2))?);
    let a = defined(left.poisson_pmf_at(2, 34)?)?;
    let b = defined(right.poisson_pmf_at(2, 34)?)?;
    let max = defined(peak.poisson_pmf_at(2, 34)?)?;
    assert!(a.as_bounds().1 < b.as_bounds().0);
    assert!(b.as_bounds().1 < max.as_bounds().0);
    let expected = Bounds::new(a.into_bounds().0, max.as_bounds().1.clone())?;
    let interval = RealSet::from(Bounds::new(D::ONE, D::from(3))?);
    let ball = RealSet::from(Ball::new(D::from(2), D::ONE)?);
    for rates in [interval, ball] {
        assert_eq!(defined(rates.poisson_pmf_at(2, 34)?)?, expected);
        let decreasing =
            defined(left.poisson_pmf_at(0, 16)?)?.hull(defined(right.poisson_pmf_at(0, 16)?)?);
        let increasing =
            defined(left.poisson_pmf_at(63, 16)?)?.hull(defined(right.poisson_pmf_at(63, 16)?)?);
        assert_eq!(defined(rates.poisson_pmf_at(0, 16)?)?, decreasing);
        assert_eq!(defined(rates.poisson_pmf_at(63, 16)?)?, increasing);
    }
    let partial = |x| SetImage::Partial(PartialRange::Bounded(x));
    let crossed = RealSet::from(Ball::new(D::ONE, D::from(2))?);
    let range = Bounds::new(D::ZERO, max.into_bounds().1)?;
    assert_eq!(crossed.poisson_pmf_at(2, 34)?, partial(range));
    let tangent = RealSet::from(Ball::new(-D::ONE, D::ONE)?);
    assert_eq!(
        tangent.poisson_pmf_at(0, 1)?,
        partial(Bounds::singleton(D::ONE)?)
    );
    assert_eq!(
        tangent.poisson_pmf_at(63, 16)?,
        partial(Bounds::singleton(D::ZERO)?)
    );
    let invalid = RealSet::from(Bounds::singleton(-D::ONE)?);
    assert_eq!(invalid.poisson_pmf_at(2, 8)?, SetImage::Undefined);
    assert_eq!(RealSet::Empty.poisson_pmf_at(63, 4096)?, SetImage::Empty);
    for (k, p) in [(64, 1), (0, 0), (1, 4097)] {
        assert_eq!(RealSet::Empty.poisson_pmf_at(k, p), Err(RealError::Limit));
    }
    Ok(())
}

#[test]
fn mass_survives_underflow_of_the_exponential() -> Result {
    // mpmath at 140 and 250 places. In base ten, the log mass is
    // (63 ln(rate) − rate − ln(63!)) / ln(10).
    let rate = D::from(2_302_585_092_994_046_200u64);
    let reference: D =
        "2.71776807092690350033166265888317667899548908371110433915148e-999999999999999155"
            .parse()?;
    let input = RealSet::from(Bounds::singleton(rate)?);
    let weight = defined(input.poisson_pmf_at(0, 34)?)?;
    assert_eq!(weight.as_bounds().0, &D::ZERO);
    assert!(weight.as_bounds().1 > &D::ZERO);
    for p in [7, 16, 34] {
        let mass = defined(input.poisson_pmf_at(63, p)?)?;
        assert!(mass.contains(reference.clone()), "p={p} mass={mass}");
        assert!(mass.as_bounds().0 > &D::ZERO);
        let mut cx = Context::new(80)?;
        let tolerance = cx.mul(&reference, &D::new(2, p as i32 - 1));
        assert!(mass.width_with(&mut cx)? <= tolerance);
    }
    for x in [
        D::new(3, -18),
        D::new(1, -19),
        D::from_parts(false, 9u8.into(), MAX_EXPONENT)?,
    ] {
        let huge = RealSet::from(Bounds::singleton(x)?);
        let tail = defined(huge.poisson_pmf_at(63, 16)?)?;
        assert_eq!(tail.as_bounds().0, &D::ZERO);
        assert_eq!(tail.as_bounds().1, &Context::new(16)?.next_plus(&D::ZERO));
    }
    Ok(())
}
