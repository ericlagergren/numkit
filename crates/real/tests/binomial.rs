//! Binomial tails against independent Bernoulli convolutions.

use numkit::{Ball, Context, ConversionError, Decimal as D, Rational as Q};
use numkit_real::{Bounds, PartialRange, RealError, RealSet, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(bounds) => Ok(bounds),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

#[test]
fn every_count_against_weighted_bernoulli_convolution() -> Result {
    let mut exact = Context::UNLIMITED;
    let mut count = 0;
    for i in 1..=3 {
        let p = Q::new(i, 4)?;
        let q = Q::ONE - &p;
        let input = RealSet::from(Bounds::singleton(p.to_decimal(&mut exact))?);
        let mut weights = vec![Q::ONE];
        for n in 0..=64 {
            let mut cumulative = Q::ZERO;
            for (k, weight) in (0i64..).zip(&weights) {
                cumulative += weight;
                let upper = Q::ONE - &cumulative;
                let cdf = defined(input.binomial_cdf_at(n, k, 140)?)?;
                let sf = defined(input.binomial_sf_at(n, k, 140)?)?;
                // Each mass is a multiple of 4^(-n), so 128 places suffice.
                assert_eq!(cdf, Bounds::singleton(cumulative.to_decimal(&mut exact))?);
                assert_eq!(sf, Bounds::singleton(upper.to_decimal(&mut exact))?);
                count += 1;
            }
            let mut next = vec![Q::ZERO; weights.len() + 1];
            for (k, weight) in weights.iter().enumerate() {
                next[k] += weight * &q;
                next[k + 1] += weight * &p;
            }
            weights = next;
        }
    }
    assert_eq!(count, 6435);
    Ok(())
}

#[test]
fn preserve_tiny_probabilities_on_either_side() -> Result {
    let mut exact = Context::UNLIMITED;
    let radius = D::new(1, 120);
    let center = D::new(2, 120);
    let near_one = exact.sub(&D::ONE, &center);
    let left = RealSet::from(Ball::new(center, radius.clone())?);
    let right = RealSet::from(Ball::new(near_one, radius)?);
    let expected = Bounds::new(D::new(1, 7680), D::new(3i128.pow(64), 7680))?;
    assert_eq!(defined(left.binomial_sf_at(64, 63, 34)?)?, expected);
    assert_eq!(defined(right.binomial_cdf_at(64, 0, 34)?)?, expected);
    assert!(defined(left.binomial_cdf_at(64, 63, 34)?)?.contains(D::ONE));
    assert!(defined(right.binomial_sf_at(64, 0, 34)?)?.contains(D::ONE));
    Ok(())
}

#[test]
fn measured_ranges_and_partial_domain() -> Result {
    let quarter = D::new(25, 2);
    let half = D::new(5, 1);
    let lo = D::new(15625, 5);
    let hi = D::new(84375, 5);
    let interval = RealSet::from(Bounds::new(quarter, half.clone())?);
    let ball = RealSet::from(Ball::new(D::new(375, 3), D::new(125, 3))?);
    let cdf = Bounds::new(half.clone(), hi)?;
    let sf = Bounds::new(lo, half.clone())?;
    for input in [interval, ball] {
        assert_eq!(defined(input.binomial_cdf_at(3, 1, 8)?)?, cdf);
        assert_eq!(defined(input.binomial_sf_at(3, 1, 8)?)?, sf);
    }
    let crossed = RealSet::from(Ball::new(D::ZERO, half.clone())?);
    let partial = |x| SetImage::Partial(PartialRange::Bounded(x));
    let cdf = partial(Bounds::new(half.clone(), D::ONE)?);
    let sf = partial(Bounds::new(D::ZERO, half)?);
    assert_eq!(crossed.binomial_cdf_at(3, 1, 8)?, cdf);
    assert_eq!(crossed.binomial_sf_at(3, 1, 8)?, sf);
    Ok(())
}

#[test]
fn extreme_counts_keep_exact_coverage() -> Result {
    let mut exact = Context::UNLIMITED;
    let r = D::new(1, 80);
    let c = exact.add(&D::ONE, &D::new(2, 80));
    let outside = RealSet::from(Ball::new(c, r.clone())?);
    let touch = RealSet::from(Ball::new(exact.add(&D::ONE, &r), r)?);
    let unit = RealSet::from(Bounds::new(D::ZERO, D::ONE)?);
    let zero = Bounds::singleton(D::ZERO)?;
    let one = Bounds::singleton(D::ONE)?;
    let left = RealSet::from(zero.clone());
    let right = RealSet::from(one.clone());
    assert_eq!(defined(left.binomial_cdf_at(64, 0, 7)?)?, one);
    assert_eq!(defined(left.binomial_sf_at(64, 0, 7)?)?, zero);
    assert_eq!(defined(right.binomial_cdf_at(64, 63, 7)?)?, zero);
    assert_eq!(defined(right.binomial_sf_at(64, 63, 7)?)?, one);
    for (n, k) in [(0, i64::MIN), (0, 0), (64, -1), (64, 64), (64, i64::MAX)] {
        let (cdf, sf) = if k < 0 { (&zero, &one) } else { (&one, &zero) };
        assert_eq!(defined(unit.binomial_cdf_at(n, k, 7)?)?, *cdf);
        assert_eq!(defined(unit.binomial_sf_at(n, k, 7)?)?, *sf);
        assert_eq!(outside.binomial_cdf_at(n, k, 7)?, SetImage::Undefined);
        assert_eq!(outside.binomial_sf_at(n, k, 7)?, SetImage::Undefined);
        let partial = |x| SetImage::Partial(PartialRange::Bounded(x));
        assert_eq!(touch.binomial_cdf_at(n, k, 7)?, partial(cdf.clone()));
        assert_eq!(touch.binomial_sf_at(n, k, 7)?, partial(sf.clone()));
        assert_eq!(RealSet::Empty.binomial_cdf_at(n, k, 7)?, SetImage::Empty);
        assert_eq!(RealSet::Empty.binomial_sf_at(n, k, 7)?, SetImage::Empty);
    }
    let wide = RealSet::from(Ball::new(D::new(5, 1), D::new(1, 11_000_000))?);
    assert_eq!(defined(wide.binomial_cdf_at(0, 0, 1)?)?, one);
    assert_eq!(defined(wide.binomial_sf_at(64, 64, 4096)?)?, zero);
    let error = RealError::Arithmetic(ConversionError::Range);
    assert_eq!(wide.binomial_sf_at(64, 63, 7), Err(error));
    Ok(())
}

#[test]
fn trial_and_precision_limits() -> Result {
    for (n, p) in [(65, 1), (u32::MAX, 7), (0, 0), (1, 4097), (64, usize::MAX)] {
        let cdf = RealSet::Empty.binomial_cdf_at(n, i64::MAX, p);
        let sf = RealSet::Empty.binomial_sf_at(n, i64::MIN, p);
        assert_eq!(cdf, Err(RealError::Limit));
        assert_eq!(sf, Err(RealError::Limit));
    }
    Ok(())
}
