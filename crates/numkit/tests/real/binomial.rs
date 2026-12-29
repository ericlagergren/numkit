//! Binomial tails against independent Bernoulli convolutions.

use numkit::{
    Ball, Context, Decimal as D, MAX_EXPONENT, Rational as Q,
    discrete::Binomial,
    real::{Bounds, DecimalSet as RealSet, PartialRange, RealError, SetImage},
};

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
            let law = Binomial::new(n, p.clone())?;
            let mut cumulative = Q::ZERO;
            for (k, weight) in (0i64..).zip(&weights) {
                cumulative += weight;
                let upper = Q::ONE - &cumulative;
                let cdf = defined(input.binomial_cdf_at(n, k, 140)?)?;
                let sf = defined(input.binomial_sf_at(n, k, 140)?)?;
                let pmf = defined(input.binomial_pmf_at(n, k, 140)?)?;
                assert_eq!(pmf, Bounds::singleton(weight.to_decimal(&mut exact))?);
                // Each mass is a multiple of 4^(-n), so 128 places suffice.
                assert_eq!(cdf, Bounds::singleton(cumulative.to_decimal(&mut exact))?);
                assert_eq!(sf, Bounds::singleton(upper.to_decimal(&mut exact))?);
                // Test each jump exactly and just across it. The
                // perturbation is smaller than the least possible mass.
                let at = RealSet::from(cdf.clone());
                let from_tail = RealSet::from(sf.clone());
                let target = Bounds::singleton(D::from(k))?;
                assert_eq!(defined(at.binomial_quantile(&law)?)?, target);
                assert_eq!(defined(from_tail.binomial_isf(&law)?)?, target);
                if k < i64::from(n) {
                    let delta = D::new(1, 140);
                    let p = cdf.into_bounds().0;
                    let q = sf.into_bounds().0;
                    let left = RealSet::from(Bounds::new(p.clone(), exact.add(&p, &delta))?);
                    let right = RealSet::from(Bounds::new(exact.sub(&q, &delta), q)?);
                    let jump = Bounds::new(D::from(k), D::from(k + 1))?;
                    assert_eq!(defined(left.binomial_quantile(&law)?)?, jump);
                    assert_eq!(defined(right.binomial_isf(&law)?)?, jump);
                }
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
    // 2^-64 = 5.42101086…e-20.
    let expected = Bounds::new(D::new(5_421_010, 26), D::new(5_421_011, 26))?;
    assert_eq!(defined(wide.binomial_sf_at(64, 63, 7)?)?, expected);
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

#[test]
fn quantiles_preserve_tiny_offsets_and_exact_tails() -> Result {
    let law = Binomial::new(3, Q::new(1, 2)?)?;
    let radius = D::new(1, 120);
    let ball = RealSet::from(Ball::new(D::new(5, 1), radius.clone())?);
    let counts = Bounds::new(D::ONE, D::from(2))?;
    assert_eq!(defined(ball.binomial_quantile(&law)?)?, counts);
    assert_eq!(defined(ball.binomial_isf(&law)?)?, counts);

    // A single jump at 10^-7680. At equality both comparisons include k.
    let rare = radius.to_rational()?;
    let tail = Binomial::new(64, rare.clone())?;
    let common = Binomial::new(64, Q::ONE - rare)?;
    let exact = D::new(1, 7680);
    let at = RealSet::from(Bounds::singleton(exact.clone())?);
    assert_eq!(
        defined(at.binomial_quantile(&common)?)?,
        Bounds::singleton(D::ZERO)?
    );
    assert_eq!(
        defined(at.binomial_isf(&tail)?)?,
        Bounds::singleton(D::from(63))?
    );
    let crossed = RealSet::from(Ball::new(exact, D::new(1, 7681))?);
    assert_eq!(
        defined(crossed.binomial_quantile(&common)?)?,
        Bounds::new(D::ZERO, D::ONE)?
    );
    assert_eq!(
        defined(crossed.binomial_isf(&tail)?)?,
        Bounds::new(D::from(63), D::from(64))?
    );
    Ok(())
}

#[test]
fn quantile_coverage_endpoints_and_degenerate_support() -> Result {
    let law = Binomial::new(9, Q::new(1, 3)?)?;
    let low = Bounds::singleton(D::ZERO)?;
    let high = Bounds::singleton(D::from(9))?;
    let zero = RealSet::from(low.clone());
    let one = RealSet::from(Bounds::singleton(D::ONE)?);
    assert_eq!(defined(zero.binomial_quantile(&law)?)?, low);
    assert_eq!(defined(zero.binomial_isf(&law)?)?, high);
    assert_eq!(defined(one.binomial_quantile(&law)?)?, high);
    assert_eq!(defined(one.binomial_isf(&law)?)?, low);

    let above = RealSet::from(Ball::new(D::from(3), D::ONE)?);
    let touch = RealSet::from(Ball::new(D::from(2), D::ONE)?);
    let below = RealSet::from(Ball::new(-D::ONE, D::ONE)?);
    let partial = |x| SetImage::Partial(PartialRange::Bounded(x));
    assert_eq!(touch.binomial_quantile(&law)?, partial(high.clone()));
    assert_eq!(touch.binomial_isf(&law)?, partial(low.clone()));
    assert_eq!(below.binomial_quantile(&law)?, partial(low.clone()));
    assert_eq!(below.binomial_isf(&law)?, partial(high.clone()));
    for (law, expected) in [
        (Binomial::new(0, Q::new(1, 2)?)?, low.clone()),
        (Binomial::new(9, Q::ZERO)?, low),
        (Binomial::new(9, Q::ONE)?, high),
    ] {
        assert_eq!(RealSet::Empty.binomial_quantile(&law)?, SetImage::Empty);
        assert_eq!(above.binomial_isf(&law)?, SetImage::Undefined);
        assert_eq!(defined(zero.binomial_quantile(&law)?)?, expected);
        assert_eq!(defined(one.binomial_isf(&law)?)?, expected);
        assert_eq!(touch.binomial_quantile(&law)?, partial(expected.clone()));
        assert_eq!(below.binomial_isf(&law)?, partial(expected));
    }
    Ok(())
}

#[test]
fn quantile_trial_and_conversion_budgets() -> Result {
    let law = Binomial::new(Binomial::MAX_TRIALS, Q::new(1, 2)?)?;
    let half = RealSet::from(Bounds::singleton(D::new(5, 1))?);
    let midpoint = Bounds::singleton(D::from(2048))?;
    assert_eq!(defined(half.binomial_quantile(&law)?)?, midpoint);
    assert_eq!(defined(half.binomial_isf(&law)?)?, midpoint);

    let law = Binomial::new(1, Q::new(1, 2)?)?;
    let edge = RealSet::from(Bounds::singleton(D::new(1, 16_384))?);
    assert_eq!(
        defined(edge.binomial_quantile(&law)?)?,
        Bounds::singleton(D::ZERO)?
    );
    assert_eq!(
        defined(edge.binomial_isf(&law)?)?,
        Bounds::singleton(D::ONE)?
    );
    let tiny = D::from_parts(false, 1u8.into(), -MAX_EXPONENT)?;
    let remote = RealSet::from(Bounds::singleton(tiny.clone())?);
    let wide = RealSet::from(Ball::new(D::new(5, 1), tiny)?);
    let outside = RealSet::from(Bounds::singleton(D::new(1, 16_385))?);
    // In both cases the exact left endpoint is 1/2. The budget
    // applies to the terms of the sum before cancellation.
    let crossed = |k: i32| -> Result<RealSet> {
        let radius = D::new(1, -k);
        let center = Context::UNLIMITED.clone().add(&radius, &D::new(5, 1));
        Ok(RealSet::from(Ball::new(center, radius)?))
    };
    let bounded = PartialRange::Bounded(Bounds::new(D::ZERO, D::ONE)?);
    assert_eq!(
        crossed(16_384)?.binomial_quantile(&law)?,
        SetImage::Partial(bounded)
    );
    let constant = Binomial::new(4096, Q::ONE)?;
    let beyond = crossed(16_385)?;
    assert_eq!(beyond.binomial_quantile(&law), Err(RealError::Limit));
    assert_eq!(beyond.binomial_isf(&law), Err(RealError::Limit));
    let fixed = PartialRange::Bounded(Bounds::singleton(D::from(4096))?);
    assert_eq!(beyond.binomial_isf(&constant)?, SetImage::Partial(fixed));
    for x in [remote, wide, outside] {
        assert_eq!(x.binomial_quantile(&law), Err(RealError::Limit));
        assert_eq!(x.binomial_isf(&law), Err(RealError::Limit));
        assert_eq!(
            defined(x.binomial_isf(&constant)?)?,
            Bounds::singleton(D::from(4096))?
        );
    }
    Ok(())
}

#[test]
fn mass_includes_interior_peaks_and_direct_small_values() -> Result {
    let half = D::new(5, 1);
    let unit = RealSet::from(Bounds::new(D::ZERO, D::ONE)?);
    let peak = Bounds::new(D::ZERO, half.clone())?;
    assert_eq!(defined(unit.binomial_pmf_at(2, 1, 34)?)?, peak);
    let interval = RealSet::from(Bounds::new(D::new(25, 2), D::new(75, 2))?);
    let ball = RealSet::from(Ball::new(half, D::new(25, 2))?);
    // For n=3 and k=1 the peak is 4/9 at p=1/3. The smaller
    // endpoint value is 9/64 at p=3/4.
    let range = Bounds::new(D::new(140625, 6), D::new(4444445, 7))?;
    for x in [interval, ball] {
        assert_eq!(defined(x.binomial_pmf_at(3, 1, 7)?)?, range);
        assert_eq!(defined(x.binomial_pmf_at(3, 2, 7)?)?, range);
        assert_eq!(
            defined(x.binomial_pmf_at(3, 0, 7)?)?,
            Bounds::new(D::new(15625, 6), D::new(421875, 6))?
        );
    }
    let tiny = D::new(1, 120);
    let center = Context::UNLIMITED.clone().sub(&D::ONE, &D::new(2, 120));
    let near_one = RealSet::from(Ball::new(center, tiny.clone())?);
    let near_zero = RealSet::from(Ball::new(D::new(2, 120), tiny)?);
    let mass = Bounds::new(D::new(1, 7680), D::new(3i128.pow(64), 7680))?;
    assert_eq!(defined(near_one.binomial_pmf_at(64, 0, 34)?)?, mass);
    assert_eq!(defined(near_zero.binomial_pmf_at(64, 64, 34)?)?, mass);
    Ok(())
}

#[test]
fn mass_endpoints_clipping_and_limits() -> Result {
    let zero = Bounds::singleton(D::ZERO)?;
    let one = Bounds::singleton(D::ONE)?;
    let p0 = RealSet::from(zero.clone());
    let p1 = RealSet::from(one.clone());
    for n in [1, 3, 64] {
        assert_eq!(defined(p0.binomial_pmf_at(n, 0, 1)?)?, one);
        assert_eq!(defined(p1.binomial_pmf_at(n, 0, 1)?)?, zero);
        assert_eq!(defined(p0.binomial_pmf_at(n, i64::from(n), 16)?)?, zero);
        assert_eq!(defined(p1.binomial_pmf_at(n, i64::from(n), 16)?)?, one);
    }
    let x = RealSet::from(Bounds::new(-D::ONE, D::from(2))?);
    let partial = |r| SetImage::Partial(PartialRange::Bounded(r));
    assert_eq!(x.binomial_pmf_at(0, 0, 4096)?, partial(one.clone()));
    for k in [i64::MIN, -1, 65, i64::MAX] {
        assert_eq!(x.binomial_pmf_at(64, k, 1)?, partial(zero.clone()));
    }
    assert_eq!(
        x.binomial_pmf_at(2, 1, 7)?,
        partial(Bounds::new(D::ZERO, D::new(5, 1))?)
    );
    let exterior = RealSet::from(Ball::new(D::from(3), D::ONE)?);
    let tangent = RealSet::from(Ball::new(D::from(2), D::ONE)?);
    assert_eq!(exterior.binomial_pmf_at(0, 0, 7)?, SetImage::Undefined);
    assert_eq!(tangent.binomial_pmf_at(64, 64, 1)?, partial(one));
    assert_eq!(RealSet::Empty.binomial_pmf_at(64, 2, 1)?, SetImage::Empty);
    for (n, p) in [(65, 1), (2, 0), (3, 4097)] {
        assert_eq!(
            RealSet::Empty.binomial_pmf_at(n, 0, p),
            Err(RealError::Limit)
        );
    }
    Ok(())
}
