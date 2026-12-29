//! Measured Poisson counts against independent sums and jump neighbors.

use numkit::{
    Ball, Context, Decimal as D,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn input(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

fn count(k: u32) -> Result<SetImage> {
    Ok(SetImage::Defined(Bounds::singleton(D::from(k))?))
}

#[test]
fn separate_mass_sums_for_each_supported_count() -> Result {
    let mut cx = Context::new(130)?;
    let mut exact = Context::UNLIMITED;
    let rate = D::from(2);
    let mut mass = cx.exp_certified(&(-&rate));
    let mut cdf = D::ZERO;
    for k in 0..=63u32 {
        // Choose a probability halfway into the kth jump, far from
        // either edge even at k=63 where the mass is about 1e-70.
        let inside = cx.mul(&mass, &D::new(5, 1));
        let p = cx.add(&cdf, &inside);
        let q = exact.sub(&D::ONE, &p);
        assert_eq!(input(p)?.poisson_inv(&rate)?, count(k)?);
        assert_eq!(input(q)?.poisson_isf(&rate)?, count(k)?);
        cdf = cx.add(&cdf, &mass);
        let numerator = cx.mul(&rate, &mass);
        mass = cx.div(&numerator, &D::from(k + 1));
    }
    Ok(())
}

#[test]
fn refine_close_to_a_jump_and_decline_an_undecided_level() -> Result {
    let rate = D::from(2);
    let mut exact = Context::UNLIMITED;
    let p = Context::new(200)?.exp_certified(&(-&rate));
    let q = exact.sub(&D::ONE, &p);
    let delta = D::new(1, 100);
    let both = SetImage::Defined(Bounds::new(D::ZERO, D::ONE)?);
    for (level, upper) in [(p, false), (q, true)] {
        let evaluate = |x: RealSet| {
            if upper {
                x.poisson_isf(&rate)
            } else {
                x.poisson_inv(&rate)
            }
        };
        let ball = RealSet::from(Ball::new(level.clone(), delta.clone())?);
        assert_eq!(evaluate(ball)?, both);
        let low = input(exact.sub(&level, &delta))?;
        let high = input(exact.add(&level, &delta))?;
        assert_eq!(evaluate(low)?, count(u32::from(upper))?);
        assert_eq!(evaluate(high)?, count(u32::from(!upper))?);
        assert_eq!(evaluate(input(level)?), Err(RealError::Unresolved));
    }
    Ok(())
}

#[test]
fn tiny_direct_tail_and_count_limits() -> Result {
    let rate = D::new(1, 120);
    // SF(63) is about 7.88e-7770.
    for (n, expected) in [(8, Ok(count(63)?)), (7, Err(RealError::Limit))] {
        let q = D::new(n, 7770);
        let p = Context::UNLIMITED.clone().sub(&D::ONE, &q);
        assert_eq!(input(q)?.poisson_isf(&rate), expected);
        assert_eq!(input(p)?.poisson_inv(&rate), expected);
    }
    let center = Context::UNLIMITED.clone().sub(&D::ONE, &D::new(9, 7770));
    let near_one = RealSet::from(Ball::new(center, D::new(1, 7770))?);
    assert_eq!(near_one.poisson_inv(&rate)?, count(63)?);

    // This level rounds to zero only downward on every comparison
    // grid. It is a finite quantile beyond the supported counts.
    let tiny = Context::new(220)?.next_plus(&D::ZERO);
    let x = input(tiny.clone())?;
    assert_eq!(x.poisson_isf(&D::from(2)), Err(RealError::Limit));
    assert_eq!(x.poisson_isf(&tiny), Err(RealError::Unresolved));
    let half = input(D::new(5, 1))?;
    assert_eq!(half.poisson_inv(&D::from(4096)), Err(RealError::Limit));
    Ok(())
}

#[test]
fn open_endpoints_rays_and_degenerate_rate() -> Result {
    let rate = D::from(2);
    let left = input(-D::ZERO)?;
    let right = input(D::ONE)?;
    assert_eq!(left.poisson_inv(&rate)?, count(0)?);
    assert_eq!(left.poisson_isf(&rate)?, SetImage::Undefined);
    assert_eq!(right.poisson_inv(&rate)?, SetImage::Undefined);
    assert_eq!(right.poisson_isf(&rate)?, count(0)?);
    assert_eq!(left.poisson_isf(&D::ZERO)?, count(0)?);
    assert_eq!(right.poisson_inv(&(-D::ZERO))?, count(0)?);
    let full = RealSet::from(Bounds::new(D::ZERO, D::ONE)?);
    let all = SetImage::Partial(PartialRange::AtLeast(D::ZERO));
    assert_eq!(full.poisson_inv(&rate)?, all);
    assert_eq!(full.poisson_isf(&rate)?, all);
    assert_eq!(full.poisson_inv(&D::ZERO)?, count(0)?);

    let low = RealSet::from(Bounds::new(-D::ONE, D::new(5, 1))?);
    let high = RealSet::from(Bounds::new(D::new(5, 1), D::from(2))?);
    let bounded = SetImage::Partial(PartialRange::Bounded(Bounds::new(D::ZERO, D::from(2))?));
    let ray = SetImage::Partial(PartialRange::AtLeast(D::from(2)));
    assert_eq!(low.poisson_inv(&rate)?, bounded);
    assert_eq!(low.poisson_isf(&rate)?, ray);
    assert_eq!(high.poisson_inv(&rate)?, ray);
    assert_eq!(high.poisson_isf(&rate)?, bounded);

    let above = RealSet::from(Ball::new(D::from(2), D::ONE)?);
    let below = RealSet::from(Ball::new(-D::ONE, D::ONE)?);
    let zero = SetImage::Partial(PartialRange::Bounded(Bounds::singleton(D::ZERO)?));
    assert_eq!(above.poisson_inv(&rate)?, SetImage::Undefined);
    assert_eq!(below.poisson_isf(&rate)?, SetImage::Undefined);
    assert_eq!(above.poisson_isf(&rate)?, zero);
    assert_eq!(below.poisson_inv(&rate)?, zero);
    assert_eq!(above.poisson_inv(&D::ZERO)?, zero);
    assert_eq!(below.poisson_isf(&D::ZERO)?, zero);
    assert_eq!(RealSet::Empty.poisson_inv(&rate)?, SetImage::Empty);
    for rate in [-D::ONE, D::NAN, D::INFINITY] {
        assert_eq!(RealSet::Empty.poisson_isf(&rate), Err(RealError::Domain));
    }
    Ok(())
}
