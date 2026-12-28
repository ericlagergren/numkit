//! Certified quantiles and inverse survival for the odd Student t laws.

use numkit::{Ball, Context, Decimal as D};
use numkit_real::{Bounds, PartialRange, RealError, RealSet, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;
const HALF: D = D::new(5, 1);
const QUARTER: D = D::new(25, 2);

fn point(p: D) -> Result<RealSet> {
    Ok(Bounds::singleton(p)?.into())
}

fn defined(y: SetImage) -> Result<Bounds> {
    match y {
        SetImage::Defined(b) => Ok(b),
        other => Err(format!("expected a bounded quantile, got {other:?}").into()),
    }
}

#[test]
fn independent_incomplete_beta_brackets() -> Result {
    // Straddle both changes of formula, at |p−1/2| = 1/8 and
    // t = √ν for ν = 63. Include the exponent limit at ν = 1.
    let mut count = 0;
    for row in include_str!("student_odd_quantiles.txt").lines() {
        let mut fields = row.split_ascii_whitespace();
        let df = fields.next().ok_or("df")?.parse()?;
        let q: D = fields.next().ok_or("q")?.parse()?;
        let a: D = fields.next().ok_or("low")?.parse()?;
        let b: D = fields.next().ok_or("high")?.parse()?;
        let reference = Bounds::new(a, b)?;
        let p = if q.adjusted() == -5_000_000_000 {
            128
        } else {
            16
        };
        let mut cx = Context::new(p)?;
        let expected = reference.round_with(&mut cx)?;
        let probability = point(q.clone())?;
        let y = defined(probability.student_t_isf_at(df, p)?)?;
        assert_eq!(y, expected, "ν={df}, q={q:?}");
        count += 1;
    }
    assert_eq!(count, 12);
    Ok(())
}

#[test]
fn cauchy_quarters_and_median() -> Result {
    let half = point(HALF)?;
    let zero = SetImage::Defined(Bounds::singleton(D::ZERO)?);
    for df in (1..64).step_by(2) {
        assert_eq!(half.student_t_inv_at(df, 128)?, zero);
        assert_eq!(half.student_t_isf_at(df, 1)?, zero);
    }
    let quarters = RealSet::from(Ball::new(HALF, QUARTER)?);
    let range = SetImage::Defined(Bounds::new(-D::ONE, D::ONE)?);
    assert_eq!(quarters.student_t_inv_at(1, 34)?, range);
    assert_eq!(quarters.student_t_isf_at(1, 34)?, range);
    let low = D::new(125, 3);
    let q = point(low.clone())?;
    let t = defined(q.student_t_isf_at(1, 34)?)?;
    let mut cx = Context::new(70)?;
    let root = Bounds::singleton(D::from(2))?.sqrt_with(&mut cx)?;
    let exact = root.add_with(&Bounds::singleton(D::ONE)?, &mut cx)?;
    assert!(t.encloses(exact));
    let recovered = defined(RealSet::from(t).cauchy_sf_at(48)?)?;
    assert!(recovered.contains(low));
    Ok(())
}

#[test]
fn tiny_median_offsets_and_opposite_tails() -> Result {
    let mut cx = Context::UNLIMITED;
    let tiny = D::new(1, 180);
    let center = cx.add(&HALF, &D::new(2, 180));
    let ball = RealSet::from(Ball::new(center, tiny.clone())?);
    let left = point(tiny.clone())?;
    let right = point(cx.sub(&D::ONE, &tiny))?;
    for df in [1, 9, 63] {
        let y = defined(ball.student_t_inv_at(df, 16)?)?;
        let (lo, hi) = y.as_bounds();
        assert!(*lo > D::ZERO && lo < hi);
        assert_eq!(lo.adjusted(), -180);
        assert_eq!(hi.adjusted(), -180);
        assert_eq!(defined(ball.student_t_isf_at(df, 16)?)?, y.try_neg()?);
        let upper = defined(left.student_t_isf_at(df, 16)?)?;
        assert_eq!(upper, defined(right.student_t_inv_at(df, 16)?)?);
        let lower = upper.clone().try_neg()?;
        assert_eq!(lower, defined(left.student_t_inv_at(df, 16)?)?);
        let recovered = defined(RealSet::from(upper).student_t_sf_at(df, 34)?)?;
        assert!(recovered.contains(tiny.clone()));
    }
    Ok(())
}

#[test]
fn singular_endpoints_and_work_window() -> Result {
    let x = |a, b| -> Result<RealSet> { Ok(Bounds::new(a, b)?.into()) };
    for input in [point(-D::ZERO)?, point(D::ONE)?, x(-D::ONE, D::ZERO)?] {
        assert_eq!(input.student_t_inv_at(3, 7)?, SetImage::Undefined);
        assert_eq!(input.student_t_isf_at(63, 7)?, SetImage::Undefined);
    }
    let full = x(D::ZERO, D::ONE)?;
    assert_eq!(
        full.student_t_inv_at(63, 1)?,
        SetImage::Partial(PartialRange::Entire)
    );
    let left = x(D::ZERO, QUARTER)?;
    let negative = SetImage::Partial(PartialRange::AtMost(-D::ONE));
    let positive = SetImage::Partial(PartialRange::AtLeast(D::ONE));
    assert_eq!(left.student_t_inv_at(1, 16)?, negative);
    assert_eq!(left.student_t_isf_at(1, 16)?, positive);
    let right = RealSet::from(Ball::new(D::ONE, QUARTER)?);
    assert_eq!(right.student_t_inv_at(1, 16)?, positive);
    assert_eq!(right.student_t_isf_at(1, 16)?, negative);
    let tiny = point(D::from_parts(false, 1u8.into(), -1_000_000_000_001)?)?;
    assert_eq!(tiny.student_t_inv_at(1, 16), Err(RealError::Limit));
    assert_eq!(tiny.student_t_isf_at(63, 16), Err(RealError::Limit));
    Ok(())
}
