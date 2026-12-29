//! Beta quantiles and inverse survival for measured probabilities.

use numkit::{
    Ball, Context, Decimal as D, MAX_EXPONENT,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;
const HALF: D = D::new(5, 1);

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(y) => Ok(y),
        other => Err(format!("expected defined quantile, got {other:?}").into()),
    }
}

#[test]
fn arb_inverses_and_reflected_upper_tails() -> Result {
    let mut count = 0;
    for row in include_str!("beta_quantiles.txt").lines() {
        let [i, j, q, l, h]: [&str; 5] = row
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "missing reference field")?;
        let a = D::new(5 * i.parse::<i128>()?, 1);
        let b = D::new(5 * j.parse::<i128>()?, 1);
        let p = match i {
            "11" => 128,
            "5" => 34,
            _ => 16,
        };
        let reference = Bounds::new(l.parse()?, h.parse()?)?;
        let other = Bounds::singleton(D::ONE)?.sub_with(&reference, &mut Context::new(p + 32)?)?;
        let x = point(q.parse()?)?;
        let direct = defined(x.beta_inv_at(&a, &b, p)?)?;
        let reflected = defined(x.beta_isf_at(&b, &a, p)?)?;
        let mut cx = Context::new(p)?;
        assert_eq!(direct, reference.round_with(&mut cx)?, "{i} {j} {q}");
        assert_eq!(reflected, other.round_with(&mut cx)?, "{i} {j} {q}");
        count += 1;
    }
    assert_eq!(count, 12);
    Ok(())
}

#[test]
fn exact_endpoints_and_clipping() -> Result {
    let zero = Bounds::singleton(D::ZERO)?;
    let one = Bounds::singleton(D::ONE)?;
    let unit = Bounds::new(D::ZERO, D::ONE)?;
    let b = D::new(645, 1);
    for (p, quantile, isf) in [
        (point(-D::ZERO)?, zero.clone(), one.clone()),
        (point(D::ONE)?, one.clone(), zero.clone()),
        (RealSet::from(unit.clone()), unit.clone(), unit.clone()),
    ] {
        assert_eq!(defined(p.beta_inv_at(&HALF, &b, 1)?)?, quantile);
        assert_eq!(defined(p.beta_isf_at(&HALF, &b, 128)?)?, isf);
    }
    for (p, quantile, isf) in [
        (Ball::new(-D::ONE, D::ONE)?, zero.clone(), one.clone()),
        (Ball::new(D::from(2), D::ONE)?, one, zero),
        (Ball::new(HALF, D::ONE)?, unit.clone(), unit),
    ] {
        let x = RealSet::from(p);
        assert_eq!(
            x.beta_inv_at(&HALF, &b, 16)?,
            SetImage::Partial(PartialRange::Bounded(quantile))
        );
        assert_eq!(
            x.beta_isf_at(&HALF, &b, 16)?,
            SetImage::Partial(PartialRange::Bounded(isf))
        );
    }
    for x in [point(-D::ONE)?, point(D::from(2))?] {
        assert_eq!(x.beta_inv_at(&HALF, &b, 16)?, SetImage::Undefined);
        assert_eq!(x.beta_isf_at(&HALF, &b, 16)?, SetImage::Undefined);
    }
    Ok(())
}

#[test]
fn symmetry_and_small_coordinates_in_balls() -> Result {
    let median = point(HALF)?;
    for i in (1..=65).step_by(2) {
        let a = D::new(i * 5, 1);
        let half = SetImage::Defined(Bounds::singleton(HALF)?);
        assert_eq!(median.beta_inv_at(&a, &a, 1)?, half);
        assert_eq!(median.beta_isf_at(&a, &a, 128)?, half);
    }
    // For a = 1/2 and b = 1 the lower quantile is p². A tiny
    // distance from one in the survival level must give the same result.
    let tiny = D::new(1, 160);
    let mut cx = Context::new(360)?;
    let near_one = cx.sub(&D::ONE, &D::new(2, 160));
    let x = RealSet::from(Ball::new(D::new(2, 160), tiny.clone())?);
    let y = RealSet::from(Ball::new(near_one, tiny.clone())?);
    let left = defined(x.beta_inv_at(&HALF, &D::ONE, 24)?)?;
    let right = defined(y.beta_isf_at(&HALF, &D::ONE, 24)?)?;
    assert_eq!(left, right);
    assert!(left.encloses(Bounds::new(D::new(1, 320), D::new(9, 320))?));
    assert!(Bounds::new(D::new(99, 322), D::new(901, 322))?.encloses(left));
    let around = RealSet::from(Ball::new(HALF, tiny.clone())?);
    let levels = RealSet::from(Bounds::new(cx.sub(&HALF, &tiny), cx.add(&HALF, &tiny))?);
    let result = around.beta_inv_at(&HALF, &HALF, 16)?;
    assert_eq!(result, levels.beta_isf_at(&HALF, &HALF, 16)?);
    assert!(defined(result)?.contains(HALF));
    Ok(())
}

#[test]
fn positive_levels_below_the_cutoff_do_not_become_endpoints() -> Result {
    let cutoff = D::from_parts(false, 1u8.into(), -1_000_000_000_000)?;
    let x = RealSet::from(Ball::new(D::ONE, cutoff.clone())?);
    let expected = D::from_parts(false, 1u8.into(), -2_000_000_000_000)?;
    let SetImage::Partial(PartialRange::Bounded(range)) = x.beta_isf_at(&HALF, &D::ONE, 16)? else {
        return Err("missing partial quantile".into());
    };
    assert!(range.contains_zero() && range.contains(expected));
    // Upward projection of this positive value lands on the cutoff.
    let mut cx = Context::new(200)?;
    let below = cx.next_minus(&cutoff);
    let underflow = D::from_parts(false, 1u8.into(), -MAX_EXPONENT - 501)?;
    for tiny in [below, underflow] {
        let level = point(tiny.clone())?;
        let near_one = RealSet::from(Ball::new(D::ONE, tiny)?);
        for x in [level, near_one] {
            assert_eq!(x.beta_inv_at(&HALF, &D::ONE, 16), Err(RealError::Limit));
            assert_eq!(x.beta_isf_at(&D::ONE, &HALF, 16), Err(RealError::Limit));
        }
    }
    Ok(())
}

#[test]
fn integer_delegation_and_work_limits() -> Result {
    let input = RealSet::from(Bounds::new(D::new(125, 3), D::new(75, 2))?);
    for (i, j) in [(1, 1), (2, 3), (64, 1)] {
        let (a, b) = (D::from(i), D::from(j));
        assert_eq!(
            input.beta_inv_at(&a, &b, 16)?,
            input.regularized_beta_inv_at(i, j, 16)?
        );
        assert_eq!(
            input.beta_isf_at(&a, &b, 16)?,
            input.regularized_beta_complement_inv_at(i, j, 16)?
        );
    }
    let x = RealSet::Empty;
    assert_eq!(x.beta_inv_at(&HALF, &D::new(645, 1), 128)?, SetImage::Empty);
    for b in [D::NAN, D::INFINITY, -D::ZERO, -D::ONE] {
        assert_eq!(x.beta_isf_at(&HALF, &b, 16), Err(RealError::Domain));
    }
    for (b, p) in [
        (D::from(65), 1),
        (D::new(499, 3), 16),
        (HALF, 0),
        (D::ONE, 129),
    ] {
        assert_eq!(x.beta_inv_at(&HALF, &b, p), Err(RealError::Limit));
    }
    Ok(())
}
