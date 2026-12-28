//! Compare direct half-integer tails with independently integrated densities.

use numkit::{
    Ball, Context, Decimal as D, MAX_EXPONENT,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(x) => Ok(x),
        other => Err(format!("expected defined image, got {other:?}").into()),
    }
}

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

#[test]
fn integrated_references_and_widths() -> Result {
    let mut count = 0;
    for row in include_str!("gamma_half.txt").lines() {
        let mut fields = row.split_ascii_whitespace();
        let n = fields.next().ok_or("missing index")?.parse()?;
        let mut read = || -> Result<D> { Ok(fields.next().ok_or("incomplete row")?.parse()?) };
        let x = read()?;
        let p = Bounds::new(read()?, read()?)?;
        let q = Bounds::new(read()?, read()?)?;
        assert!(fields.next().is_none());
        let input = point(x.clone())?;
        for digits in [7, 34, 68] {
            let mut cx = Context::new(digits)?;
            let lower = defined(input.gamma_p_half_at(n, digits)?)?;
            let upper = defined(input.gamma_q_half_at(n, digits)?)?;
            assert!(lower.add_with(&upper, &mut cx)?.contains(D::ONE));
            let tolerance = D::new(4, digits as i32 - 1);
            for (got, target) in [(lower, &p), (upper, &q)] {
                assert!(got.encloses(target.clone()), "n={n}, x={x}, p={digits}");
                let (lo, hi) = got.as_bounds();
                assert!(*lo > D::ZERO && *hi <= D::ONE);
                let width = got.width_with(&mut cx)?;
                assert!(width <= cx.mul(hi, &tolerance));
                count += 1;
            }
        }
    }
    assert_eq!(count, 24 * 2 * 3);
    Ok(())
}

#[test]
fn erfc_at_eight_and_tiny_lower_probability() -> Result {
    let mut cx = Context::new(256)?;
    let q = defined(point(D::from(64))?.gamma_q_half_at(0, 256)?)?;
    let edge = defined(point(D::from(8))?.erfc_at(256)?)?;
    let (lo, hi) = q.as_bounds();
    assert!(q.clone().intersection(edge).is_some());
    assert_eq!(lo.adjusted(), -29);
    let width = q.width_with(&mut cx)?;
    assert!(width <= cx.mul(hi, &D::new(4, 255)));
    let x = point(D::new(1, 120))?;
    let p = defined(x.gamma_p_half_at(63, 34)?)?;
    assert!(p.as_bounds().0 > &D::ZERO);
    assert_eq!(p.as_bounds().1.adjusted(), -7709);
    assert!(defined(x.gamma_q_half_at(63, 34)?)?.contains(D::ONE));
    Ok(())
}

#[test]
fn opposite_monotonicity_on_measured_inputs() -> Result {
    let lo = D::new(74999, 4);
    let hi = D::new(75001, 4);
    let interval = RealSet::from(Bounds::new(lo.clone(), hi.clone())?);
    let ball = RealSet::from(Ball::new(D::new(75, 1), D::new(1, 4))?);
    let a = point(lo)?;
    let b = point(hi)?;
    let p_lo = defined(a.gamma_p_half_at(7, 16)?)?.into_bounds().0;
    let p_hi = defined(b.gamma_p_half_at(7, 16)?)?.into_bounds().1;
    let q_lo = defined(b.gamma_q_half_at(7, 16)?)?.into_bounds().0;
    let q_hi = defined(a.gamma_q_half_at(7, 16)?)?.into_bounds().1;
    let p = SetImage::Defined(Bounds::new(p_lo, p_hi)?);
    let q = SetImage::Defined(Bounds::new(q_lo, q_hi)?);
    for input in [interval, ball] {
        assert_eq!(input.gamma_p_half_at(7, 16)?, p);
        assert_eq!(input.gamma_q_half_at(7, 16)?, q);
    }
    Ok(())
}

#[test]
fn clip_before_rounding_and_keep_zero() -> Result {
    let huge = D::from_parts(false, 1u8.into(), MAX_EXPONENT + 1)?;
    let interval = RealSet::from(Bounds::new(-&huge, D::ZERO)?);
    let ball = RealSet::from(Ball::new(-&huge, huge.clone())?);
    let zero = Bounds::singleton(D::ZERO)?;
    let one = Bounds::singleton(D::ONE)?;
    let origin = point(-D::ZERO)?;
    assert_eq!(defined(origin.gamma_p_half_at(0, 8)?)?, zero);
    assert_eq!(defined(origin.gamma_q_half_at(0, 8)?)?, one);
    let p = SetImage::Partial(PartialRange::Bounded(zero));
    let q = SetImage::Partial(PartialRange::Bounded(one));
    for input in [interval, ball] {
        assert_eq!(input.gamma_p_half_at(63, 16)?, p);
        assert_eq!(input.gamma_q_half_at(63, 16)?, q);
    }
    let crossed = RealSet::from(Ball::new(D::ZERO, D::ONE)?);
    let clipped = RealSet::from(Bounds::new(D::ZERO, D::ONE)?);
    let p = defined(clipped.gamma_p_half_at(0, 16)?)?;
    let q = defined(clipped.gamma_q_half_at(0, 16)?)?;
    let partial = |x| SetImage::Partial(PartialRange::Bounded(x));
    assert_eq!(crossed.gamma_p_half_at(0, 16)?, partial(p));
    assert_eq!(crossed.gamma_q_half_at(0, 16)?, partial(q));
    Ok(())
}

#[test]
fn coverage_and_limits() -> Result {
    let empty = RealSet::Empty;
    assert_eq!(empty.gamma_p_half_at(0, 1)?, SetImage::Empty);
    assert_eq!(empty.gamma_q_half_at(0, 1)?, SetImage::Empty);
    let negative = point(-D::ONE)?;
    assert_eq!(negative.gamma_p_half_at(0, 7)?, SetImage::Undefined);
    assert_eq!(negative.gamma_q_half_at(0, 7)?, SetImage::Undefined);
    for (n, p) in [(64, 1), (u32::MAX, 1), (0, 0), (0, 257), (0, usize::MAX)] {
        assert_eq!(empty.gamma_p_half_at(n, p), Err(RealError::Limit));
        assert_eq!(empty.gamma_q_half_at(n, p), Err(RealError::Limit));
    }
    let mut exact = Context::UNLIMITED;
    let excess = exact.add(&D::ONE, &D::new(1, 90));
    let outside = RealSet::from(Ball::new(D::from(63), excess)?);
    assert_eq!(outside.gamma_p_half_at(0, 1), Err(RealError::Limit));
    assert_eq!(outside.gamma_q_half_at(0, 1), Err(RealError::Limit));
    Ok(())
}
