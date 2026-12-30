//! Inverse Fisher F checks with one or two odd degrees.

use numkit::{
    Ball, Context, Decimal as D,
    real::{Bounds, DecimalSet as RealSet, PartialRange, RealError, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;
const HALF: D = D::new(5, 1);

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

fn defined(y: SetImage) -> Result<Bounds> {
    match y {
        SetImage::Defined(v) => Ok(v),
        other => Err(format!("expected a bounded quantile, got {other:?}").into()),
    }
}

#[test]
fn independent_incomplete_beta_inverses() -> Result {
    let mut count = 0;
    for row in include_str!("f_odd_quantiles.txt").lines() {
        let mut fields = row.split_ascii_whitespace();
        let i = fields.next().ok_or("i")?.parse()?;
        let j = fields.next().ok_or("j")?.parse()?;
        let q: D = fields.next().ok_or("p")?.parse()?;
        let a: D = fields.next().ok_or("low")?.parse()?;
        let b: D = fields.next().ok_or("high")?.parse()?;
        let reference = Bounds::new(a, b)?;
        let p = if i == 11 {
            128
        } else if i == 5 {
            34
        } else {
            16
        };
        let mut cx = Context::new(p)?;
        let expected = reference.round_with(&mut cx)?;
        let x = point(q.clone())?;
        let actual = defined(x.f_inv_at(i, j, p)?)?;
        assert_eq!(actual, expected, "F({i},{j}), q={q:?}");
        let opposite = defined(x.f_isf_at(j, i, p)?)?;
        let product = actual.mul_with(&opposite, &mut cx)?;
        assert!(product.contains(D::ONE));
        count += 1;
    }
    assert_eq!(count, 12);
    Ok(())
}

#[test]
fn closed_forms_and_exact_median() -> Result {
    let half = point(HALF)?;
    let one = SetImage::Defined(Bounds::singleton(D::ONE)?);
    for i in (1..=65).step_by(2) {
        assert_eq!(half.f_inv_at(i, i, 1)?, one);
        assert_eq!(half.f_isf_at(i, i, 128)?, one);
    }
    // For F(2,j) survival is (1+2x/j)^(-j/2).
    // At x = 3j/2 it is exactly 2^(-j).
    let mut cx = Context::new(70)?;
    let mut q = D::ONE;
    for j in 1..=17 {
        q = cx.mul(&q, &HALF);
        if ![1, 3, 17].contains(&j) {
            continue;
        }
        let x = D::new(15 * i128::from(j), 1);
        let p = point(cx.sub(&D::ONE, &q))?;
        let y = defined(p.f_inv_at(2, j, 16)?)?;
        assert_eq!(y, defined(point(q.clone())?.f_isf_at(2, j, 16)?)?);
        assert!(y.contains(x.clone()));
        assert!(y.width_with(&mut cx)? <= D::new(2, 14));
        let reciprocal = defined(point(q.clone())?.f_inv_at(j, 2, 16)?)?;
        let exact = Bounds::singleton(D::ONE)?.div_with(&Bounds::singleton(x)?, &mut cx)?;
        assert!(reciprocal.encloses(exact));
    }
    Ok(())
}

#[test]
fn forward_series_at_the_early_stop() -> Result {
    // For F(2,99) the smaller coordinate z crosses 0.01 at x = 1/2.
    // The survival probability squared is (99/(99+2x))^99.
    let mut cx = Context::new(92)?;
    let n = Bounds::singleton(D::from(99))?;
    let one = Bounds::singleton(D::ONE)?;
    for x in ["0.49999999999999999999", "0.5", "0.50000000000000000001"] {
        let arg = Bounds::singleton(x.parse()?)?;
        let denominator = n.add_with(&arg.add_with(&arg, &mut cx)?, &mut cx)?;
        let w = n.div_with(&denominator, &mut cx)?;
        let mut power = one.clone();
        for _ in 0..99 {
            power = power.mul_with(&w, &mut cx)?;
        }
        let sf = power.sqrt_with(&mut cx)?;
        let cdf = one.sub_with(&sf, &mut cx)?;
        let input = RealSet::from(arg);
        assert!(defined(input.f_cdf_at(2, 99, 34)?)?.encloses(cdf));
        assert!(defined(input.f_sf_at(2, 99, 34)?)?.encloses(sf));
    }
    Ok(())
}

#[test]
fn measured_switch_and_almost_unit_probabilities() -> Result {
    let mut cx = Context::UNLIMITED;
    let tiny = D::new(1, 80);
    let around = RealSet::from(Ball::new(HALF, tiny.clone())?);
    let left = cx.sub(&HALF, &tiny);
    let right = cx.add(&HALF, &tiny);
    let interval = RealSet::from(Bounds::new(left, right)?);
    let y = defined(around.f_inv_at(3, 5, 34)?)?;
    assert_eq!(y, defined(interval.f_inv_at(3, 5, 34)?)?);
    assert_eq!(y, defined(around.f_isf_at(3, 5, 34)?)?);
    let near_one = cx.sub(&D::ONE, &D::new(2, 80));
    let ball = RealSet::from(Ball::new(near_one, tiny.clone())?);
    let small = RealSet::from(Bounds::new(tiny, D::new(3, 80))?);
    let quantiles = defined(ball.f_inv_at(5, 1, 16)?)?;
    assert_eq!(quantiles, defined(small.f_isf_at(5, 1, 16)?)?);
    assert!(quantiles.as_bounds().0.adjusted() > 150);
    let recovered = defined(RealSet::from(quantiles).f_sf_at(5, 1, 34)?)?;
    assert!(recovered.contains(D::new(1, 80)));
    assert!(recovered.contains(D::new(3, 80)));
    Ok(())
}

#[test]
fn support_contacts_and_limits() -> Result {
    let zero = Bounds::singleton(D::ZERO)?;
    let unit = SetImage::Defined(zero.clone());
    assert_eq!(point(D::ZERO)?.f_inv_at(1, 129, 7)?, unit);
    assert_eq!(point(D::ONE)?.f_isf_at(128, 1, 7)?, unit);
    assert_eq!(point(D::ONE)?.f_inv_at(1, 1, 7)?, SetImage::Undefined);
    assert_eq!(point(D::ZERO)?.f_isf_at(1, 2, 7)?, SetImage::Undefined);
    let full = RealSet::from(Ball::new(HALF, D::ONE)?);
    let all = SetImage::Partial(PartialRange::AtLeast(D::ZERO));
    assert_eq!(full.f_inv_at(1, 4, 16)?, all);
    assert_eq!(full.f_isf_at(1, 4, 16)?, all);
    let tangent = RealSet::from(Ball::new(-D::ONE, D::ONE)?);
    let only_zero = SetImage::Partial(PartialRange::Bounded(zero));
    assert_eq!(tangent.f_inv_at(3, 1, 16)?, only_zero);
    assert_eq!(tangent.f_isf_at(3, 1, 16)?, SetImage::Undefined);
    let left = RealSet::from(Bounds::new(D::ZERO, HALF)?);
    let right = RealSet::from(Bounds::new(HALF, D::ONE)?);
    let ray = SetImage::Partial(PartialRange::AtLeast(D::ONE));
    assert_eq!(left.f_isf_at(3, 3, 16)?, ray);
    assert_eq!(right.f_inv_at(3, 3, 16)?, ray);
    let small = point(D::from_parts(false, 1u8.into(), -1_000_000_000_001)?)?;
    assert_eq!(small.f_inv_at(1, 2, 16), Err(RealError::Limit));
    assert_eq!(small.f_isf_at(3, 1, 16), Err(RealError::Limit));
    let x = RealSet::Empty;
    assert_eq!(x.f_inv_at(1, 129, 128)?, SetImage::Empty);
    assert_eq!(x.f_isf_at(0, 1, 1), Err(RealError::Domain));
    for (i, j, p) in [(129, 2, 7), (u32::MAX, 1, 1), (3, 2, 0), (1, 1, 129)] {
        assert_eq!(x.f_inv_at(i, j, p), Err(RealError::Limit));
    }
    Ok(())
}
