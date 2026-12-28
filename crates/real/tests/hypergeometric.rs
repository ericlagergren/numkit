//! Signed inputs, a rational series oracle and independent Bessel values.

use numkit::{Ball, Context, Decimal as D, Rational, Rounding};
use numkit_real::{Bounds, DecimalSet as RealSet, RealError, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(bounds) => Ok(bounds),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

// Sum forward with exact rationals. The term at 128 is nonnegative and
// every later absolute ratio is at most 64/129² for these inputs.
fn reference(b: u32, x: &D) -> Result<Bounds> {
    let q = x.to_rational()?;
    let mut sum = Rational::ONE;
    let mut term = Rational::ONE;
    for j in 1..=128u128 {
        term *= &q;
        term *= Rational::new(1, j * (u128::from(b) + j - 1))?;
        if j < 128 {
            sum += &term;
        }
    }
    let error = &term + &term;
    let cx = Context::new(110)?;
    Ok(Bounds::new(
        (&sum - &error).to_decimal(&mut cx.with_rounding(Rounding::Floor)),
        (&sum + &error).to_decimal(&mut cx.with_rounding(Rounding::Ceiling)),
    )?)
}

#[test]
fn exact_series_across_signs() -> Result {
    for b in [1, 2, 7, 64] {
        for x in [-64, -16, -1, 0, 1, 16, 64] {
            let target = reference(b, &D::from(x))?;
            let input = RealSet::from(Bounds::singleton(D::from(x))?);
            for p in [7, 34, 68] {
                let got = defined(input.hyp0f1_at(b as i32, p)?)?;
                assert!(got.encloses(target.clone()), "b={b} x={x} p={p}");
                let mut cx = Context::new(p)?;
                let scale = got.as_bounds().1.abs();
                let tolerance = cx.mul(&scale, &D::new(3, p as i32 - 1));
                assert!(got.width_with(&mut cx)? <= tolerance);
                if x == 0 {
                    assert_eq!(got, Bounds::singleton(D::ONE)?);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn mixed_measurements_split_before_cosine_bound() -> Result {
    let left = D::from(-64);
    let right = D::new(125, 3);
    let interval = RealSet::from(Bounds::new(left.clone(), right.clone())?);
    let ball = RealSet::from(Ball::new(D::new(-319375, 4), D::new(320625, 4))?);
    let got = defined(interval.hyp0f1_at(1, 16)?)?;
    assert_eq!(defined(ball.hyp0f1_at(1, 16)?)?, got);
    assert!(got.as_bounds().0 >= &-D::ONE);
    assert!(got.as_bounds().1 < &D::new(113, 2));
    for x in [-64, -32, -16, -8, -4, -1, 0] {
        assert!(got.encloses(reference(1, &D::from(x))?));
    }
    for x in [D::new(625, 4), right] {
        assert!(got.encloses(reference(1, &x)?));
    }
    let negative = RealSet::from(Bounds::new(left, D::ZERO)?);
    let unit = Bounds::new(-D::ONE, D::ONE)?;
    assert!(unit.encloses(defined(negative.hyp0f1_at(1, 16)?)?));
    Ok(())
}

#[test]
fn bessel_values_and_opposite_sides_of_first_zero() -> Result {
    let mut count = 0;
    let mut roots = 0;
    let mut exact = Context::UNLIMITED;
    for line in include_str!("../../numkit/tests/bessel.txt").lines() {
        let mut row = line.split_whitespace();
        let n: i32 = row.next().ok_or("order")?.parse()?;
        let x: D = row.next().ok_or("argument")?.parse()?;
        let order = n.unsigned_abs();
        if order > 63 || x.abs() > D::from(16) {
            continue;
        }
        let mut j: D = row.next().ok_or("J")?.parse()?;
        let i: D = row.next().ok_or("I")?.parse()?;
        if n < 0 && !order.is_multiple_of(2) {
            j = -j;
        }
        let step = Rational::from_integer(2).checked_div(&x.to_rational()?)?;
        let mut scale = Rational::ONE;
        for k in 1..=order {
            scale *= &step;
            scale *= Rational::from_integer(i128::from(k));
        }
        let square = exact.mul(&x, &x);
        let arg = exact.div(&square, &D::from(4));
        for (t, v) in [(-&arg, j), (arg, i)] {
            let target = v.to_rational()? * &scale;
            let y = target.to_decimal(&mut Context::new(90)?);
            let input = RealSet::from(Bounds::singleton(t)?);
            let b = order as i32 + 1;
            for p in [7, 34] {
                assert!(defined(input.hyp0f1_at(b, p)?)?.contains(y.clone()));
                count += 1;
            }
            if y.adjusted() < -100 {
                let tight = defined(input.hyp0f1_at(b, 160)?)?;
                if y < D::ZERO {
                    assert!(tight.as_bounds().1 < &D::ZERO);
                } else {
                    assert!(tight.as_bounds().0 > &D::ZERO);
                }
                roots += 1;
            }
        }
    }
    assert_eq!((count, roots), (56, 2));
    Ok(())
}

#[test]
fn poles_and_limits() -> Result {
    assert_eq!(RealSet::Empty.hyp0f1_at(1, 1)?, SetImage::Empty);
    let x = RealSet::from(Bounds::singleton(D::from(64))?);
    for b in [i32::MIN, -1, 0] {
        assert_eq!(x.hyp0f1_at(b, 8), Err(RealError::Domain));
    }
    for p in [0, 257, usize::MAX] {
        assert_eq!(x.hyp0f1_at(1, p), Err(RealError::Limit));
    }
    let high = defined(x.hyp0f1_at(i32::MAX, 16)?)?;
    assert!(high.as_bounds().0 > &D::ONE);
    assert!(high.as_bounds().1 < &D::new(10001, 4));
    assert!(defined(x.hyp0f1_at(1, 256)?)?.as_bounds().0 > &D::ONE);
    let mut exact = Context::UNLIMITED;
    let excess = exact.add(&D::ONE, &D::new(1, 90));
    for sign in [-1, 1] {
        let edge = RealSet::from(Ball::new(D::from(63 * sign), D::ONE)?);
        assert!(matches!(edge.hyp0f1_at(1, 1)?, SetImage::Defined(_)));
        let beyond = RealSet::from(Ball::new(D::from(63 * sign), excess.clone())?);
        assert_eq!(beyond.hyp0f1_at(1, 1), Err(RealError::Limit));
        let outside = RealSet::from(Bounds::singleton(D::from(65 * sign))?);
        assert_eq!(outside.hyp0f1_at(1, 8), Err(RealError::Limit));
    }
    Ok(())
}
