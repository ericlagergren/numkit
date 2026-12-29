//! Exact beta-weight integrals and independent Gauss function references.

use numkit::{
    Ball, Context, Decimal as D, Rational, Rounding,
    real::{Bounds, DecimalSet as RealSet, RealError, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(bounds) => Ok(bounds),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

fn choose(n: usize, k: usize) -> i128 {
    let mut c = 1;
    for j in 1..=k {
        c = c * (n - j + 1) as i128 / j as i128;
    }
    c
}

fn power(x: &Rational, n: usize) -> Rational {
    let mut value = Rational::ONE;
    for _ in 0..n {
        value *= x;
    }
    value
}

// Integrate t^j (1-xt)^(-a) from 0 to 1 by substituting u = 1-xt.
// The tests use a ≥ c so k ≤ j ≤ c-2 < a-1 and no logarithm occurs.
fn moment(j: usize, a: usize, x: &Rational, inv: &Rational) -> Result<Rational> {
    let mut sum = Rational::ZERO;
    for k in 0..=j {
        let n = a - k - 1;
        let sign = if k.is_multiple_of(2) { 1 } else { -1 };
        let weight = Rational::new(sign * choose(j, k), n as u128)?;
        sum += weight * (power(inv, n) - Rational::ONE);
    }
    Ok(sum.checked_div(&power(x, j + 1))?)
}

fn integral(a: usize, b: usize, c: usize, x: &D) -> Result<Bounds> {
    let x = x.to_rational()?;
    let inv = Rational::ONE.checked_div(&(Rational::ONE - &x))?;
    let normal = (c - 1) as i128 * choose(c - 2, b - 1);
    let degree = c - b - 1;
    let mut sum = Rational::ZERO;
    for j in 0..=degree {
        let sign = if j.is_multiple_of(2) { 1 } else { -1 };
        let weight = Rational::from_integer(sign * normal * choose(degree, j));
        sum += weight * moment(b - 1 + j, a, &x, &inv)?;
    }
    let cx = Context::new(110)?;
    Ok(Bounds::new(
        sum.to_decimal(&mut cx.with_rounding(Rounding::Floor)),
        sum.to_decimal(&mut cx.with_rounding(Rounding::Ceiling)),
    )?)
}

#[test]
fn exact_beta_integrals() -> Result {
    let mut count = 0;
    for (a, b, c) in [(3, 1, 3), (7, 3, 5), (8, 4, 7), (16, 1, 16), (16, 15, 16)] {
        for t in [-750, -501, -500, -250, -125, 125, 250, 500, 501, 750] {
            let x = D::new(t, 3);
            let target = integral(a, b, c, &x)?;
            let input = point(x)?;
            for p in [7, 34, 68] {
                let image = input.hyp2f1_at(a as i32, b as i32, c as i32, p)?;
                let got = defined(image)?;
                assert!(got.encloses(target.clone()), "{a}, {b}, {c}, {t}, {p}");
                let mut cx = Context::new(p)?;
                let tolerance = cx.mul(got.as_bounds().1, &D::new(4, p as i32 - 1));
                assert!(got.width_with(&mut cx)? <= tolerance);
                count += 1;
            }
        }
    }
    assert_eq!(count, 150);
    Ok(())
}

#[test]
fn logarithmic_references_and_measured_extrema() -> Result {
    let mut count = 0;
    for line in include_str!("../hypergeometric.txt").lines() {
        let Some(row) = line.strip_prefix("1 1 2 ") else {
            continue;
        };
        let (x, y) = row.split_once(' ').ok_or("reference")?;
        let input = point(x.parse()?)?;
        for p in [7, 34, 100] {
            assert!(defined(input.hyp2f1_at(1, 1, 2, p)?)?.contains(y.parse()?));
            count += 1;
        }
    }
    assert_eq!(count, 6);
    let edge = D::new(75, 2);
    let left = point(-&edge)?;
    let right = point(edge.clone())?;
    let lo = defined(left.hyp2f1_at(3, 5, 7, 34)?)?.into_bounds().0;
    let hi = defined(right.hyp2f1_at(3, 5, 7, 34)?)?.into_bounds().1;
    let expected = Bounds::new(lo, hi)?;
    let interval = RealSet::from(Bounds::new(-&edge, edge.clone())?);
    let ball = RealSet::from(Ball::new(D::ZERO, edge)?);
    for x in [interval, ball] {
        assert_eq!(defined(x.hyp2f1_at(3, 5, 7, 34)?)?, expected);
        assert!(expected.contains(D::ONE));
    }
    Ok(())
}

#[test]
fn identities_tiny_arguments_and_wide_products() -> Result {
    let one = Bounds::singleton(D::ONE)?;
    let x = point(D::new(5, 1))?;
    let y = point(D::new(-5, 1))?;
    assert_eq!(defined(x.hyp2f1_at(0, 2, 3, 7)?)?, one);
    assert_eq!(defined(y.hyp2f1_at(16, 0, 3, 7)?)?, one);
    assert_eq!(defined(point(-D::ZERO)?.hyp2f1_at(16, 2, 3, 7)?)?, one);
    let power = defined(x.hyp2f1_at(16, 3, 3, 7)?)?;
    assert_eq!(power, Bounds::singleton(D::from(65536))?);
    let c = i32::MAX;
    let positive = defined(x.hyp2f1_at(16, c - 1, c, 256)?)?;
    let negative = defined(y.hyp2f1_at(16, c - 1, c, 256)?)?;
    assert!(positive.as_bounds().0 > &D::from(65535));
    assert!(positive.as_bounds().1 < &D::from(65536));
    assert!(negative.as_bounds().0 > &D::new(15, 4));
    assert!(negative.as_bounds().1 < &D::new(16, 4));
    let tiny = D::new(1, 1000);
    let l = defined(point(-&tiny)?.hyp2f1_at(1, 1, 2, 34)?)?;
    let r = defined(point(tiny)?.hyp2f1_at(1, 1, 2, 34)?)?;
    let mut cx = Context::new(34)?;
    assert_eq!(l, Bounds::new(cx.next_minus(&D::ONE), D::ONE)?);
    assert_eq!(r, Bounds::new(D::ONE, cx.next_plus(&D::ONE))?);
    Ok(())
}

#[test]
fn empty_poles_and_work_limits() -> Result {
    let x = RealSet::Empty;
    assert_eq!(x.hyp2f1_at(1, 1, 2, 1)?, SetImage::Empty);
    for c in [i32::MIN, -1, 0] {
        assert_eq!(x.hyp2f1_at(1, 1, c, 7), Err(RealError::Domain));
    }
    for (a, b) in [(-1, 1), (17, 1), (1, -1), (1, 3)] {
        assert_eq!(x.hyp2f1_at(a, b, 2, 7), Err(RealError::Limit));
    }
    for p in [0, 257, usize::MAX] {
        assert_eq!(x.hyp2f1_at(1, 1, 2, p), Err(RealError::Limit));
    }
    let mut exact = Context::UNLIMITED;
    let radius = exact.add(&D::new(75, 2), &D::new(1, 90));
    let beyond = RealSet::from(Ball::new(D::ZERO, radius)?);
    assert_eq!(beyond.hyp2f1_at(1, 1, 2, 1), Err(RealError::Limit));
    Ok(())
}

#[test]
fn gauss_endpoints_at_full_precision() -> Result {
    for sign in [-1, 1] {
        let edge = D::new(75 * sign, 2);
        let input = point(edge.clone())?;
        let y = defined(input.hyp2f1_at(16, 15, 16, 256)?)?;
        // The first upper parameter cancels the lower one, giving
        // (1-x)^(-15). The implementation still sums a positive series.
        let fraction = Rational::new(4, (4 - 3 * sign) as u128)?;
        let target = power(&fraction, 15);
        let mut reference = Context::new(290)?;
        assert!(y.contains(target.to_decimal(&mut reference)));
        let mut cx = Context::new(256)?;
        let tolerance = cx.mul(y.as_bounds().1, &D::new(4, 255));
        assert!(y.width_with(&mut cx)? <= tolerance);

        let beyond = RealSet::from(Ball::new(edge, D::new(1, 320))?);
        assert_eq!(beyond.hyp2f1_at(1, 1, 2, 1), Err(RealError::Limit));
    }
    Ok(())
}
