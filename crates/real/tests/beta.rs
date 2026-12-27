//! Integer-shape beta enclosures against exact rational antiderivatives.

use numkit::{Ball, Context, ConversionError, Decimal as D, Rational};
use numkit_real::{Bounds, PartialRange, RealError, RealSet, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(x) => Ok(x),
        other => Err(format!("expected defined image, got {other:?}").into()),
    }
}

fn choose(n: u32, k: u32) -> i128 {
    let mut result = 1;
    for i in 1..=k {
        result = result * i128::from(n - k + i) / i128::from(i);
    }
    result
}

// Expand (1-t)^(b-1), integrate from 0 to x and normalize by B(a,b).
// The absolute coefficient numerator is at most 64 × 3^64.
fn integral(a: u32, b: u32, x: &Rational) -> Rational {
    let scale = i128::from(a) * choose(a + b - 1, a);
    let mut sum = Rational::ZERO;
    for j in (0..b).rev() {
        let m = scale * choose(b - 1, j);
        let d = i128::from(a + j);
        assert_eq!(m % d, 0);
        let coefficient = if j.is_multiple_of(2) { m / d } else { -m / d };
        sum *= x;
        sum += Rational::from_integer(coefficient);
    }
    for _ in 0..a {
        sum *= x;
    }
    sum
}

fn compare(a: u32, b: u32, t: &D, p: usize) -> Result {
    let x = t.to_rational()?;
    let y = &Rational::ONE - &x;
    let lower = integral(a, b, &x);
    let upper = integral(b, a, &y);
    assert_eq!(&lower + &upper, Rational::ONE);
    let input = RealSet::from(Bounds::singleton(t.clone())?);
    let images = [
        (input.regularized_beta_at(a, b, p)?, lower),
        (input.regularized_beta_complement_at(a, b, p)?, upper),
    ];
    let tolerance = D::new(2, p as i32 - 1).to_rational()?;
    for (image, exact) in images {
        let (l, h) = defined(image)?.into_bounds();
        assert!(l >= D::ZERO && h <= D::ONE);
        let lo = l.to_rational()?;
        let hi = h.to_rational()?;
        assert!(lo <= exact && exact <= hi, "a={a}, b={b}, x={t}, p={p}");
        assert!(&hi - &lo <= &hi * &tolerance);
    }
    Ok(())
}

#[test]
fn exact_polynomial_integrals() -> Result {
    let mut count = 0;
    for n in 1..=64 {
        for a in 1..=n {
            compare(a, n + 1 - a, &D::new(5, 1), 16)?;
            count += 1;
        }
    }
    assert_eq!(count, 2080);
    for (a, b) in [(1, 1), (2, 3), (7, 12), (1, 64), (32, 33), (64, 1)] {
        for m in [0, 1, 125, 875, 999, 1000] {
            for p in [1, 7, 34] {
                compare(a, b, &D::new(m, 3), p)?;
            }
        }
    }
    Ok(())
}

#[test]
fn tiny_direct_tails_over_intervals_and_balls() -> Result {
    let tiny = D::new(1, 120);
    let center = Context::new(130)?.sub(&D::ONE, &D::new(2, 120));
    let ball = RealSet::from(Ball::new(center, tiny.clone())?);
    let interval = RealSet::from(Bounds::new(tiny, D::new(3, 120))?);
    let expected = Bounds::new(D::new(1, 7680), D::new(3i128.pow(64), 7680))?;
    for p in [7, 34, 68] {
        let low = defined(interval.regularized_beta_at(64, 1, p)?)?;
        let high = defined(ball.regularized_beta_complement_at(1, 64, p)?)?;
        assert_eq!(low, high);
        assert!(low.encloses(expected.clone()));
        assert!(*low.as_bounds().0 > D::ZERO);
        if p >= 34 {
            assert_eq!(low, expected);
        }
    }
    Ok(())
}

#[test]
fn original_domain_and_monotonicity() -> Result {
    let half = D::new(5, 1);
    let lower = D::new(6875, 4);
    let upper = D::new(3125, 4);
    let range = Bounds::new(-D::ONE, half.clone())?;
    let left = RealSet::from(range);
    let right = RealSet::from(Ball::new(D::ONE, half.clone())?);
    let partial = |x| SetImage::Partial(PartialRange::Bounded(x));
    let low = left.regularized_beta_at(2, 3, 8)?;
    let high = left.regularized_beta_complement_at(2, 3, 8)?;
    assert_eq!(low, partial(Bounds::new(D::ZERO, lower.clone())?));
    assert_eq!(high, partial(Bounds::new(upper.clone(), D::ONE)?));
    let low = right.regularized_beta_at(2, 3, 8)?;
    let high = right.regularized_beta_complement_at(2, 3, 8)?;
    assert_eq!(low, partial(Bounds::new(lower, D::ONE)?));
    assert_eq!(high, partial(Bounds::new(D::ZERO, upper)?));

    let unit = Bounds::new(D::ZERO, D::ONE)?;
    let exact = RealSet::from(Ball::new(half.clone(), half.clone())?);
    let full = exact.regularized_beta_at(1, 1, 8)?;
    assert_eq!(full, SetImage::Defined(unit.clone()));
    let wider = RealSet::from(Ball::new(half, D::ONE)?);
    assert_eq!(wider.regularized_beta_at(1, 1, 8)?, partial(unit));
    let touch = RealSet::from(Bounds::new(-D::ONE, D::ZERO)?);
    let at_zero = partial(Bounds::singleton(D::ZERO)?);
    assert_eq!(touch.regularized_beta_at(1, 1, 8)?, at_zero);
    Ok(())
}

#[test]
fn domain_checks_precede_outward_rounding() -> Result {
    let mut exact = Context::UNLIMITED;
    let radius = D::new(1, 80);
    let c = exact.add(&D::ONE, &D::new(2, 80));
    let outside = RealSet::from(Ball::new(c, radius.clone())?);
    let rounded = defined(outside.bounds_at(23)?)?;
    assert!(rounded.contains(D::ONE));
    let image = outside.regularized_beta_at(1, 1, 7)?;
    assert_eq!(image, SetImage::Undefined);
    let c = exact.add(&D::ONE, &radius);
    let tangent = RealSet::from(Ball::new(c, radius)?);
    let lower = tangent.regularized_beta_at(2, 3, 7)?;
    let upper = tangent.regularized_beta_complement_at(2, 3, 7)?;
    let only_one = PartialRange::Bounded(Bounds::singleton(D::ONE)?);
    let only_zero = PartialRange::Bounded(Bounds::singleton(D::ZERO)?);
    assert_eq!(lower, SetImage::Partial(only_one));
    assert_eq!(upper, SetImage::Partial(only_zero));
    Ok(())
}

#[test]
fn empty_shapes_and_precision_limits() -> Result {
    let x = RealSet::Empty;
    assert_eq!(x.regularized_beta_at(1, 64, 4096)?, SetImage::Empty);
    for (a, b) in [(0, 2), (3, 0)] {
        assert_eq!(x.regularized_beta_at(a, b, 8), Err(RealError::Domain));
    }
    for (a, b, p) in [(1, 1, 0), (1, 1, 4097), (2, 64, 8), (u32::MAX, 1, 8)] {
        let image = x.regularized_beta_complement_at(a, b, p);
        assert_eq!(image, Err(RealError::Limit));
    }
    let wide = RealSet::from(Ball::new(D::new(5, 1), D::new(1, 11_000_000))?);
    let error = RealError::Arithmetic(ConversionError::Range);
    assert_eq!(wide.regularized_beta_at(1, 1, 8), Err(error));
    Ok(())
}
