//! Measured F probabilities against exact rational beta integrals.

use numkit::{Ball, Context, Decimal as D, MAX_EXPONENT, Rational};
use numkit_real::{Bounds, DecimalSet as RealSet, RealError, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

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

fn compare(a: u32, b: u32, x: &D, p: usize) -> Result {
    let u = x.to_rational()? * Rational::from_integer(i128::from(a));
    let v = Rational::from_integer(i128::from(b));
    let d = &u + &v;
    let cdf = integral(a, b, &u.checked_div(&d)?);
    let sf = integral(b, a, &v.checked_div(&d)?);
    assert_eq!(&cdf + &sf, Rational::ONE);
    let input = point(x.clone())?;
    let images = [
        (input.f_cdf_at(2 * a, 2 * b, p)?, cdf),
        (input.f_sf_at(2 * a, 2 * b, p)?, sf),
    ];
    let tolerance = D::new(2, p as i32 - 1).to_rational()?;
    for (image, exact) in images {
        let (l, h) = defined(image)?.into_bounds();
        assert!(l >= D::ZERO && h <= D::ONE);
        let lo = l.to_rational()?;
        let hi = h.to_rational()?;
        assert!(lo <= exact && exact <= hi, "a={a}, b={b}, x={x}, p={p}");
        assert!(&hi - &lo <= &hi * &tolerance);
    }
    Ok(())
}

#[test]
fn exact_references_and_reciprocal_symmetry() -> Result {
    for (a, b) in [(1, 1), (2, 3), (7, 15), (1, 64), (31, 34), (64, 1)] {
        for m in [125, 500, 1000, 2000, 8000, 100_000] {
            for p in [7, 34, 68] {
                compare(a, b, &D::new(m, 3), p)?;
            }
        }
        for (x, y) in [(125, 8000), (500, 2000), (1000, 1000), (8000, 125)] {
            let direct = point(D::new(x, 3))?.f_cdf_at(2 * a, 2 * b, 34)?;
            let reversed = point(D::new(y, 3))?.f_sf_at(2 * b, 2 * a, 34)?;
            assert!(defined(direct)?.intersection(defined(reversed)?).is_some());
        }
    }
    Ok(())
}

#[test]
fn small_tails_and_exponent_limits() -> Result {
    let small = point(D::new(1, 120))?;
    let big = point(D::new(1, -120))?;
    for p in [7, 34, 68] {
        let cdf = defined(small.f_cdf_at(128, 2, p)?)?;
        let sf = defined(big.f_sf_at(2, 128, p)?)?;
        assert!(cdf.as_bounds().0 > &D::ZERO);
        assert_eq!(cdf.as_bounds().1.adjusted(), -7565);
        assert!(cdf.intersection(sf).is_some());
        assert!(defined(big.f_cdf_at(2, 128, p)?)?.contains(D::ONE));
    }

    // Multiplication by 64 would overflow here. The survival probability
    // is subnormal and still has a positive lower bound.
    let huge = point(D::from_parts(false, 9u8.into(), MAX_EXPONENT)?)?;
    let sf = defined(huge.f_sf_at(128, 2, 34)?)?;
    assert_eq!(sf.as_bounds().0.adjusted(), -MAX_EXPONENT - 1);
    assert!(defined(huge.f_cdf_at(128, 2, 34)?)?.contains(D::ONE));

    let mut work = Context::new(32)?;
    let tiny = point(work.next_plus(&D::ZERO))?;
    let cdf = defined(tiny.f_cdf_at(2, 4, 16)?)?;
    assert_eq!(cdf.as_bounds().0, &D::ZERO);
    assert!(cdf.as_bounds().1 > &D::ZERO);
    Ok(())
}

#[test]
fn nonpositive_arguments_and_mixed_measurements() -> Result {
    let huge = D::from_parts(false, 1u8.into(), MAX_EXPONENT + 1)?;
    let left = RealSet::from(Bounds::new(-&huge, D::ZERO)?);
    let tangent = RealSet::from(Ball::new(-&huge, huge.clone())?);
    let negative = RealSet::from(Ball::new(D::from(-2), D::ONE)?);
    let zero = Bounds::singleton(D::ZERO)?;
    let one = Bounds::singleton(D::ONE)?;
    for x in [left, tangent, negative, point(-D::ZERO)?] {
        assert_eq!(defined(x.f_cdf_at(2, 128, 8)?)?, zero);
        assert_eq!(defined(x.f_sf_at(128, 2, 8)?)?, one);
    }

    let half = D::new(5, 1);
    let cdf = Bounds::new(D::ZERO, half.clone())?;
    let sf = Bounds::new(half.clone(), D::ONE)?;
    let right = RealSet::from(Ball::new(half.clone(), half)?);
    let crossing = RealSet::from(Bounds::new(-huge, D::ONE)?);
    let mixed = RealSet::from(Ball::new(D::ZERO, D::ONE)?);
    for x in [right, crossing, mixed] {
        assert_eq!(defined(x.f_cdf_at(2, 2, 16)?)?, cdf);
        assert_eq!(defined(x.f_sf_at(2, 2, 16)?)?, sf);
    }
    Ok(())
}

#[test]
fn empty_and_limits() -> Result {
    let x = RealSet::Empty;
    assert_eq!(x.f_cdf_at(128, 2, 4096)?, SetImage::Empty);
    assert_eq!(x.f_sf_at(2, 128, 1)?, SetImage::Empty);
    for (a, b) in [(0, 2), (3, 0)] {
        assert_eq!(x.f_cdf_at(a, b, 7), Err(RealError::Domain));
    }
    let large = u32::MAX - 1;
    let invalid = [
        (1, 2, 0),
        (2, 3, 257),
        (4, 128, 8),
        (large, large, 8),
        (2, 2, 0),
        (2, 2, 4097),
    ];
    for (a, b, p) in invalid {
        assert_eq!(x.f_sf_at(a, b, p), Err(RealError::Limit));
    }
    Ok(())
}
