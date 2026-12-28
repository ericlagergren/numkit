//! Independent Bessel references, signed images, extrema and work limits.

use numkit::{Ball, Context, Decimal as D};
use numkit_real::{Bounds, DecimalSet as RealSet, RealError, SetImage};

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

#[test]
fn signed_mpmath_vectors_including_tiny_scaled_input() -> Result {
    let mut count = 0;
    let mut roots = 0;
    for line in include_str!("../../numkit/tests/bessel.txt").lines() {
        let mut row = line.split_whitespace();
        let n: i32 = row.next().ok_or("order")?.parse()?;
        let x: D = row.next().ok_or("argument")?.parse()?;
        if x.abs() > D::from(16) {
            continue;
        }
        let j: D = row.next().ok_or("J")?.parse()?;
        let i: D = row.next().ok_or("I")?.parse()?;
        let input = point(x)?;
        for p in [7, 34, 68] {
            assert!(defined(input.bessel_j_at(n, p)?)?.contains(j.clone()));
            assert!(defined(input.bessel_i_at(n, p)?)?.contains(i.clone()));
            count += 2;
        }
        if n == 0 && j.adjusted() < -100 {
            let tight = defined(input.bessel_j_at(n, 160)?)?;
            if j < D::ZERO {
                assert!(tight.as_bounds().1 < &D::ZERO);
            } else {
                assert!(tight.as_bounds().0 > &D::ZERO);
            }
            roots += 1;
        }
        if n == 256 {
            for value in [input.bessel_j_at(n, 68)?, input.bessel_i_at(n, 68)?] {
                let (lo, hi) = defined(value)?.into_bounds();
                assert!(lo > D::ZERO);
                assert_eq!(lo.adjusted(), -1_280_584);
                assert_eq!(hi.adjusted(), lo.adjusted());
            }
        }
    }
    assert_eq!((count, roots), (90, 2));
    Ok(())
}

#[test]
fn parity_and_zero() -> Result {
    let x = point(D::from(4))?;
    let y = point(D::from(-4))?;
    for n in [0, 1, 2, 3, 16, 255, 256] {
        let j = defined(x.bessel_j_at(n, 34)?)?;
        let i = defined(x.bessel_i_at(n, 34)?)?;
        assert_eq!(defined(y.bessel_j_at(-n, 34)?)?, j);
        assert_eq!(defined(x.bessel_i_at(-n, 34)?)?, i);
        let j = if n % 2 == 1 { j.try_neg()? } else { j };
        let i = if n % 2 == 1 { i.try_neg()? } else { i };
        assert_eq!(defined(x.bessel_j_at(-n, 34)?)?, j);
        assert_eq!(defined(y.bessel_j_at(n, 34)?)?, j);
        assert_eq!(defined(y.bessel_i_at(-n, 34)?)?, i);
        let expected = Bounds::singleton(if n == 0 { D::ONE } else { D::ZERO })?;
        for zero in [D::ZERO, -D::ZERO] {
            let input = point(zero)?;
            assert_eq!(defined(input.bessel_j_at(-n, 8)?)?, expected);
            assert_eq!(defined(input.bessel_i_at(-n, 8)?)?, expected);
        }
    }
    Ok(())
}

#[test]
fn mixed_signs_and_interior_extrema() -> Result {
    let interval = RealSet::from(Bounds::new(D::from(-3), D::ONE)?);
    let ball = RealSet::from(Ball::new(-D::ONE, D::from(2))?);
    for x in [interval, ball] {
        let j = defined(x.bessel_j_at(0, 34)?)?;
        assert!(j.as_bounds().0 < &D::new(-26, 2));
        assert_eq!(j.as_bounds().1, &D::ONE);
        let (lo, hi) = defined(x.bessel_i_at(-1, 34)?)?.into_bounds();
        assert!(lo > D::new(-396, 2) && lo < D::new(-395, 2));
        assert!(hi > D::new(565, 3) && hi < D::new(566, 3));
        let even = defined(x.bessel_i_at(2, 34)?)?;
        assert_eq!(even.as_bounds().0, &D::ZERO);
        assert!(even.as_bounds().1 > &D::from(2));
    }
    let small = RealSet::from(Bounds::new(-D::ONE, D::new(25, 2))?);
    let signed = defined(small.bessel_j_at(1, 34)?)?;
    assert!(signed.as_bounds().0 < &D::new(-44, 2));
    assert!(signed.as_bounds().1 <= &D::new(125, 3));
    assert_eq!(defined(small.bessel_j_at(-1, 34)?)?, signed.try_neg()?);
    // J₁(2) > 0.57 by the first four terms of its alternating series.
    // Both endpoint values on [1, 3] are below 0.45.
    let peak = RealSet::from(Bounds::new(D::ONE, D::from(3))?);
    let image = defined(peak.bessel_j_at(1, 34)?)?;
    assert!(image.as_bounds().1 > &D::new(57, 2));
    assert!(Bounds::new(-D::ONE, D::ONE)?.encloses(image));
    let crossing = RealSet::from(Bounds::new(D::from(3), D::from(4))?);
    assert!(defined(crossing.bessel_j_at(-1, 34)?)?.contains_zero());
    Ok(())
}

#[test]
fn exact_boundaries_and_limits() -> Result {
    assert_eq!(RealSet::Empty.bessel_j_at(1, 8)?, SetImage::Empty);
    assert_eq!(RealSet::Empty.bessel_i_at(-1, 8)?, SetImage::Empty);
    let x = point(D::ZERO)?;
    for n in [i32::MIN, -257, 257, i32::MAX] {
        assert_eq!(x.bessel_j_at(n, 8), Err(RealError::Limit));
        assert_eq!(x.bessel_i_at(n, 8), Err(RealError::Limit));
    }
    for p in [0, 257, usize::MAX] {
        assert_eq!(x.bessel_j_at(1, p), Err(RealError::Limit));
        assert_eq!(x.bessel_i_at(1, p), Err(RealError::Limit));
    }
    let mut exact = Context::UNLIMITED;
    let excess = exact.add(&D::ONE, &D::new(1, 90));
    for sign in [-1, 1] {
        let edge = RealSet::from(Ball::new(D::from(15 * sign), D::ONE)?);
        assert!(matches!(edge.bessel_j_at(256, 1)?, SetImage::Defined(_)));
        assert!(matches!(edge.bessel_i_at(0, 256)?, SetImage::Defined(_)));
        let beyond = RealSet::from(Ball::new(D::from(15 * sign), excess.clone())?);
        assert_eq!(beyond.bessel_j_at(0, 1), Err(RealError::Limit));
        assert_eq!(beyond.bessel_i_at(1, 1), Err(RealError::Limit));
    }
    Ok(())
}
