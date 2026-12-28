//! Beta probabilities at exact half steps over measured arguments.

use numkit::{Ball, Context, Decimal as D, MAX_EXPONENT};
use numkit_real::{Bounds, RealError, RealSet, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

fn defined(y: SetImage) -> Result<Bounds> {
    match y {
        SetImage::Defined(t) => Ok(t),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

#[test]
fn arb_both_tails_at_the_switch_and_at_extreme_exponents() -> Result {
    let mut count = 0;
    for row in include_str!("beta_distribution.txt").lines() {
        let [i, j, x, side, l, h]: [&str; 6] = row
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "missing reference field")?;
        let a = D::new(5 * i.parse::<i128>()?, 1);
        let b = D::new(5 * j.parse::<i128>()?, 1);
        let p = if x.ends_with("e-100") { 256 } else { 30 };
        let arg = point(x.parse()?)?;
        let cdf = defined(arg.beta_cdf_at(&a, &b, p)?)?;
        let sf = defined(arg.beta_sf_at(&a, &b, p)?)?;
        let y = Bounds::new(l.parse()?, h.parse()?)?;
        let other = Bounds::singleton(D::ONE)?.sub_with(&y, &mut Context::new(p + 40)?)?;
        let (direct, complement) = match side {
            "cdf" => (cdf, sf),
            "sf" => (sf, cdf),
            _ => return Err("invalid reference side".into()),
        };
        let mut cx = Context::new(p)?;
        for (actual, reference) in [(direct, y), (complement, other)] {
            let expected = reference.round_with(&mut cx)?;
            let (lo, hi) = expected.as_bounds();
            let outer = Bounds::new(cx.next_minus(lo), cx.next_plus(hi))?;
            assert!(actual.encloses(expected), "{i} {j} {x} {actual}");
            assert!(outer.encloses(actual.clone()), "{i} {j} {x} {actual}");
            count += 1;
        }
    }
    assert_eq!(count, 62);
    Ok(())
}

#[test]
fn support_and_symmetry_are_exact() -> Result {
    let half = D::new(5, 1);
    let unit = Bounds::new(D::ZERO, D::ONE)?;
    let huge = D::from_parts(false, 1u8.into(), MAX_EXPONENT + 1)?;
    for a in [half.clone(), D::from(2), D::new(325, 1)] {
        for (x, y) in [
            (point(-&huge)?, Bounds::singleton(D::ZERO)?),
            (point(huge.clone())?, Bounds::singleton(D::ONE)?),
            (point(half.clone())?, Bounds::singleton(half.clone())?),
            (
                RealSet::from(Ball::new(-D::ONE, D::ONE)?),
                Bounds::singleton(D::ZERO)?,
            ),
            (
                RealSet::from(Ball::new(D::from(2), D::ONE)?),
                Bounds::singleton(D::ONE)?,
            ),
            (
                RealSet::from(Bounds::new(-&huge, huge.clone())?),
                unit.clone(),
            ),
            (
                RealSet::from(Ball::new(D::ZERO, huge.clone())?),
                unit.clone(),
            ),
            (
                RealSet::from(Bounds::new(-D::ONE, half.clone())?),
                Bounds::new(D::ZERO, half.clone())?,
            ),
        ] {
            let sf = Bounds::singleton(D::ONE)?.sub_with(&y, &mut Context::new(8)?)?;
            assert_eq!(defined(x.beta_cdf_at(&a, &a, 8)?)?, y);
            assert_eq!(defined(x.beta_sf_at(&a, &a, 8)?)?, sf);
        }
    }
    Ok(())
}

#[test]
fn exact_squares_and_integer_compatibility() -> Result {
    let z = D::new(125, 3);
    let x = point(z.clone())?;
    let y = point(D::new(875, 3))?;
    let tolerance = D::new(2, 15).to_rational()?;
    for i in (1..=127).step_by(2) {
        let a = D::new(5 * i128::from(i), 1);
        let square = z.to_rational()?.checked_powi(i)?;
        for image in [
            x.beta_cdf_at(&a, &D::ONE, 16)?,
            y.beta_sf_at(&D::ONE, &a, 16)?,
        ] {
            let (l, h) = defined(image)?.into_bounds();
            let lo = l.to_rational()?;
            let hi = h.to_rational()?;
            assert!(&lo * &lo <= square && square <= &hi * &hi, "i={i}");
            assert!(&hi - &lo <= &hi * &tolerance);
        }
    }
    let x = RealSet::from(Ball::new(D::new(4, 1), D::new(23, 2))?);
    for (i, j) in [(1, 64), (2, 3), (32, 33), (64, 1)] {
        let (a, b) = (D::from(i), D::from(j));
        for p in [1, 34, 4096] {
            assert_eq!(x.beta_cdf_at(&a, &b, p)?, x.regularized_beta_at(i, j, p)?);
            assert_eq!(
                x.beta_sf_at(&a, &b, p)?,
                x.regularized_beta_complement_at(i, j, p)?
            );
        }
    }
    Ok(())
}

#[test]
fn tiny_ball_coordinates_survive_projection_and_reflection() -> Result {
    let half = D::new(5, 1);
    let mut cx = Context::new(240)?;
    let near_one = cx.sub(&D::ONE, &D::new(5, 190));
    let x = RealSet::from(Ball::new(D::new(5, 190), D::new(4, 190))?);
    let y = RealSet::from(Ball::new(near_one, D::new(4, 190))?);
    let expected = Bounds::new(D::new(1, 95), D::new(3, 95))?;
    for image in [
        x.beta_cdf_at(&half, &D::ONE, 18)?,
        y.beta_sf_at(&D::ONE, &half, 18)?,
    ] {
        let range = defined(image)?;
        assert!(range.encloses(expected.clone()));
        assert!(Bounds::new(D::new(99, 97), D::new(301, 97))?.encloses(range));
    }
    let tiny = |v: u8, k| D::from_parts(false, v.into(), -MAX_EXPONENT - k);
    let b = RealSet::from(Ball::new(tiny(2, 96)?, tiny(1, 96)?)?);
    assert!(!defined(b.beta_cdf_at(&half, &D::ONE, 12)?)?.contains_zero());
    let lost = RealSet::from(Ball::new(tiny(2, 8300)?, tiny(1, 8300)?)?);
    assert_eq!(
        lost.beta_cdf_at(&half, &D::ONE, 12),
        Err(RealError::Unresolved)
    );
    let at_one = RealSet::from(Ball::new(D::ONE, tiny(1, 401)?)?);
    let range = defined(at_one.beta_sf_at(&D::ONE, &half, 12)?)?;
    let root = D::from_parts(false, 1u8.into(), (-MAX_EXPONENT - 401) / 2)?;
    assert!(
        range.contains(root.clone()) && range.contains_zero(),
        "{root} {range}"
    );
    let under = defined(point(tiny(1, 96)?)?.beta_cdf_at(&D::new(15, 1), &D::ONE, 12)?)?;
    assert_eq!(
        under,
        Bounds::new(D::ZERO, Context::new(12)?.next_plus(&D::ZERO))?
    );
    Ok(())
}

#[test]
fn shapes_are_exact_and_checked_before_input() -> Result {
    let empty = RealSet::Empty;
    let a = D::new(500, 3);
    assert_eq!(
        empty.beta_cdf_at(&a, &D::new(645, 1), 256)?,
        SetImage::Empty
    );
    assert_eq!(
        empty.beta_sf_at(&D::from(64), &D::ONE, 4096)?,
        SetImage::Empty
    );
    for b in [D::NAN, D::INFINITY, -D::ZERO, -D::ONE] {
        assert_eq!(empty.beta_cdf_at(&a, &b, 16), Err(RealError::Domain));
        assert_eq!(empty.beta_sf_at(&b, &a, 16), Err(RealError::Domain));
    }
    let near = Context::new(110)?.sub(&a, &D::new(1, 100));
    for (b, p) in [
        (near, 1),
        (D::from(65), 16),
        (D::ONE, 0),
        (D::ONE, 257),
        (D::ONE, usize::MAX),
    ] {
        assert_eq!(empty.beta_cdf_at(&a, &b, p), Err(RealError::Limit));
        assert_eq!(empty.beta_sf_at(&b, &a, p), Err(RealError::Limit));
    }
    Ok(())
}
