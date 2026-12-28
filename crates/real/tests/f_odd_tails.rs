//! Both Fisher F probabilities with mixed and odd integer degrees.

use numkit::{Ball, Context, Decimal as D, MAX_EXPONENT, Rational as Q};
use numkit_real::{Bounds, DecimalSet as RealSet, RealError, SetImage};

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
fn arb_tail_pairs_at_the_switch_and_exponent_limits() -> Result {
    let mut count = 0;
    for row in include_str!("f_odd_tails.txt").lines() {
        let [i, j, x, side, a, b]: [&str; 6] = row
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "missing reference field")?;
        let (i, j) = (i.parse()?, j.parse()?);
        let p = if i == 1 && j == 129 && x.ends_with("e-100") {
            256
        } else {
            30
        };
        let arg = point(x.parse()?)?;
        let cdf = defined(arg.f_cdf_at(i, j, p)?)?;
        let sf = defined(arg.f_sf_at(i, j, p)?)?;
        let y = Bounds::new(a.parse()?, b.parse()?)?;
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
            assert!(outer.encloses(actual), "{i} {j} {x}");
            count += 1;
        }
    }
    assert_eq!(count, 112);
    Ok(())
}

#[test]
fn reciprocal_tail_squares_against_rationals() -> Result {
    // For b = 1, I_z(a,b) = z^a. At x = 1/4 and degrees (i,2)
    // the squared CDF is exactly (i/(i+8))^i. The reciprocal law
    // gives the same square for survival at 4 with degrees (2,i).
    let x = point(D::new(25, 2))?;
    let y = point(D::from(4))?;
    let tolerance = D::new(2, 15).to_rational()?;
    for i in (1..=127u32).step_by(2) {
        let z = Q::new(i128::from(i), u128::from(i + 8))?;
        let expected = z.checked_powi(i32::try_from(i)?)?;
        for image in [x.f_cdf_at(i, 2, 16)?, y.f_sf_at(2, i, 16)?] {
            let (a, b) = defined(image)?.into_bounds();
            let lo = a.to_rational()?;
            let hi = b.to_rational()?;
            assert!(&lo * &lo <= expected && expected <= &hi * &hi, "i={i}");
            assert!(&hi - &lo <= &hi * &tolerance);
        }
    }
    Ok(())
}

#[test]
fn measured_order_support_and_exact_symmetry() -> Result {
    let zero = Bounds::singleton(D::ZERO)?;
    let one = Bounds::singleton(D::ONE)?;
    let half = D::new(5, 1);
    let midpoint = Bounds::singleton(half.clone())?;
    for i in [1, 3, 65] {
        assert_eq!(defined(point(D::ONE)?.f_cdf_at(i, i, 12)?)?, midpoint);
        assert_eq!(defined(point(D::ONE)?.f_sf_at(i, i, 12)?)?, midpoint);
    }
    let huge = D::from_parts(false, 1u8.into(), MAX_EXPONENT + 1)?;
    for x in [
        point(-D::ZERO)?,
        point(-D::ONE)?,
        RealSet::from(Bounds::new(-&huge, D::ZERO)?),
        RealSet::from(Ball::new(-&huge, huge.clone())?),
    ] {
        assert_eq!(defined(x.f_cdf_at(129, 1, 34)?)?, zero);
        assert_eq!(defined(x.f_sf_at(1, 129, 34)?)?, one);
    }
    let mixed = RealSet::from(Ball::new(D::ZERO, D::ONE)?);
    assert_eq!(
        defined(mixed.f_cdf_at(3, 3, 16)?)?,
        Bounds::new(D::ZERO, half.clone())?
    );
    assert_eq!(
        defined(mixed.f_sf_at(3, 3, 16)?)?,
        Bounds::new(half, D::ONE)?
    );

    let (a, b) = (D::from(128), D::from(130));
    let x = point(a.clone())?;
    let y = point(b.clone())?;
    let cdf = defined(x.f_cdf_at(1, 129, 24)?)?.hull(defined(y.f_cdf_at(1, 129, 24)?)?);
    let sf = defined(x.f_sf_at(1, 129, 24)?)?.hull(defined(y.f_sf_at(1, 129, 24)?)?);
    for r in [
        RealSet::from(Bounds::new(a, b)?),
        RealSet::from(Ball::new(D::from(129), D::ONE)?),
    ] {
        assert_eq!(defined(r.f_cdf_at(1, 129, 24)?)?, cdf);
        assert_eq!(defined(r.f_sf_at(1, 129, 24)?)?, sf);
    }
    Ok(())
}

#[test]
fn underflow_projection_and_work_limits() -> Result {
    let tiny = |v: u8, k| D::from_parts(false, v.into(), -MAX_EXPONENT - k);
    let x = point(tiny(1, 96)?)?;
    let y = defined(x.f_cdf_at(3, 2, 12)?)?;
    assert!(y.as_bounds().0.is_zero());
    assert_eq!(y.as_bounds().1, &Context::new(12)?.next_plus(&D::ZERO));
    let b = RealSet::from(Ball::new(tiny(2, 96)?, tiny(1, 96)?)?);
    let y = defined(b.f_cdf_at(1, 1, 12)?)?;
    assert!(!y.contains_zero());
    let lost = RealSet::from(Ball::new(tiny(2, 8300)?, tiny(1, 8300)?)?);
    assert_eq!(lost.f_sf_at(1, 1, 12), Err(RealError::Unresolved));
    let empty = RealSet::Empty;
    assert_eq!(empty.f_cdf_at(129, 1, 256)?, SetImage::Empty);
    assert_eq!(empty.f_sf_at(128, 2, 4096)?, SetImage::Empty);
    for (i, j, p) in [
        (1, 2, 0),
        (3, 4, 257),
        (1, 130, 12),
        (u32::MAX, 1, 12),
        (1, 1, usize::MAX),
    ] {
        assert_eq!(empty.f_cdf_at(i, j, p), Err(RealError::Limit));
        assert_eq!(empty.f_sf_at(i, j, p), Err(RealError::Limit));
    }
    Ok(())
}
