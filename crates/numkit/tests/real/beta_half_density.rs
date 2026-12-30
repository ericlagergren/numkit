//! Measured beta density at fixed half steps.

use numkit::{
    Ball, Context, Decimal as D, MAX_EXPONENT, Rational,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(x) => Ok(x),
        other => Err(format!("expected a fully defined image, got {other:?}").into()),
    }
}

#[test]
fn arb_densities_and_recovered_half_powers() -> Result {
    let mut count = 0;
    for row in include_str!("beta_half_density.txt").lines() {
        let [i, j, x, l, h]: [&str; 5] = row
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "missing density field")?;
        let a = D::new(5 * i.parse::<i128>()?, 1);
        let b = D::new(5 * j.parse::<i128>()?, 1);
        let p = if i == j && i == "65" && x == "0.5" {
            256
        } else {
            34
        };
        let mut cx = Context::new(p)?;
        let expected = Bounds::new(l.parse()?, h.parse()?)?.round_with(&mut cx)?;
        let actual = defined(point(x.parse()?)?.beta_density_at(&a, &b, p)?)?;
        let (lo, hi) = expected.as_bounds();
        let outer = Bounds::new(cx.next_minus(lo), cx.next_plus(hi))?;
        assert!(actual.encloses(expected), "{i} {j} {x} {actual}");
        assert!(outer.encloses(actual.clone()), "{i} {j} {x} {actual}");
        count += 1;
    }
    assert_eq!(count, 44);
    Ok(())
}

#[test]
fn peaks_against_exact_squared_values_and_reflection() -> Result {
    let unit = RealSet::from(Bounds::new(D::ZERO, D::ONE)?);
    // B(a,2) = 1/(a(a+1)). At the maximum x=(a−1)/a the
    // density is (a+1)x^(a−1). Squaring removes the square root.
    for i in (3..=125).step_by(2) {
        let a = D::new(5 * i128::from(i), 1);
        let b = D::from(2);
        let mode = Rational::new(i128::from(i - 2), u128::try_from(i)?)?;
        let factor = Rational::new(i128::from(i + 2).pow(2), 4)?;
        let peak = factor * mode.checked_powi(i - 2)?;
        for (x, y) in [(&a, &b), (&b, &a)] {
            let (l, h) = defined(unit.beta_density_at(x, y, 20)?)?.into_bounds();
            assert!(l.is_zero());
            let lower = Context::new(19)?.next_minus(&h).to_rational()?;
            let upper = h.to_rational()?;
            assert!(&lower * &lower <= peak && peak <= &upper * &upper, "i={i}");
        }
    }
    Ok(())
}

#[test]
fn both_poles_and_the_interior_minimum() -> Result {
    let half = D::new(5, 1);
    // The arcsine density has minimum 2/π at 1/2, and equals
    // 4/(π√3) at 1/4 and 3/4.
    let minimum: D = "0.6366197723675813".parse()?;
    let expected = Bounds::new(minimum.clone(), "0.7351051938957228".parse()?)?;
    let x = RealSet::from(Ball::new(half.clone(), D::new(25, 2))?);
    assert_eq!(defined(x.beta_density_at(&half, &half, 16)?)?, expected);
    for x in [
        RealSet::from(Bounds::new(D::ZERO, D::ONE)?),
        RealSet::from(Bounds::new(D::ZERO, D::new(75, 2))?),
        RealSet::from(Bounds::new(D::new(25, 2), D::ONE)?),
    ] {
        assert_eq!(
            x.beta_density_at(&half, &half, 16)?,
            SetImage::Partial(PartialRange::AtLeast(minimum.clone()))
        );
    }
    let left = RealSet::from(Bounds::new(D::ZERO, D::new(25, 2))?);
    assert_eq!(
        left.beta_density_at(&half, &D::ONE, 16)?,
        SetImage::Partial(PartialRange::AtLeast(D::ONE))
    );
    Ok(())
}

#[test]
fn finite_jumps_singular_contacts_and_crossings() -> Result {
    let half = D::new(5, 1);
    let zero = Bounds::singleton(D::ZERO)?;
    let left = RealSet::from(Ball::new(-D::ONE, D::ONE)?);
    let right = RealSet::from(Ball::new(D::from(2), D::ONE)?);
    for b in [half.clone(), D::new(635, 1)] {
        let jump = Bounds::new(D::ZERO, b.clone())?;
        assert_eq!(defined(left.beta_density_at(&D::ONE, &b, 4)?)?, jump);
        assert_eq!(defined(right.beta_density_at(&b, &D::ONE, 4)?)?, jump);
        let endpoint = Bounds::singleton(b.clone())?;
        assert_eq!(
            defined(point(-D::ZERO)?.beta_density_at(&D::ONE, &b, 4)?)?,
            endpoint
        );
        assert_eq!(
            defined(point(D::ONE)?.beta_density_at(&b, &D::ONE, 4)?)?,
            endpoint
        );
    }
    for x in [point(-D::ZERO)?, point(D::ONE)?] {
        assert_eq!(x.beta_density_at(&half, &half, 8)?, SetImage::Undefined);
    }
    for x in [left, right] {
        assert_eq!(
            x.beta_density_at(&half, &half, 8)?,
            SetImage::Partial(PartialRange::Bounded(zero.clone()))
        );
    }
    for x in [D::ZERO, D::ONE] {
        let cross = RealSet::from(Ball::new(x, D::new(1, 40))?);
        assert_eq!(
            cross.beta_density_at(&half, &half, 8)?,
            SetImage::Partial(PartialRange::AtLeast(D::ZERO))
        );
    }
    for x in [point(-D::ONE)?, point(D::from(2))?] {
        assert_eq!(defined(x.beta_density_at(&half, &half, 1)?)?, zero);
    }
    Ok(())
}

#[test]
fn raw_coordinates_avoid_false_poles() -> Result {
    let half = D::new(5, 1);
    let c = D::new(5, 190);
    let r = D::new(4, 190);
    let near_one = Context::new(210)?.sub(&D::ONE, &c);
    let x = RealSet::from(Ball::new(c, r.clone())?);
    let y = RealSet::from(Ball::new(near_one, r)?);
    let expected = Bounds::new("1.666666666666666e94".parse()?, "5e94".parse()?)?;
    for image in [
        x.beta_density_at(&half, &D::ONE, 16)?,
        y.beta_density_at(&D::ONE, &half, 16)?,
    ] {
        assert_eq!(defined(image)?, expected);
    }
    let tiny = |v: u8, k| D::from_parts(false, v.into(), -MAX_EXPONENT - k);
    let at = RealSet::from(Ball::new(tiny(2, 96)?, tiny(1, 96)?)?);
    assert!(!defined(at.beta_density_at(&half, &D::ONE, 12)?)?.contains_zero());
    let lost = RealSet::from(Ball::new(tiny(2, 8300)?, tiny(1, 8300)?)?);
    assert_eq!(
        lost.beta_density_at(&half, &D::ONE, 12),
        Err(RealError::Unresolved)
    );
    Ok(())
}

#[test]
fn integer_delegation_and_half_step_limits() -> Result {
    let ball = RealSet::from(Ball::new(D::new(7, 1), D::new(4, 1))?);
    for (i, j) in [(1, 1), (1, 64), (2, 3), (32, 33)] {
        assert_eq!(
            ball.beta_density_at(&D::from(i), &D::from(j), 4096)?,
            ball.beta_pdf_at(i, j, 4096)?
        );
    }
    let half = D::new(5, 1);
    let x = RealSet::Empty;
    assert_eq!(
        x.beta_density_at(&half, &D::new(645, 1), 256)?,
        SetImage::Empty
    );
    for b in [D::NAN, D::INFINITY, D::ZERO, -D::ONE] {
        assert_eq!(x.beta_density_at(&half, &b, 1), Err(RealError::Domain));
    }
    for (b, p) in [
        (D::from(65), 1),
        (D::new(4999, 4), 12),
        (D::ONE, 0),
        (D::ONE, 257),
    ] {
        assert_eq!(x.beta_density_at(&b, &half, p), Err(RealError::Limit));
    }
    Ok(())
}
