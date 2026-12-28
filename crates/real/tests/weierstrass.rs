//! Scaled work limits and whole-box bounds for the real Weierstrass function.

use numkit::{Ball, Context, Decimal as D};
use numkit_real::{Bounds, PartialRange, RealError, RealSet, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

fn ball(c: D, r: D) -> Result<RealSet> {
    Ok(Ball::new(c, r)?.into())
}

fn pair(a: D, b: D) -> Result<[RealSet; 2]> {
    let mut exact = Context::UNLIMITED;
    let sum = exact.add(&a, &b);
    let span = exact.sub(&b, &a);
    let c = exact.div(&sum, &D::from(2));
    let r = exact.div(&span, &D::from(2));
    Ok([Bounds::new(a, b)?.into(), ball(c, r)?])
}

fn fields<const N: usize>(row: &str) -> Result<[D; N]> {
    Ok(row
        .split_whitespace()
        .map(str::parse)
        .collect::<core::result::Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| "wrong row length")?)
}

fn defined(x: &RealSet, a: &RealSet, b: &RealSet, p: usize) -> Result<Bounds> {
    match x.weierstrass_p_at(a, b, p)? {
        SetImage::Defined(y) => Ok(y),
        other => Err(format!("expected a defined range, got {other:?}").into()),
    }
}

#[test]
fn independent_acb_periods_and_zero_discriminants() -> Result {
    let mut count = 0;
    for row in include_str!("../../numkit/tests/weierstrass_p.txt").lines() {
        let [x, a, b, lo, hi] = fields(row)?;
        let p = if a == D::from(3) { 96 } else { 34 };
        let expected = Bounds::new(lo, hi)?.round_with(&mut Context::new(p)?)?;
        let (a, b) = (point(a)?, point(b)?);
        for t in [point(-&x)?, ball(x, D::ZERO)?] {
            assert_eq!(defined(&t, &a, &b, p)?, expected, "{row}");
            count += 1;
        }
    }
    assert_eq!(count, 34);
    Ok(())
}

#[test]
fn independent_measured_invariants_and_arguments() -> Result {
    let mut count = 0;
    for row in include_str!("weierstrass_ranges.txt").lines() {
        let [a, b, c, d, e, f, low, high] = fields(row)?;
        let mut out = Context::new(34)?;
        let expected = if high.is_infinite() {
            let lo = Bounds::singleton(low)?
                .round_with(&mut out)?
                .into_bounds()
                .0;
            SetImage::Partial(PartialRange::AtLeast(lo))
        } else {
            SetImage::Defined(Bounds::new(low, high)?.round_with(&mut out)?)
        };
        let [x, xb] = pair(a, b)?;
        let [g, gb] = pair(c, d)?;
        let [h, hb] = pair(e, f)?;
        for (t, u, v) in [(&x, &g, &h), (&xb, &gb, &hb), (&x, &gb, &h)] {
            assert_eq!(t.weierstrass_p_at(u, v, 34)?, expected, "{row}");
            count += 1;
        }
    }
    assert_eq!(count, 24);
    Ok(())
}

#[test]
fn check_the_entire_scaled_box_before_evaluating_corners() -> Result {
    let z = point(D::ZERO)?;
    let four = D::from(4);
    let allowed = RealSet::from(Bounds::new(D::ZERO, four.clone())?);
    let mut exact = Context::UNLIMITED;
    let over = ball(D::from(2), exact.add(&D::from(2), &D::new(1, 300)))?;
    for x in pair(D::new(5, 1), D::ONE)? {
        // Both monotone endpoint probes fit. The unevaluated corner
        // with x = 1 and positive maximum invariant violates the cap.
        assert_eq!(x.weierstrass_p_at(&over, &z, 8), Err(RealError::Limit));
        assert_eq!(x.weierstrass_p_at(&z, &over, 8), Err(RealError::Limit));
        let _ = defined(&x, &allowed, &allowed, 8)?;
    }
    let x = point(D::from(8))?;
    let a = point("0.0009765625".parse()?)?;
    let b = point("-0.0000152587890625".parse()?)?;
    let y = defined(&x, &a, &b, 24)?;
    let normalized = defined(&point(D::ONE)?, &point(four.clone())?, &point(-four)?, 34)?;
    let expected = normalized.div_with(&Bounds::singleton(D::from(64))?, &mut Context::new(24)?)?;
    assert_eq!(y, expected);
    Ok(())
}

#[test]
fn exact_pole_contacts_and_degenerate_invariants() -> Result {
    let z = point(D::ZERO)?;
    for x in [point(-D::ZERO)?, ball(D::ZERO, D::ZERO)?] {
        assert_eq!(x.weierstrass_p_at(&z, &z, 8)?, SetImage::Undefined);
    }
    for (a, b) in [(-D::ONE, D::from(2)), (D::from(-2), D::ZERO)] {
        for x in pair(a, b)? {
            let ray = PartialRange::AtLeast(D::new(25, 2));
            assert_eq!(x.weierstrass_p_at(&z, &z, 8)?, SetImage::Partial(ray));
        }
    }
    let x = RealSet::from(Bounds::new(D::from(-2), -D::ONE)?);
    let expected = Bounds::new(D::new(25, 2), D::ONE)?;
    assert_eq!(defined(&x, &z, &z, 2)?, expected);
    let lost = ball(
        "2e-1000000000000000400".parse()?,
        "1e-1000000000000000400".parse()?,
    )?;
    assert_eq!(
        lost.weierstrass_p_at(&z, &z, 16),
        Err(RealError::Unresolved)
    );
    Ok(())
}

#[test]
fn tiny_correction_signs_and_limits() -> Result {
    let mut grid = Context::new(20)?;
    let leading = D::new(1, -6000);
    let x = point(D::new(1, 3000))?;
    let a = RealSet::from(Bounds::new(-D::ONE, D::ONE)?);
    let zero = point(D::ZERO)?;
    let expected = Bounds::new(grid.next_minus(&leading), grid.next_plus(&leading))?;
    assert_eq!(defined(&x, &a, &zero, 20)?, expected);
    let g2 = point(D::new(5, 6000))?;
    let g3 = point(D::from(-7))?;
    let positive_tail = Bounds::new(leading.clone(), grid.next_plus(&leading))?;
    assert_eq!(defined(&x, &g2, &g3, 20)?, positive_tail);
    let long = |n| format!("1.{}1", "0".repeat(n)).parse::<D>();
    let fits = point(long(1022)?)?;
    let excessive = point(long(1023)?)?;
    let _ = defined(&fits, &a, &zero, 5)?;
    assert_eq!(
        excessive.weierstrass_p_at(&a, &zero, 5),
        Err(RealError::Limit)
    );
    assert_eq!(
        zero.weierstrass_p_at(&a, &RealSet::Empty, 1)?,
        SetImage::Empty
    );
    for p in [0, 97, usize::MAX] {
        assert_eq!(x.weierstrass_p_at(&zero, &zero, p), Err(RealError::Limit));
    }
    Ok(())
}
