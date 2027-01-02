//! Jacobi functions across independent argument and parameter ranges.

use numkit::{
    Ball, Context, Decimal as D,
    real::{Bounds, RealError, RealSet, SetImage},
};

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

fn defined(y: SetImage) -> Result<Bounds> {
    match y {
        SetImage::Defined(y) => Ok(y),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

fn triple(u: &RealSet, m: &RealSet, p: usize) -> Result<[Bounds; 3]> {
    Ok([
        defined(u.jacobi_sn_at(m, p)?)?,
        defined(u.jacobi_cn_at(m, p)?)?,
        defined(u.jacobi_dn_at(m, p)?)?,
    ])
}

fn fields<const N: usize>(line: &str) -> Result<[D; N]> {
    Ok(line
        .split_whitespace()
        .map(str::parse)
        .collect::<core::result::Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| "wrong number of columns")?)
}

#[test]
fn acb_theta_points_including_both_sides_of_zeros() -> Result {
    let mut count = 0;
    for row in include_str!("../jacobi_elliptic.txt").lines() {
        let [u, m, a, b, c, d, e, f] = fields(row)?;
        let points = triple(&point(u)?, &point(m)?, 34)?;
        for (y, (lo, hi)) in points.into_iter().zip([(a, b), (c, d), (e, f)]) {
            let expected = Bounds::new(lo, hi)?.round_with(&mut Context::new(34)?)?;
            assert_eq!(y, expected, "{row}");
            count += 1;
        }
    }
    assert_eq!(count, 72);
    Ok(())
}

#[test]
fn interior_and_boundary_samples() -> Result {
    let mut count = 0;
    for row in include_str!("jacobi_ranges.txt").lines() {
        let [a, b, c, d, e, f, g, h, j, k] = fields(row)?;
        let p = if a == b && c == d { 96 } else { 24 };
        let [u, ub] = pair(a, b)?;
        let [m, mb] = pair(c, d)?;
        for (x, y) in [(&u, &m), (&ub, &mb)] {
            let values = triple(x, y, p)?;
            for (z, (low, high)) in values.into_iter().zip([(&e, &f), (&g, &h), (&j, &k)]) {
                assert!(
                    z.contains(low.clone()) && z.contains(high.clone()),
                    "{row} {z}"
                );
                count += 1;
            }
        }
    }
    assert_eq!(count, 90);
    Ok(())
}

#[test]
fn turns_in_the_parameter_include_the_fifth_quarter() -> Result {
    let eight = D::from(8);
    let m = RealSet::from(Bounds::new(D::ZERO, D::new(125, 3))?);
    // 5K(0) < 8 < 5K(1/8), but neither endpoint gives ±1.
    let pos = defined(point(eight.clone())?.jacobi_sn_at(&m, 12)?)?;
    let neg = defined(point(-&eight)?.jacobi_sn_at(&m, 12)?)?;
    assert_eq!(pos.as_bounds().1, &D::ONE);
    assert!(pos.as_bounds().0 > &D::new(9, 1));
    assert_eq!(neg, pos.try_neg()?);
    // K tends to infinity at one. The interval sweeps the first
    // four quarter periods even though u is a single point.
    let full = Bounds::new(-D::ONE, D::ONE)?;
    for m in pair(D::new(5, 1), D::ONE)? {
        let u = point(eight.clone())?;
        let [sn, cn, dn] = triple(&u, &m, 14)?;
        assert_eq!(sn, full);
        assert_eq!(cn, full);
        let sech = defined(u.jacobi_dn_at(&point(D::ONE)?, 14)?)?;
        assert_eq!(dn.as_bounds().0, sech.as_bounds().0);
        assert_eq!(dn.as_bounds().1, &D::ONE);
        assert!(!dn.contains_zero());
    }
    Ok(())
}

#[test]
fn fixed_parameter_turns_and_aperiodic_limit() -> Result {
    let u = RealSet::from(Bounds::new(D::from(-8), D::from(8))?);
    let [sn, cn, dn] = triple(&u, &point(D::new(75, 2))?, 8)?;
    let full = Bounds::new(-D::ONE, D::ONE)?;
    assert_eq!(sn, full);
    assert_eq!(cn, full);
    assert_eq!(dn, Bounds::new(D::new(5, 1), D::ONE)?);
    let u = RealSet::from(Bounds::new(D::new(184, 2), D::new(187, 2))?);
    let m = point(D::new(5, 1))?;
    let dn = defined(u.jacobi_dn_at(&m, 8)?)?;
    assert_eq!(dn.as_bounds().0, &D::new(70710678, 8));
    let u = RealSet::from(Bounds::new(D::new(799, 2), D::from(8))?);
    let [sn, cn, dn] = triple(&u, &point(D::ONE)?, 30)?;
    assert!(sn.as_bounds().1 < &D::ONE);
    assert!(cn.as_bounds().0 > &D::ZERO);
    assert_eq!(cn, dn);
    Ok(())
}

#[test]
fn turns_after_many_periods() -> Result {
    let m = point(D::new(5, 1))?;
    // The first and last intervals contain (4j+1)K, for j=2 and j=10^30/4.
    for (a, b) in [
        ("16.68", "16.69"),
        (
            "1854074677301371918433850347197.1",
            "1854074677301371918433850347197.12",
        ),
    ] {
        let a: D = a.parse()?;
        let b: D = b.parse()?;
        let u = RealSet::from(Bounds::new(a.clone(), b.clone())?);
        let reflected = RealSet::from(Bounds::new(-b, -a)?);
        let sn = defined(u.jacobi_sn_at(&m, 16)?)?;
        assert_eq!(sn.as_bounds().1, &D::ONE);
        assert!(sn.as_bounds().0 > &D::new(99, 2));
        assert_eq!(defined(reflected.jacobi_sn_at(&m, 16)?)?, sn.try_neg()?);
    }
    // The other three residue classes give cn = −1, sn = −1 and cn = 1.
    let around = |n| ball(D::new(n, 2), D::new(1, 2));
    assert_eq!(
        defined(around(1854)?.jacobi_cn_at(&m, 16)?)?.as_bounds().0,
        &-D::ONE
    );
    assert_eq!(
        defined(around(2039)?.jacobi_sn_at(&m, 16)?)?.as_bounds().0,
        &-D::ONE
    );
    assert_eq!(
        defined(around(2225)?.jacobi_cn_at(&m, 16)?)?.as_bounds().1,
        &D::ONE
    );
    Ok(())
}

#[test]
fn many_cycles_and_unbounded_quarter_period() -> Result {
    let t = D::new(1, -30);
    let u = RealSet::from(Bounds::new(-&t, t)?);
    let full = Bounds::new(-D::ONE, D::ONE)?;
    let [sn, cn, dn] = triple(&u, &point(D::new(75, 2))?, 12)?;
    assert_eq!(sn, full);
    assert_eq!(cn, full);
    assert_eq!(dn, Bounds::new(D::new(5, 1), D::ONE)?);
    // sech(t) is out of range. The square-root estimate is still valid.
    let m = RealSet::from(Bounds::new(D::new(5, 1), D::ONE)?);
    assert_eq!(
        defined(u.jacobi_dn_at(&m, 12)?)?,
        Bounds::new(D::ZERO, D::ONE)?
    );
    let u = RealSet::from(Bounds::new(D::from(9), D::from(10))?);
    let [sn, cn, dn] = triple(&u, &point(D::ONE)?, 16)?;
    assert!(sn.as_bounds().0 > &D::new(99, 2));
    assert!(cn.as_bounds().0 > &D::ZERO);
    assert_eq!(cn, dn);
    Ok(())
}

#[test]
fn signed_zero_empty_and_work_limits() -> Result {
    let m = point(D::new(5, 1))?;
    for z in [-D::ZERO, D::ZERO] {
        let [sn, cn, dn] = triple(&ball(z.clone(), D::ZERO)?, &m, 4)?;
        let (a, b) = sn.as_bounds();
        assert!(a.total_cmp(&z).is_eq() && b.total_cmp(&z).is_eq());
        assert_eq!(cn, Bounds::singleton(D::ONE)?);
        assert_eq!(dn, cn);
    }
    let large = ball(D::new(1, -400), D::new(1, 3000))?;
    let high = ball(D::ONE, D::new(1, 3000))?;
    let low = point(D::new(-1, 3000))?;
    // The phase is unresolved this far out, leaving the full range.
    assert_eq!(
        large.jacobi_sn_at(&m, 8)?,
        SetImage::Defined(Bounds::new(-D::ONE, D::ONE)?)
    );
    assert_eq!(m.jacobi_cn_at(&high, 8), Err(RealError::Limit));
    assert_eq!(m.jacobi_dn_at(&low, 8), Err(RealError::Limit));
    assert_eq!(large.jacobi_sn_at(&RealSet::Empty, 1)?, SetImage::Empty);
    assert_eq!(RealSet::Empty.jacobi_cn_at(&high, 1)?, SetImage::Empty);
    for p in [0, 97, usize::MAX] {
        assert_eq!(m.jacobi_dn_at(&m, p), Err(RealError::Limit));
    }
    Ok(())
}
