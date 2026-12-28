//! Positive-axis Γ and ln Γ, including the minimum and the two log zeros.

use numkit::{Ball, Context, Decimal as D};
use numkit_real::{Bounds, PartialRange, RealError, RealSet, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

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

#[test]
fn arb_windows_include_interior_and_endpoint_minima() -> Result {
    let mut count = 0;
    for row in include_str!("complete_gamma_ranges.txt").lines() {
        let [a, b, c, d, e, f]: [D; 6] = row
            .split_whitespace()
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "expected six values")?;
        let p = if a == D::new(1461632, 6) { 96 } else { 34 };
        let log = Bounds::new(c, d)?.round_with(&mut Context::new(p)?)?;
        let gamma = Bounds::new(e, f)?.round_with(&mut Context::new(p)?)?;
        for x in pair(a, b)? {
            assert_eq!(defined(x.ln_gamma_at(p)?)?, log, "{x:?}");
            assert_eq!(defined(x.gamma_at(p)?)?, gamma, "{x:?}");
            count += 2;
        }
    }
    assert_eq!(count, 40);
    Ok(())
}

#[test]
fn mpfr_points_and_factorials() -> Result {
    let mut count = 0;
    for row in include_str!("../../numkit/tests/log_gamma.txt").lines() {
        let mut fields = row.split_whitespace();
        let x: D = fields.next().ok_or("missing argument")?.parse()?;
        if x <= D::ZERO {
            continue;
        }
        let y = fields.nth(1).ok_or("missing logarithm")?.parse()?;
        let point = ball(x, D::ZERO)?;
        assert!(defined(point.ln_gamma_at(38)?)?.contains(y), "{row}");
        count += 1;
    }
    assert_eq!(count, 14);
    let mut count = 0;
    for row in include_str!("../../numkit/tests/gamma.txt").lines() {
        let (s, v) = row.split_once(' ').ok_or("missing gamma value")?;
        let x: D = s.parse()?;
        if x > D::ZERO {
            let point = ball(x, D::ZERO)?;
            assert!(defined(point.gamma_at(38)?)?.contains(v.parse()?), "{row}");
            count += 1;
        }
    }
    assert_eq!(count, 13);
    let f = Bounds::singleton(D::from(24))?;
    assert_eq!(defined(ball(D::from(5), D::ZERO)?.gamma_at(2)?)?, f);
    Ok(())
}

#[test]
fn displacements_from_both_log_zeros_survive_projection() -> Result {
    let mut exact = Context::UNLIMITED;
    let mut out = Context::new(16)?;
    for k in [1, 2] {
        let root = D::from(k);
        let point = ball(root.clone(), D::ZERO)?;
        assert_eq!(
            defined(point.ln_gamma_at(16)?)?,
            Bounds::singleton(D::ZERO)?
        );
        assert_eq!(defined(point.gamma_at(16)?)?, Bounds::singleton(D::ONE)?);
        for sign in [-1, 1] {
            let near = exact.add(&root, &D::new(sign, 5000));
            let far = exact.add(&root, &D::new(sign * 3, 5000));
            let (a, b) = if sign < 0 { (far, near) } else { (near, far) };
            let negative = (sign > 0) == (k == 1);
            let expected = if negative {
                Bounds::new(out.next_minus(&D::ONE), D::ONE)?
            } else {
                Bounds::new(D::ONE, out.next_plus(&D::ONE))?
            };
            for x in pair(a, b)? {
                let log = defined(x.ln_gamma_at(16)?)?;
                let (low, high) = log.as_bounds();
                assert!(!log.contains_zero());
                assert_eq!(low.is_sign_negative(), negative);
                assert_eq!(low.adjusted().min(high.adjusted()), -5001);
                assert_eq!(defined(x.gamma_at(16)?)?, expected);
            }
        }
    }
    Ok(())
}

#[test]
fn positive_restriction_partial_rays_and_the_minimum() -> Result {
    for (a, b) in [
        (-D::ONE, D::ZERO),
        (-D::ZERO, D::ZERO),
        (D::new(-5, 1), D::new(-5, 1)),
    ] {
        for x in pair(a, b)? {
            assert_eq!(x.ln_gamma_at(8)?, SetImage::Undefined);
            assert_eq!(x.gamma_at(8)?, SetImage::Undefined);
        }
    }
    let ray = |d| SetImage::Partial(PartialRange::AtLeast(d));
    for x in pair(-D::ONE, D::new(5, 1))? {
        assert_eq!(x.ln_gamma_at(7)?, ray(D::new(5723649, 7)));
        assert_eq!(x.gamma_at(7)?, ray(D::new(1772453, 6)));
    }
    let huge: D = "9e999999999999999999".parse()?;
    let wide = ball(huge.clone(), huge)?;
    let [a, b] = pair(D::ZERO, D::from(2))?;
    for x in [a, b, wide] {
        assert_eq!(x.ln_gamma_at(7)?, ray(D::new(-1214863, 7)));
        assert_eq!(x.gamma_at(7)?, ray(D::new(8856031, 7)));
    }
    Ok(())
}

#[test]
fn exponent_range_and_work_limits() -> Result {
    let x = ball(D::new(1, -400), D::ZERO)?;
    let log = defined(x.ln_gamma_at(8)?)?;
    assert!(log.contains("9.2003403719761827e402".parse()?));
    assert_eq!(x.gamma_at(8), Err(RealError::Limit));
    let x = ball("1e-1000000000000000400".parse()?, D::ZERO)?;
    let log = defined(x.ln_gamma_at(8)?)?;
    assert!(log.contains("2.302585093e18".parse()?));
    assert_eq!(x.gamma_at(8), Err(RealError::Limit));
    assert_eq!(RealSet::Empty.ln_gamma_at(1)?, SetImage::Empty);
    for p in [0, 97, usize::MAX] {
        assert_eq!(RealSet::Empty.ln_gamma_at(p), Err(RealError::Limit));
        assert_eq!(RealSet::Empty.gamma_at(p), Err(RealError::Limit));
    }
    Ok(())
}
