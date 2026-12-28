//! Euler beta on independent measurements of the shapes.

use numkit::{Ball, Context, Decimal as D};
use numkit_real::{Bounds, PartialRange, RealError, RealSet, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn ball(c: D, r: D) -> Result<RealSet> {
    Ok(Ball::new(c, r)?.into())
}

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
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
fn acb_bounds_and_symmetry() -> Result {
    let mut count = 0;
    for row in include_str!("complete_beta_ranges.txt").lines() {
        let [a, b, c, d, l, h, u, v]: [D; 8] = row
            .split_whitespace()
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "expected eight values")?;
        let p = if a == D::from(1000000) { 80 } else { 34 };
        let beta = Bounds::new(l, h)?.round_with(&mut Context::new(p)?)?;
        let log = Bounds::new(u, v)?.round_with(&mut Context::new(p)?)?;
        let [x, xb] = pair(a, b)?;
        let [y, yb] = pair(c, d)?;
        for (s, t) in [(&x, &y), (&yb, &xb), (&xb, &y)] {
            assert_eq!(defined(s.beta_at(t, p)?)?, beta, "{row}");
            assert_eq!(defined(s.ln_beta_at(t, p)?)?, log, "{row}");
            count += 2;
        }
    }
    assert_eq!(count, 60);
    Ok(())
}

#[test]
fn beta_recurrence_with_severely_unequal_arguments() -> Result {
    let mut exact = Context::UNLIMITED;
    let mut work = Context::new(50)?;
    for (a, b) in [
        (D::new(125, 3), D::new(125, 1)),
        (D::new(1, 5000), D::from(1000000)),
        (D::new(10000001, 7), D::new(5, 1)),
    ] {
        let plus_one = exact.add(&a, &D::ONE);
        let sum = exact.add(&a, &b);
        let x = point(a.clone())?;
        let y = point(b)?;
        let left = defined(x.beta_at(&y, 48)?)?.mul_with(&Bounds::singleton(a)?, &mut work)?;
        let right = defined(point(plus_one)?.beta_at(&y, 48)?)?
            .mul_with(&Bounds::singleton(sum)?, &mut work)?;
        assert!(left.intersection(right).is_some());
    }
    Ok(())
}

#[test]
fn reciprocal_integer_and_near_unit_cases() -> Result {
    let one = point(D::ONE)?;
    let two = point(D::from(2))?;
    let four = point(D::from(4))?;
    let exact = |x| Ok::<_, numkit::ConversionError>(SetImage::Defined(Bounds::singleton(x)?));
    assert_eq!(one.beta_at(&four, 2)?, exact(D::new(25, 2))?);
    assert_eq!(four.beta_at(&two, 1)?, exact(D::new(5, 2))?);
    assert_eq!(one.ln_beta_at(&one, 1)?, exact(D::ZERO)?);
    let mut cx = Context::UNLIMITED;
    let mut grid = Context::new(18)?;
    let tiny = D::new(1, 5000);
    for d in [-&tiny, tiny] {
        let x = point(cx.add(&D::ONE, &d))?;
        let log = defined(x.ln_beta_at(&one, 18)?)?;
        let edge = -&d;
        assert_eq!(log, Bounds::new(edge.clone(), grid.next_plus(&edge))?);
        let beta = defined(one.beta_at(&x, 18)?)?;
        let expected = if d.is_sign_negative() {
            Bounds::new(D::ONE, grid.next_plus(&D::ONE))?
        } else {
            Bounds::new(grid.next_minus(&D::ONE), D::ONE)?
        };
        assert_eq!(beta, expected);
    }
    Ok(())
}

#[test]
fn exact_support_and_zero_contacts_on_either_axis() -> Result {
    let ray = |d| SetImage::Partial(PartialRange::AtLeast(d));
    for x in pair(-D::ZERO, D::from(2))? {
        for y in pair(-D::ONE, D::from(4))? {
            let a = point(D::from(2))?;
            let b = point(D::from(4))?;
            for (s, t) in [(&x, &y), (&a, &y), (&x, &b), (&y, &x)] {
                assert_eq!(s.beta_at(t, 5)?, ray(D::new(5, 2)));
                assert_eq!(s.ln_beta_at(t, 5)?, ray(D::new(-29958, 4)));
            }
        }
    }
    let excessive = point(D::from(1000001))?;
    for x in pair(-D::ONE, D::ZERO)? {
        assert_eq!(x.beta_at(&excessive, 1)?, SetImage::Undefined);
        assert_eq!(excessive.ln_beta_at(&x, 1)?, SetImage::Undefined);
        assert_eq!(x.beta_at(&RealSet::Empty, 1)?, SetImage::Empty);
    }
    Ok(())
}

#[test]
fn limits_and_projection_loss() -> Result {
    let one = point(D::ONE)?;
    let edge = D::from(1000000);
    let large = ball(edge, D::new(1, 5000))?;
    assert_eq!(one.beta_at(&large, 24), Err(RealError::Limit));
    let tiny = "1e-1000000000000000400".parse()?;
    let lost = ball("2e-1000000000000000400".parse()?, tiny)?;
    assert_eq!(lost.ln_beta_at(&one, 18), Err(RealError::Limit));
    let small = point("1e-1000000000000000400".parse()?)?;
    assert_eq!(small.beta_at(&one, 18), Err(RealError::Limit));
    let log = defined(small.ln_beta_at(&one, 8)?)?;
    assert!(log.contains("2.302585093e18".parse()?));
    for p in [0, 81, usize::MAX] {
        assert_eq!(one.beta_at(&one, p), Err(RealError::Limit));
        assert_eq!(one.ln_beta_at(&one, p), Err(RealError::Limit));
    }
    Ok(())
}
