//! Positive-axis polygamma bounds and exact support decisions.

use numkit::{
    Ball, Context, Decimal as D,
    discrete::factorial,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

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

fn defined(x: &RealSet, n: u32, p: usize) -> Result<Bounds> {
    match x.polygamma_at(n, p)? {
        SetImage::Defined(y) => Ok(y),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

#[test]
fn arb_hurwitz_zeta_windows_for_all_positive_orders() -> Result {
    let mut count = 0;
    for row in include_str!("polygamma_ranges.txt").lines() {
        let mut fields = row.split_whitespace();
        let n = fields.next().ok_or("missing order")?.parse()?;
        let [a, b, low, high]: [D; 4] = fields
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "expected four decimal values")?;
        let p = if matches!(n, 1 | 32) { 128 } else { 34 };
        let expected = Bounds::new(low, high)?.round_with(&mut Context::new(p)?)?;
        for x in pair(a, b)? {
            assert_eq!(defined(&x, n, p)?, expected, "order {n}");
            count += 1;
        }
    }
    assert_eq!(count, 64);
    Ok(())
}

#[test]
fn independent_points_and_factorial_recurrence() -> Result {
    let mut count = 0;
    for row in include_str!("../polygamma.txt").lines() {
        let mut fields = row.split_whitespace();
        let n = fields.next().ok_or("missing order")?.parse()?;
        let x = fields.next().ok_or("missing argument")?.parse()?;
        let y = fields.next().ok_or("missing reference")?.parse()?;
        assert!(defined(&ball(x, D::ZERO)?, n, 36)?.contains(y));
        count += 1;
    }
    assert_eq!(count, 19);
    let mut cx = Context::new(46)?;
    for n in [1, 2, 15, 32] {
        let a = defined(&ball(D::ONE, D::ZERO)?, n, 48)?;
        let b = defined(&ball(D::from(2), D::ZERO)?, n, 48)?;
        let f = D::from(factorial(n)?);
        let delta = a.sub_with(&b, &mut cx)?;
        assert!(delta.contains(if n % 2 == 0 { -f } else { f }));
    }
    Ok(())
}

#[test]
fn positive_axis_contact_and_clipping() -> Result {
    for (a, b) in [
        (-D::ONE, D::ZERO),
        (-D::ZERO, D::ZERO),
        (D::new(-5, 1), D::new(-5, 1)),
    ] {
        for x in pair(a, b)? {
            assert_eq!(x.trigamma_at(1)?, SetImage::Undefined);
            assert_eq!(x.polygamma_at(32, 16)?, SetImage::Undefined);
            assert_eq!(x.polygamma_at(0, 6)?, x.digamma_at(6)?);
        }
    }
    for a in [-D::ZERO, -D::ONE, D::new(-1, 400)] {
        for x in pair(a, D::ONE)? {
            assert_eq!(
                x.trigamma_at(5)?,
                SetImage::Partial(PartialRange::AtLeast(D::new(16449, 4)))
            );
            assert_eq!(
                x.polygamma_at(2, 5)?,
                SetImage::Partial(PartialRange::AtMost(D::new(-24041, 4)))
            );
        }
    }
    let invalid = "-1e1000000000000000001".parse()?;
    let x = RealSet::from(Bounds::new(invalid, D::ONE)?);
    assert_eq!(
        x.trigamma_at(1)?,
        SetImage::Partial(PartialRange::AtLeast(D::ONE))
    );
    Ok(())
}

#[test]
fn tiny_displacements_and_one_sided_corrections() -> Result {
    let mut cx = Context::new(12)?;
    let tiny = D::new(1, 5000);
    let leading = D::new(1, -10000);
    for x in pair(tiny.clone(), D::ONE)? {
        let y = defined(&x, 1, 12)?;
        assert_eq!(y.as_bounds().1, &cx.next_plus(&leading));
    }
    for x in pair(-D::ONE, tiny)? {
        assert_eq!(
            x.trigamma_at(12)?,
            SetImage::Partial(PartialRange::AtLeast(leading.clone()))
        );
        let upper = D::new(-2, -15000);
        assert_eq!(
            x.polygamma_at(2, 12)?,
            SetImage::Partial(PartialRange::AtMost(upper))
        );
    }
    let x = ball(D::new(1, -5000), D::ZERO)?;
    let edge = D::new(-1, 10000);
    let lower = cx.next_minus(&edge);
    assert_eq!(defined(&x, 2, 12)?, Bounds::new(lower, edge)?);
    Ok(())
}

#[test]
fn directed_underflow_and_explicit_limits() -> Result {
    let mut cx = Context::new(16)?;
    let huge = ball("1e999999999999999999".parse()?, D::ZERO)?;
    let positive = Bounds::new(D::ZERO, cx.next_plus(&D::ZERO))?;
    let negative = Bounds::new(cx.next_minus(&D::ZERO), -D::ZERO)?;
    assert_eq!(defined(&huge, 31, 16)?, positive);
    assert_eq!(defined(&huge, 32, 16)?, negative);
    let tiny: D = "1e-999999999999999999".parse()?;
    let point = ball(tiny.clone(), D::ZERO)?;
    let partial = ball(D::ZERO, tiny)?;
    for x in [point, partial] {
        assert_eq!(x.trigamma_at(16), Err(RealError::Limit));
        assert_eq!(x.polygamma_at(32, 16), Err(RealError::Limit));
    }
    let lost = "1e-1000000000000000400".parse()?;
    let x = ball("2e-1000000000000000400".parse()?, lost)?;
    assert_eq!(x.trigamma_at(16), Err(RealError::Limit));
    assert_eq!(RealSet::Empty.polygamma_at(1, 5)?, SetImage::Empty);
    for (n, p) in [
        (33, 1),
        (u32::MAX, 1),
        (1, 0),
        (32, usize::MAX),
        (0, usize::MAX),
    ] {
        assert_eq!(RealSet::Empty.polygamma_at(n, p), Err(RealError::Limit));
    }
    Ok(())
}
