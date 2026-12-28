//! Increasing Dirichlet beta on the nonnegative axis and exact continuations.

use numkit::{Ball, Context, Decimal as D};
use numkit_real::{Bounds, DecimalSet as RealSet, RealError, SetImage};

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

fn defined(x: &RealSet, p: usize) -> Result<Bounds> {
    match x.dirichlet_beta_at(p)? {
        SetImage::Defined(y) => Ok(y),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

#[test]
fn acb_character_windows_and_exact_continuations() -> Result {
    // Pair successive positive arguments. Nonpositive inputs are
    // singleton continuations, including Euler number 256.
    let mut points = Vec::new();
    for line in include_str!("../../numkit/tests/dirichlet_beta.txt").lines() {
        let row: [D; 3] = line
            .split_whitespace()
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "expected three values")?;
        points.push(row);
    }
    let mut rows = points.into_iter();
    let mut count = 0;
    while let Some([a, low, high]) = rows.next() {
        let (b, high) = if a > D::ZERO
            && let Some([b, _, upper]) = rows.next()
        {
            (b, upper)
        } else {
            (a.clone(), high)
        };
        let p = if a == D::from(2) { 96 } else { 34 };
        let expected = Bounds::new(low, high)?.round_with(&mut Context::new(p)?)?;
        for x in pair(a, b)? {
            assert_eq!(defined(&x, p)?, expected, "{x:?}");
            count += 1;
        }
    }
    assert_eq!(count, 32);
    Ok(())
}

#[test]
fn near_zero_and_overflowing_projected_arguments() -> Result {
    let half = D::new(5, 1);
    let mut cx = Context::new(8)?;
    let zero = Bounds::singleton(half.clone())?;
    assert_eq!(defined(&ball(-D::ZERO, D::ZERO)?, 8)?, zero);
    let small = Bounds::new(half.clone(), cx.next_plus(&half))?;
    let tiny: D = "1e-1000000000000000400".parse()?;
    assert_eq!(defined(&ball(tiny.clone(), D::ZERO)?, 8)?, small);
    assert_eq!(defined(&ball(tiny.clone(), tiny)?, 8)?, small);
    let near_one = Bounds::new(cx.next_minus(&D::ONE), D::ONE)?;
    let big: D = "9e999999999999999999".parse()?;
    let radius = "2e999999999999999999".parse()?;
    assert_eq!(defined(&ball(big.clone(), radius)?, 8)?, near_one);
    let full = Bounds::new(half, D::ONE)?;
    assert_eq!(defined(&ball(big.clone(), big)?, 8)?, full);
    Ok(())
}

#[test]
fn negative_singletons_and_unsupported_work() -> Result {
    let zero = Bounds::singleton(D::ZERO)?;
    assert_eq!(defined(&ball(D::from(-99999), D::ZERO)?, 5)?, zero);
    let euler = Bounds::new(D::from(2), D::from(3))?;
    assert_eq!(defined(&ball(D::from(-4), D::ZERO)?, 1)?, euler);
    for (a, b) in [
        (D::from(-258), D::from(-258)),
        (D::new(-5, 1), D::new(-5, 1)),
        (-D::ONE, D::ZERO),
        (D::new(-1, 200), D::ONE),
    ] {
        for x in pair(a, b)? {
            assert_eq!(x.dirichlet_beta_at(16), Err(RealError::Limit));
        }
    }
    assert_eq!(RealSet::Empty.dirichlet_beta_at(1)?, SetImage::Empty);
    for p in [0, 97, usize::MAX] {
        assert_eq!(RealSet::Empty.dirichlet_beta_at(p), Err(RealError::Limit));
    }
    Ok(())
}

#[test]
fn unresolved_directed_grid_boundary() -> Result {
    // β(s) lies less than 10^-280 below 0.75. At two digits,
    // 0.75 is a boundary for both directed rounding modes.
    let s = include_str!("../../numkit/tests/dirichlet_beta_hard.txt")
        .trim()
        .parse()?;
    let x = ball(s, D::ZERO)?;
    assert_eq!(x.dirichlet_beta_at(2), Err(RealError::Limit));
    Ok(())
}
