//! Exact corner checks for direct reciprocal, division and roots.
#![cfg(all(feature = "apd", feature = "apr"))]

use numkit::{Ball, Context, ConversionError, Decimal, MAX_EXPONENT, Rational, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;
type B = Ball<Decimal>;

fn ball(a: &str, r: &str) -> Result<B, Box<dyn std::error::Error>> {
    Ok(B::new(a.parse()?, r.parse()?)?)
}

fn exact(x: &Decimal) -> Result<Rational, ConversionError> {
    let (n, d) = x.to_ratio()?;
    Rational::from_ratio(n, d)
}

fn ends(x: &B) -> Result<[Rational; 2], ConversionError> {
    let (c, r) = (exact(x.center())?, exact(x.radius())?);
    Ok([&c - &r, &c + &r])
}

fn quotient_corners(x: &B, y: &B, z: &B) -> Test {
    let [lo, hi] = ends(z)?;
    for a in ends(x)? {
        for b in ends(y)? {
            let q = a.checked_div(&b)?;
            assert!(lo <= q && q <= hi, "{x} / {y} misses {q} in {z}");
        }
    }
    Ok(())
}

fn root_corners(x: &B, z: &B) -> Test {
    let [a, b] = ends(x)?;
    let [lo, hi] = ends(z)?;
    let zero = Rational::from_integer(0);
    assert!(
        lo <= zero || &lo * &lo <= a,
        "lower bound of sqrt({x}) in {z}"
    );
    assert!(
        hi >= zero && &hi * &hi >= b,
        "upper bound of sqrt({x}) in {z}"
    );
    Ok(())
}

#[test]
fn all_corners() -> Test {
    let one = ball("1", "0")?;
    for p in [1, 3, 16, 45] {
        let mut cx = Context::new(p)?;
        for (b, s) in [
            ("3", "0"),
            ("-3", "0.002"),
            ("7.85", "0.25"),
            ("-10", "9.9999"),
            ("1.25", "1"),
        ] {
            let y = ball(b, s)?;
            quotient_corners(&one, &y, &y.recip_direct(&mut cx)?)?;
            for (a, r) in [
                ("0", "0"),
                ("0", "13"),
                ("2", "2"),
                ("-2", "2"),
                ("-4.1", "0.00125"),
                ("7.13", "0.75"),
                ("1e47", "1e-19"),
            ] {
                let x = ball(a, r)?;
                quotient_corners(&x, &y, &x.div_direct(&y, &mut cx)?)?;
            }
        }
        for (a, r) in [
            ("0", "0"),
            ("2", "0"),
            ("2", "2"),
            ("1", "0.9999"),
            ("14", "0.00081"),
            ("1e-19", "1e-34"),
            ("1e47", "1e-19"),
        ] {
            let x = ball(a, r)?;
            root_corners(&x, &x.sqrt_direct(&mut cx)?)?;
        }
    }
    Ok(())
}

#[test]
fn exact_sparse_singletons() -> Test {
    let huge = ball("1e1000000000000", "0")?;
    let mut cx = Context::UNLIMITED;
    assert_eq!(huge.recip_direct(&mut cx)?, ball("1e-1000000000000", "0")?);
    assert_eq!(huge.div_direct(&huge, &mut cx)?, ball("1", "0")?);
    assert_eq!(cx.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn exact_points_midpoints_and_flags() -> Test {
    let mut cx = Context::new(4)?;
    assert_eq!(ball("9", "0")?.sqrt_direct(&mut cx)?, ball("3", "0")?);
    assert_eq!(
        ball("-8", "0")?.recip_direct(&mut cx)?,
        ball("-0.125", "0")?
    );
    assert!(!cx.status().contains(Status::INEXACT));
    let mut exact = Context::UNLIMITED;
    assert_eq!(ball("4", "0")?.sqrt_direct(&mut exact)?, ball("2", "0")?);
    assert_eq!(ball("2", "0")?.recip_direct(&mut exact)?, ball("0.5", "0")?);
    assert!(ball("3", "0")?.recip_direct(&mut exact).is_err());
    assert!(ball("2", "0")?.sqrt_direct(&mut exact).is_err());

    let mut cx = Context::new(2)?.with_rounding(Rounding::Up);
    cx.traps = Status::INEXACT;
    cx.raise(Status::OVERFLOW);
    let one = ball("1", "0")?;
    assert_eq!(
        ball("1.25", "0")?.div_direct(&one, &mut cx)?,
        ball("1.2", "0.05")?
    );
    assert_eq!(
        ball("-1.35", "0")?.div_direct(&one, &mut cx)?,
        ball("-1.4", "0.05")?
    );
    assert_eq!(
        ball("1.5625", "0")?.sqrt_direct(&mut cx)?,
        ball("1.2", "0.05")?
    );
    assert_eq!(cx.rounding, Rounding::Up);
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert!(cx.status().contains(Status::OVERFLOW | Status::ROUNDED));
    Ok(())
}

#[test]
fn tight_at_singularities() -> Test {
    let mut cx = Context::new(8)?;
    let one = ball("1", "0")?;
    for b in ["1.0000001", "-1.0000001"] {
        let y = ball(b, "1")?;
        let q = y.recip_direct(&mut cx)?;
        quotient_corners(&one, &y, &q)?;
        assert!(q.radius() <= &Decimal::from(5_000_000), "{q}");
        assert_eq!(q.center().is_sign_negative(), y.center().is_sign_negative());
    }
    assert_eq!(ball("2", "2")?.sqrt_direct(&mut cx)?, ball("1", "1")?);
    let x = ball("1.00000001", "1")?;
    let root = x.sqrt_direct(&mut cx)?;
    root_corners(&x, &root)?;
    assert!(root.radius() < &Decimal::new(7071, 4));
    Ok(())
}

#[test]
fn narrow_spread_survives_wide_centers() -> Test {
    let mut cx = Context::new(8)?;
    let x = ball("1e60", "1e-40")?;
    let one = ball("1", "0")?;
    let div = x.div_direct(&one, &mut cx)?;
    assert_eq!(div, x);
    assert!(div.radius() < x.div_with(&one, &mut cx)?.radius());
    let root = x.sqrt_direct(&mut cx)?;
    root_corners(&x, &root)?;
    assert!(root.radius() < x.sqrt_with(&mut cx)?.radius());
    let recip = x.recip_direct(&mut cx)?;
    quotient_corners(&one, &x, &recip)?;
    assert!(recip.radius() < one.div_with(&x, &mut cx)?.radius());
    Ok(())
}

#[test]
fn underflow_and_overflow() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let one = ball("1", "0")?;
    let tiny = ball("1e-12", "0")?;
    for z in [
        tiny.div_direct(&one, &mut cx)?,
        tiny.sqrt_direct(&mut cx)?,
        ball("1e12", "0")?.recip_direct(&mut cx)?,
    ] {
        assert_eq!(z, ball("0", "0.0001")?);
    }
    assert!(
        cx.clear_status()
            .contains(Status::UNDERFLOW | Status::INEXACT)
    );
    assert_eq!(tiny.div_direct(&tiny, &mut cx)?, one);
    assert_eq!(
        ball("0", "1e5")?.div_direct(&one, &mut cx),
        Err(ConversionError::Range)
    );
    assert!(cx.clear_status().contains(Status::OVERFLOW));
    assert_eq!(tiny.recip_direct(&mut cx), Err(ConversionError::Range));
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn distinguish_domains_from_precision_loss() -> Test {
    let mut cx = Context::new(3)?;
    for x in [ball("1", "1")?, ball("-2", "3")?, ball("0", "0")?] {
        assert_eq!(
            x.recip_direct(&mut cx),
            Err(ConversionError::DivisionByZero)
        );
        assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
    }
    assert_eq!(
        ball("1", "1.01")?.sqrt_direct(&mut cx),
        Err(ConversionError::Invalid)
    );
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);

    // The distance to the pole lies below etiny even with four guard digits.
    let exponent = -MAX_EXPONENT - 20;
    let d = |n: u128| Decimal::from_parts(false, n.into(), exponent);
    let y = B::new(d(10u128.pow(20))?, d(10u128.pow(20) - 1)?)?;
    let x = B::new(d(1)?, Decimal::ZERO)?;
    assert_eq!(x.div_direct(&y, &mut cx), Err(ConversionError::Range));
    assert!(cx.status().contains(Status::UNDERFLOW));
    assert!(!cx.status().contains(Status::DIVISION_BY_ZERO));
    let retry = x.div_direct(&y, &mut Context::new(32)?)?;
    assert!(retry.contains(&Decimal::ONE));
    Ok(())
}

#[test]
fn zero_boundary_survives_recentering_at_a_tie() -> Test {
    let mut cx = Context::new(2)?;
    let x = ball("0", "1.1")?;
    // The upper square is 1.21. Using 0.60 for both center and radius
    // would lose the endpoint, so the half bound must round up to 0.61.
    let square = x.square_direct(&mut cx)?;
    assert_eq!(square, ball("0.61", "0.61")?);
    let root = square.sqrt_direct(&mut cx)?;
    assert_eq!(root.center(), root.radius());
    assert!(root.contains(&Decimal::new(11, 1)));

    // Half the upper root is exactly 0.625 before rounding.
    let tie = ball("0.78125", "0.78125")?;
    let root = tie.sqrt_direct(&mut cx)?;
    assert_eq!(root, ball("0.63", "0.63")?);
    root_corners(&tie, &root)
}
