//! Exact and independent Acb witnesses on and around the square-root cut.
#![cfg(feature = "alloc")]

use numkit::{Ball, Complex, Context, ConversionError, Decimal as D, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;
type Axis = Ball<D>;
type Boxed = Complex<Axis>;

fn point(x: D, y: D) -> Result<Boxed, ConversionError> {
    Ok(Boxed::new(Axis::new(x, D::ZERO)?, Axis::new(y, D::ZERO)?))
}

fn rect(x: [i128; 2], y: [i128; 2]) -> Result<Boxed, ConversionError> {
    // Exact endpoints are specified in hundredths.
    let axis = |[a, b]: [i128; 2]| Axis::new(D::new((a + b) * 5, 3), D::new((b - a) * 5, 3));
    Ok(Boxed::new(axis(x)?, axis(y)?))
}

fn contains(z: &Boxed, values: &[D; 6], lower: bool) {
    let [x, y, u, v, a, b] = values;
    assert!(z.re.center() >= z.re.radius());
    assert!(
        z.re.contains(u) && z.re.contains(v),
        "real part for {x} + {y}i"
    );
    for q in [a, b] {
        let expected = if lower && y.is_zero() { -q } else { q.clone() };
        assert!(z.im.contains(&expected), "imaginary part for {x} + {y}i");
    }
}

#[test]
fn acb_points_corners_edges_and_interiors() -> Test {
    let boxes = [
        rect([-400, -100], [-400, 0])?,
        rect([-400, -100], [0, 400])?,
        rect([-400, 400], [-400, 400])?,
        rect([-400, 400], [-200, -25])?,
        rect([100, 400], [-100, 100])?,
        rect([-400, -100], [-200, 100])?,
        rect([-100, 300], [25, 400])?,
    ];
    let mut samples = Vec::new();
    for row in include_str!("complex_box_sqrt.txt").lines() {
        let values = row
            .split_whitespace()
            .map(str::parse::<D>)
            .collect::<Result<Vec<_>, _>>()?;
        samples.push(<[D; 6]>::try_from(values).map_err(|_| "invalid reference")?);
    }
    assert_eq!(samples.len(), 67);
    for p in [1, 16, 60] {
        let mut cx = Context::new(p)?.with_rounding(Rounding::ZeroFiveUp);
        for row in &samples {
            let z = point(row[0].clone(), row[1].clone())?;
            contains(&z.sqrt_with(&mut cx)?, row, false);
            contains(&z.sqrt_lower_with(&mut cx)?, row, true);
        }
        for z in &boxes {
            let upper = z.sqrt_with(&mut cx)?;
            let lower = z.sqrt_lower_with(&mut cx)?;
            assert_eq!(lower, z.clone().conj().sqrt_with(&mut cx)?.conj());
            let mut count = 0;
            for row in &samples {
                if z.contains(&Complex::new(row[0].clone(), row[1].clone())) {
                    contains(&upper, row, false);
                    contains(&lower, row, true);
                    count += 1;
                }
            }
            assert!(count >= 9);
        }
        assert_eq!(cx.rounding, Rounding::ZeroFiveUp);
    }
    Ok(())
}

#[test]
fn zero_sign_and_cut_contact() -> Test {
    let mut cx = Context::new(18)?;
    for y in [D::ZERO, -D::ZERO] {
        let cut = point(D::from(-4), y.clone())?;
        assert_eq!(cut.sqrt_with(&mut cx)?, point(D::ZERO, D::from(2))?);
        assert_eq!(cut.sqrt_lower_with(&mut cx)?, point(D::ZERO, D::from(-2))?);
        let origin = point(-D::ZERO, y)?;
        assert_eq!(origin.sqrt_with(&mut cx)?, point(D::ZERO, D::ZERO)?);
        assert_eq!(origin.sqrt_lower_with(&mut cx)?, point(D::ZERO, D::ZERO)?);
    }
    let below = rect([-400, -100], [-100, 0])?;
    let above = below.clone().conj();
    for z in [below.sqrt_with(&mut cx)?, above.sqrt_lower_with(&mut cx)?] {
        assert!(z.im.contains(&D::from(-2)) && z.im.contains(&D::from(2)));
        assert!(z.contains_zero());
    }
    let single = below.sqrt_lower_with(&mut cx)?;
    assert!(!single.im.contains(&D::ZERO));
    assert!(single.im.contains(&D::from(-2)));
    assert_eq!(above.sqrt_with(&mut cx)?, single.conj());
    Ok(())
}

#[test]
fn squares_and_a_nearby_side() -> Test {
    let mut cx = Context::UNLIMITED;
    for a in 0..=6 {
        for b in -6..=6 {
            let z = point(D::from(a * a - b * b), D::from(2 * a * b))?;
            let expected = point(D::from(a), D::from(b))?;
            if a > 0 || b >= 0 {
                assert_eq!(z.sqrt_with(&mut cx)?, expected);
            }
            if a > 0 || b <= 0 {
                assert_eq!(z.sqrt_lower_with(&mut cx)?, expected);
            }
        }
    }
    assert!(point(D::ONE, D::ONE)?.sqrt_with(&mut cx).is_err());
    let mut cx = Context::new(8)?;
    for sign in [-1, 1] {
        let y = D::new(sign, 250);
        let z = point(D::from(-4), y.clone())?;
        let root = z.sqrt_with(&mut cx)?;
        let (lo, hi) = root.re.interval_with(&mut cx)?.into_bounds();
        assert!(lo > D::new(249, 253) && hi < D::new(251, 253));
        assert_eq!(root.im.center().is_sign_negative(), sign < 0);
        assert_eq!(root, z.sqrt_lower_with(&mut cx)?);
        let positive = point(D::from(4), y)?.sqrt_with(&mut cx)?;
        assert_eq!(positive.im.center().abs(), root.re.center().clone());
        assert_eq!(positive.im.radius(), root.re.radius());
        assert_eq!(positive.im.center().is_sign_negative(), sign < 0);
    }
    Ok(())
}

#[test]
fn extreme_exponents_and_sticky_context() -> Test {
    let mut cx = Context::new(12)?
        .with_rounding(Rounding::Floor)
        .with_traps(Status::INEXACT);
    for e in [900_000_000_000_000_000_i64, -900_000_000_000_000_000] {
        let z = point(format!("3e{e}").parse()?, format!("-4e{e}").parse()?)?;
        let expected = point(
            format!("2e{}", e / 2).parse()?,
            format!("-1e{}", e / 2).parse()?,
        )?;
        assert_eq!(z.sqrt_with(&mut cx)?, expected);
    }
    cx.raise(Status::UNDERFLOW);
    let root = point(D::ONE, D::ONE)?.sqrt_with(&mut cx)?;
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert_eq!(cx.traps, Status::INEXACT);
    assert_eq!(cx.rounding, Rounding::Floor);
    assert!(cx.status().contains(Status::INEXACT | Status::UNDERFLOW));
    assert!(root.re.center() > root.re.radius());
    let mut narrow = Context::new(3)?.with_exponents(-2, 2)?;
    let z = point(D::from(30_000), D::from(40_000))?;
    assert_eq!(
        z.sqrt_with(&mut narrow)?,
        point(D::from(200), D::from(100))?
    );
    let large = point(D::from(1_000_000), D::ZERO)?;
    assert_eq!(large.sqrt_with(&mut narrow), Err(ConversionError::Range));
    assert!(narrow.status().contains(Status::OVERFLOW));
    Ok(())
}
