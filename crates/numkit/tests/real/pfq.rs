//! Directed Arb references, exact polynomial witnesses and argument limits.

use numkit::{
    Ball, Context, Decimal as D, Rational, Rounding,
    real::{Bounds, DecimalSet as RealSet, RealError, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(bounds) => Ok(bounds),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

fn params(values: &str) -> Result<Vec<i32>> {
    if values == "-" {
        return Ok(Vec::new());
    }
    Ok(values
        .split(',')
        .map(str::parse)
        .collect::<core::result::Result<_, _>>()?)
}

#[test]
fn arb_brackets_across_orders_and_signs() -> Result {
    let mut count = 0;
    for line in include_str!("pfq.txt").lines() {
        let mut row = line.split_whitespace();
        let top = params(row.next().ok_or("top")?)?;
        let bottom = params(row.next().ok_or("bottom")?)?;
        let x: D = row.next().ok_or("argument")?.parse()?;
        let lo: D = row.next().ok_or("lower")?.parse()?;
        let hi: D = row.next().ok_or("upper")?.parse()?;
        assert_eq!(row.next(), None);
        let scale = hi.abs();
        let target = Bounds::new(lo, hi)?;
        let input = RealSet::from(Bounds::singleton(x)?);
        for p in [7, 34, 68, 256] {
            let got = defined(input.hyp_pfq_at(&top, &bottom, p)?)?;
            assert!(got.encloses(target.clone()), "row {count} at {p} digits");
            let mut cx = Context::new(p)?;
            let tolerance = cx.mul(&scale, &D::new(3, p as i32 - 1));
            assert!(got.width_with(&mut cx)? <= tolerance);
        }
        count += 1;
    }
    assert_eq!(count, 22);
    Ok(())
}

#[test]
fn geometric_series_at_full_precision() -> Result {
    let quarter = D::new(25, 2);
    let reference = Context::new(280)?;
    for (x, denominator) in [
        (-&quarter, 5),
        (quarter, 3),
        (D::new(-75, 2), 7),
        (D::new(75, 2), 1),
    ] {
        let value = Rational::new(4, denominator)?;
        let target = Bounds::new(
            value.to_decimal(&mut reference.with_rounding(Rounding::Floor)),
            value.to_decimal(&mut reference.with_rounding(Rounding::Ceiling)),
        )?;
        let input = RealSet::from(Bounds::singleton(x)?);
        let got = defined(input.hyp_pfq_at(&[1], &[], 256)?)?;
        assert!(got.encloses(target));
        assert!(got.width_with(&mut Context::new(256)?)? <= D::new(2, 255));
    }
    let interval = RealSet::from(Bounds::new(D::new(-75, 2), D::new(75, 2))?);
    let ball = RealSet::from(Ball::new(D::ZERO, D::new(75, 2))?);
    let mixed = defined(interval.hyp_pfq_at(&[1], &[], 16)?)?;
    assert_eq!(mixed, defined(ball.hyp_pfq_at(&[1], &[], 16)?)?);
    for k in -15..=15 {
        let y = Rational::new(20, (20 - k) as u128)?.to_decimal(&mut Context::new(80)?);
        assert!(mixed.contains(y));
    }
    Ok(())
}

#[test]
fn exact_polynomials_and_interior_extremum() -> Result {
    let interval = RealSet::from(Bounds::new(-D::ONE, D::from(2))?);
    let ball = RealSet::from(Ball::new(D::new(5, 1), D::new(15, 1))?);
    // The minimum of (1−x)² at x=1 is missed by both endpoints.
    let image = defined(interval.hyp_pfq_at(&[-2], &[], 16)?)?;
    assert_eq!(image, defined(ball.hyp_pfq_at(&[-2], &[], 16)?)?);
    assert!(image.encloses(Bounds::new(D::ZERO, D::from(4))?));
    let mut exact = Context::UNLIMITED;
    for x in [-16, -1, 0, 1, 2, 16] {
        let input = RealSet::from(Bounds::singleton(D::from(x))?);
        // Earliest degree is 2 in either order, even though p > q+1.
        let target = Bounds::singleton(D::from(1 + 20 * x + 120 * x * x))?;
        for top in [[-5, -2, 2], [-2, 2, -5]] {
            assert_eq!(defined(input.hyp_pfq_at(&top, &[], 16)?)?, target);
        }
        let mut y = D::ONE;
        for _ in 0..64 {
            y = exact.mul(&y, &D::from(1 - x));
        }
        assert!(defined(input.hyp_pfq_at(&[-64], &[], 90)?)?.contains(y));
    }
    let one = Bounds::singleton(D::ONE)?;
    assert_eq!(
        defined(interval.hyp_pfq_at(&[-64, 0, 16, 16], &[], 1)?)?,
        one
    );
    let zero = RealSet::from(Bounds::singleton(D::ZERO)?);
    assert_eq!(defined(zero.hyp_pfq_at(&[], &[], 1)?)?, one);
    Ok(())
}

#[test]
fn limits_include_the_entire_original_measurement() -> Result {
    let empty = RealSet::Empty;
    assert_eq!(empty.hyp_pfq_at(&[], &[], 12)?, SetImage::Empty);
    for b in [i32::MIN, -64, -1, 0] {
        assert_eq!(empty.hyp_pfq_at(&[0], &[b], 12), Err(RealError::Domain));
    }
    let x = RealSet::from(Bounds::singleton(D::ZERO)?);
    for a in [i32::MIN, -65, 17, i32::MAX] {
        assert_eq!(x.hyp_pfq_at(&[a], &[], 12), Err(RealError::Limit));
    }
    for p in [0, 257, usize::MAX] {
        assert_eq!(x.hyp_pfq_at(&[], &[], p), Err(RealError::Limit));
    }
    assert_eq!(x.hyp_pfq_at(&[], &[17], 12), Err(RealError::Limit));
    assert_eq!(x.hyp_pfq_at(&[1, 1], &[], 12), Err(RealError::Limit));
    assert_eq!(x.hyp_pfq_at(&[0; 5], &[], 12), Err(RealError::Limit));
    assert_eq!(x.hyp_pfq_at(&[], &[1; 5], 12), Err(RealError::Limit));
    let huge = RealSet::from(Bounds::singleton("1e1000000000000000001".parse()?)?);
    assert_eq!(huge.hyp_pfq_at(&[0], &[], 1), Err(RealError::Limit));
    for sign in [-1, 1] {
        let edge = RealSet::from(Ball::new(D::from(8 * sign), D::from(8))?);
        assert!(defined(edge.hyp_pfq_at(&[], &[], 1)?)?.contains(D::ONE));
        let beyond = RealSet::from(Ball::new(D::from(16 * sign), D::new(1, 320))?);
        assert_eq!(beyond.hyp_pfq_at(&[0], &[], 1), Err(RealError::Limit));
        let boundary = D::new(75 * i128::from(sign), 2);
        let near = RealSet::from(Ball::new(boundary, D::new(1, 320))?);
        assert_eq!(near.hyp_pfq_at(&[1], &[], 1), Err(RealError::Limit));
    }
    Ok(())
}
