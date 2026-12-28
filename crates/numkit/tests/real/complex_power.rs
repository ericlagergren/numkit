//! Independent Acb checks for both branch choices and zero-containing boxes.
use numkit::{
    Ball, Complex, Context, Decimal as D,
    real::{Bounds, ComplexBoxPower, PowerRange, RealError},
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;
type Z = Complex<Ball<D>>;
type Rect = Complex<Bounds>;

fn rect(x: &str, r: &str, y: &str, s: &str) -> Test<Z> {
    Ok(Z::new(
        Ball::new(x.parse()?, r.parse()?)?,
        Ball::new(y.parse()?, s.parse()?)?,
    ))
}

fn point(x: &str, y: &str) -> Test<Z> {
    rect(x, "0", y, "0")
}

fn check(image: &Rect, witness: &Rect) {
    for (b, w) in [(&image.re, &witness.re), (&image.im, &witness.im)] {
        let (lo, hi) = w.as_bounds();
        assert!(
            b.contains(lo.clone()) && b.contains(hi.clone()),
            "{w} outside {b}"
        );
    }
}

fn read(row: &mut core::str::SplitWhitespace<'_>) -> Test<Rect> {
    let mut next = || -> Test<D> { Ok(row.next().ok_or("missing")?.parse()?) };
    Ok(Rect::new(
        Bounds::new(next()?, next()?)?,
        Bounds::new(next()?, next()?)?,
    ))
}

#[test]
fn independent_acb_points_and_box_corners() -> Test {
    let cut = rect("-2", "1", "0", "0.25")?;
    let w = rect("0.5", "0.25", "0", "0.375")?;
    let mut cx = Context::new(90)?;
    for p in [1, 16, 60] {
        let PowerRange::Split { lower, upper } = cut.pow_at(&w, p)? else {
            return Err("lost split".into());
        };
        let around = rect("0", "3", "0", "0.25")?.pow_at(&w, p)?.hull();
        let mut count = 0;
        for line in include_str!("complex_power.txt")
            .lines()
            .filter(|l| !l.starts_with('#'))
        {
            let mut row = line.split_whitespace();
            let x = row.next().ok_or("x")?;
            let y = row.next().ok_or("y")?;
            let a = row.next().ok_or("a")?;
            let b = row.next().ok_or("b")?;
            let z = point(x, y)?;
            let exponent = point(a, b)?;
            let principal = read(&mut row)?;
            let other = if y == "0" && x.starts_with('-') {
                read(&mut row)?
            } else {
                principal.clone()
            };
            assert!(row.next().is_none());
            let image = z.pow_at(&exponent, p)?.hull();
            check(&image, &principal);
            check(&z.pow_lower_at(&exponent, p)?.hull(), &other);
            if p == 60 {
                for axis in [&image.re, &image.im] {
                    assert!(
                        axis.width_with(&mut cx)? < "1e-55".parse()?,
                        "{x} {y} {a} {b}: {axis}"
                    );
                }
            }
            if count < 45 {
                check(if y.starts_with('-') { &lower } else { &upper }, &principal);
                check(if y == "0.25" { &upper } else { &lower }, &other);
                check(&around, &principal);
                check(&around, &other);
            }
            count += 1;
        }
        assert_eq!(count, 53);
    }
    Ok(())
}

#[test]
fn split_preserves_gap_and_edge_conventions() -> Test {
    let half = point("0.5", "0")?;
    for y in ["0", "-0"] {
        let z = point("-4", y)?;
        let principal = z.pow_at(&half, 25)?.hull();
        let other = z.pow_lower_at(&half, 25)?.hull();
        assert!(principal.re.contains_zero() && principal.im.contains(D::from(2)));
        assert!(other.re.contains_zero() && other.im.contains(D::from(-2)));
    }
    let edge = rect("-4", "0", "-0.5", "0.5")?;
    let image = edge.pow_at(&half, 25)?;
    let PowerRange::Split { lower, upper } = &image else {
        return Err("expected a split at the edge".into());
    };
    assert!(lower.im.contains(D::from(-2)) && upper.im.contains(D::from(2)));
    assert!(lower.im.as_bounds().1 < &D::ZERO && upper.im.as_bounds().0 > &D::ZERO);
    assert!(image.hull().im.contains_zero());
    assert!(matches!(
        edge.pow_lower_at(&half, 25)?,
        PowerRange::Single(_)
    ));
    assert!(matches!(
        edge.conj().pow_lower_at(&half, 25)?,
        PowerRange::Split { .. }
    ));
    Ok(())
}

#[test]
fn zero_and_identity_cases() -> Test {
    let zero = point("0", "-0")?;
    let one = point("1", "0")?;
    let w = rect("1.5", "0.5", "0", "1")?;
    let box_input = rect("-1", "1", "0", "0.1")?;
    let value = zero.pow_at(&w, 20)?.hull();
    for b in [&value.re, &value.im] {
        assert!(b.is_singleton() && b.contains_zero());
    }
    for bad in [
        zero.clone(),
        point("-1", "0")?,
        point("0", "1")?,
        rect("1", "1", "3", "1")?,
    ] {
        assert_eq!(zero.pow_at(&bad, 20), Err(RealError::Domain));
        assert_eq!(box_input.pow_lower_at(&bad, 20), Err(RealError::Domain));
    }
    let identity = box_input.pow_at(&one, 20)?.hull();
    assert_eq!(identity.re, Bounds::new(D::from(-2), D::ZERO)?);
    assert_eq!(identity.im, Bounds::new(D::new(-1, 1), D::new(1, 1))?);
    let unit = one.pow_at(&box_input, 10)?;
    assert_eq!(point("-2", "0")?.pow_at(&zero, 10)?, unit);
    assert_eq!(
        unit.hull(),
        Rect::new(Bounds::singleton(D::ONE)?, Bounds::singleton(D::ZERO)?)
    );
    Ok(())
}

#[test]
fn small_disk_uses_smallest_positive_real_exponent() -> Test {
    // The farthest corner is 0.15 + 0.2i, of modulus 1/4. The largest
    // modulus over 1/2 ≤ w ≤ 3/2 is therefore 1/2.
    let z = rect("0", "0.15", "0", "0.2")?;
    let w = rect("1", "0.5", "0", "0")?;
    let image = z.pow_at(&w, 24)?.hull();
    for b in [&image.re, &image.im] {
        assert!(b.contains(D::new(5, 1)) && b.contains(D::new(-5, 1)));
        assert!(!b.contains(D::new(51, 2)));
    }
    Ok(())
}

#[test]
fn resource_and_reduction_limits() -> Test {
    let z = point("-1", "0")?;
    let zero = point("0", "0")?;
    for p in [0, 4097, usize::MAX] {
        assert_eq!(z.pow_at(&zero, p), Err(RealError::Limit));
        assert_eq!(zero.pow_lower_at(&z, p), Err(RealError::Limit));
    }
    assert_eq!(
        z.pow_at(&point("1000000000", "0")?, 24),
        Err(RealError::Limit)
    );
    Ok(())
}
