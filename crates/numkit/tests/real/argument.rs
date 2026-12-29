//! Separate outward angular ranges on opposite sides of the negative axis.
use numkit::{
    Ball, Complex, Context, Decimal as D,
    real::{ArgumentRange, Bounds, ComplexBoxArgument, RealError},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;
type Rect = Complex<Ball<D>>;

fn point(x: D, y: D) -> Result<Rect> {
    Ok(Rect::new(Ball::new(x, D::ZERO)?, Ball::new(y, D::ZERO)?))
}

fn rect([a, b, c, d]: [i128; 4]) -> Result<Rect> {
    let axis = |u, v| Ball::new(D::new((u + v) * 5, 1), D::new((v - u) * 5, 1));
    Ok(Rect::new(axis(a, b)?, axis(c, d)?))
}

fn references() -> Result<Vec<(Complex<D>, Bounds, Bounds)>> {
    let mut data = Vec::new();
    for line in include_str!("argument.txt")
        .lines()
        .filter(|line| !line.starts_with('#'))
    {
        let mut row = line.split_whitespace();
        let mut field = || -> Result<D> { Ok(row.next().ok_or("missing field")?.parse()?) };
        let z = Complex::new(field()?, field()?);
        let principal = Bounds::new(field()?, field()?)?;
        let reflected = if z.im.is_zero() && z.re < D::ZERO {
            principal.clone().try_neg()?
        } else {
            principal.clone()
        };
        assert!(row.next().is_none());
        data.push((z, principal, reflected));
    }
    assert_eq!(data.len(), 56);
    Ok(data)
}

#[test]
fn acb_at_points_and_axes() -> Result {
    for (t, principal, reflected) in references()? {
        let z = point(t.re, t.im)?;
        for p in [1, 16, 60] {
            let mut cx = Context::new(p)?;
            for (image, target) in [(z.arg_at(p)?, &principal), (z.arg_lower_at(p)?, &reflected)] {
                let expected = ArgumentRange::Single(target.round_with(&mut cx)?);
                assert_eq!(image, expected, "p={p}, {z:?}");
                assert!(image.hull().encloses(target.clone()));
            }
        }
    }
    Ok(())
}

fn covers(image: &ArgumentRange, value: &Bounds) -> bool {
    match image {
        ArgumentRange::Single(x) => x.encloses(value.clone()),
        ArgumentRange::Split { lower, upper } => {
            lower.encloses(value.clone()) || upper.encloses(value.clone())
        }
    }
}

#[test]
fn acb_corners_edges_and_interiors() -> Result {
    let samples = references()?;
    for coords in [
        [-4, -1, -2, 2],
        [-4, -2, -4, 0],
        [-4, -1, 0, 1],
        [-2, 4, 1, 4],
        [-4, 2, -4, -2],
        [1, 4, -2, 2],
        [0, 4, -4, -1],
        [-4, 0, 1, 4],
        [0, 0, -4, -1],
    ] {
        let z = rect(coords)?;
        for p in [1, 24, 60] {
            let upper = z.arg_at(p)?;
            let lower = z.arg_lower_at(p)?;
            let mut count = 0;
            for (t, a, b) in &samples {
                if z.contains(t) {
                    assert!(covers(&upper, a), "{coords:?} misses {a}");
                    assert!(covers(&lower, b), "{coords:?} misses {b}");
                    count += 1;
                }
            }
            assert!(count >= 3);
            let [_, b, c, d] = coords;
            assert_eq!(
                matches!(upper, ArgumentRange::Split { .. }),
                b < 0 && c < 0 && d >= 0
            );
            assert_eq!(
                matches!(lower, ArgumentRange::Split { .. }),
                b < 0 && c <= 0 && d > 0
            );
        }
    }
    Ok(())
}

#[test]
fn both_limits_on_contact_from_below() -> Result {
    let z = rect([-4, -1, -1, 0])?;
    let pi = references()?
        .into_iter()
        .find(|(t, _, _)| t.im.is_zero() && t.re < D::ZERO)
        .ok_or("missing cut")?
        .1;
    let image = z.arg_at(32)?;
    assert!(image.clone().hull().contains_zero());
    let ArgumentRange::Split { lower, upper } = image else {
        return Err("cut lost".into());
    };
    assert!(lower.encloses(pi.clone().try_neg()?));
    assert!(upper.encloses(pi.clone()));
    assert!(lower.as_bounds().1 < &D::from(-2));
    assert!(upper.as_bounds().0 > &D::from(3));
    assert_eq!(z.arg_lower_at(32)?, ArgumentRange::Single(lower));
    for y in [D::ZERO, -D::ZERO] {
        let axis = point(-D::ONE, y)?;
        assert_eq!(axis.arg_at(32)?, ArgumentRange::Single(upper.clone()));
        assert!(
            axis.arg_lower_at(32)?
                .hull()
                .encloses(pi.clone().try_neg()?)
        );
    }
    Ok(())
}

#[test]
fn rejected_origin_and_precision_limits() -> Result {
    for coords in [
        [0, 0, 0, 0],
        [-1, 0, -1, 0],
        [-1, 1, -1, 1],
        [0, 2, -1, 1],
        [-1, 2, 0, 0],
    ] {
        let z = rect(coords)?;
        assert_eq!(z.arg_at(10), Err(RealError::Domain));
        assert_eq!(z.arg_lower_at(10), Err(RealError::Domain));
    }
    let axis = point(D::ONE, -D::ZERO)?;
    for p in [0, 4097, usize::MAX] {
        assert_eq!(axis.arg_at(p), Err(RealError::Limit));
    }
    assert_eq!(
        axis.arg_at(4096)?,
        ArgumentRange::Single(Bounds::singleton(D::ZERO)?)
    );
    Ok(())
}

#[test]
fn extreme_ratios_and_tiny_angular_edges() -> Result {
    let tiny: D = "1e-900000000000000000".parse()?;
    let huge: D = "1e900000000000000000".parse()?;
    let near_vertical = point(tiny.clone(), huge.clone())?.arg_at(16)?.hull();
    assert_eq!(near_vertical, point(D::ZERO, D::ONE)?.arg_at(16)?.hull());
    let near_cut = point(-huge, -tiny)?.arg_at(16)?;
    assert_eq!(near_cut, point(-D::ONE, D::ZERO)?.arg_lower_at(16)?);
    let almost_flat = Rect::new(
        Ball::new(D::ZERO, D::ONE)?,
        Ball::new(D::new(1, 250), D::ZERO)?,
    );
    let (lo, hi) = almost_flat.arg_at(16)?.hull().into_bounds();
    assert!(lo > D::new(99, 252) && lo <= D::new(1, 250));
    assert!(hi > D::from(3));
    Ok(())
}
