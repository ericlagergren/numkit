//! Compare both sides of the logarithm cut with independent Acb points.
use numkit::{Ball, Complex, Context, Decimal as D};
use numkit_real::{Bounds, ComplexBoxLog, LogRange, RealError};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;
type Rect = Complex<Ball<D>>;

fn point(x: D, y: D) -> Result<Rect> {
    Ok(Rect::new(Ball::new(x, D::ZERO)?, Ball::new(y, D::ZERO)?))
}

fn rect([a, b, c, d]: [i128; 4]) -> Result<Rect> {
    let axis = |u, v| Ball::new(D::new((u + v) * 5, 1), D::new((v - u) * 5, 1));
    Ok(Rect::new(axis(a, b)?, axis(c, d)?))
}

struct Sample {
    point: Complex<D>,
    real: Bounds,
    angle: Bounds,
}

impl Sample {
    fn angle(&self, lower: bool) -> Result<Bounds> {
        if lower && self.point.im.is_zero() && self.point.re < D::ZERO {
            return Ok(self.angle.clone().try_neg()?);
        }
        Ok(self.angle.clone())
    }
}

fn references() -> Result<Vec<Sample>> {
    let mut data = Vec::new();
    for line in include_str!("complex_log.txt")
        .lines()
        .filter(|s| !s.starts_with('#'))
    {
        let mut row = line.split_whitespace();
        let mut next = || -> Result<D> { Ok(row.next().ok_or("missing field")?.parse()?) };
        data.push(Sample {
            point: Complex::new(next()?, next()?),
            real: Bounds::new(next()?, next()?)?,
            angle: Bounds::new(next()?, next()?)?,
        });
        assert!(row.next().is_none());
    }
    assert_eq!(data.len(), 61);
    Ok(data)
}

#[test]
fn independent_points_on_both_conventions() -> Result {
    for sample in references()? {
        let z = point(sample.point.re.clone(), sample.point.im.clone())?;
        for p in [1, 16, 60] {
            let mut cx = Context::new(p)?;
            for (image, lower) in [(z.ln_at(p)?, false), (z.ln_lower_at(p)?, true)] {
                let LogRange::Single(bounds) = image else {
                    return Err("singleton input split".into());
                };
                let angle = sample.angle(lower)?;
                assert!(
                    bounds.re.encloses(sample.real.clone()),
                    "real part of {z:?}"
                );
                assert!(bounds.im.encloses(angle.clone()), "argument of {z:?}");
                assert_eq!(bounds.im, angle.round_with(&mut cx)?);
                assert_eq!(
                    bounds.re,
                    sample.real.round_with(&mut cx)?,
                    "p={p}, z={z:?}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn corners_edges_and_interior_per_branch() -> Result {
    let data = references()?;
    for coordinates in [
        [-4, -1, -2, 4],
        [-4, -2, -4, 0],
        [-4, -1, 0, 1],
        [-2, 4, 1, 4],
        [-4, 2, -4, -2],
        [1, 4, -2, 2],
        [0, 4, -4, -1],
        [-4, 0, 1, 4],
    ] {
        let z = rect(coordinates)?;
        for p in [1, 24, 60] {
            for (image, lower_side) in [(z.ln_at(p)?, false), (z.ln_lower_at(p)?, true)] {
                let mut count = 0;
                for sample in data.iter().filter(|s| z.contains(&s.point)) {
                    let angle = sample.angle(lower_side)?;
                    let branch = match &image {
                        LogRange::Single(x) => x,
                        LogRange::Split { lower, upper } => {
                            assert!(lower.im.as_bounds().1 < &D::ZERO);
                            assert!(upper.im.as_bounds().0 > &D::ZERO);
                            if angle.as_bounds().0 < &D::ZERO {
                                lower
                            } else {
                                upper
                            }
                        }
                    };
                    assert!(branch.im.encloses(angle));
                    assert!(branch.re.encloses(sample.real.clone()));
                    count += 1;
                }
                assert!(count >= 4);
            }
        }
    }
    Ok(())
}

#[test]
fn a_cut_only_component_gets_its_own_modulus() -> Result {
    let z = rect([-1, -1, -2, 0])?;
    let image = z.ln_at(32)?;
    let LogRange::Split { lower, upper } = image.clone() else {
        return Err("expected both sides".into());
    };
    assert_eq!(upper.re, Bounds::singleton(D::ZERO)?);
    assert!(lower.re.as_bounds().0.is_zero() && lower.re.as_bounds().1 > &D::new(8, 1));
    let hull = image.hull();
    assert!(hull.im.contains_zero());
    assert_eq!(hull.re, lower.re);
    assert_eq!(z.ln_lower_at(32)?, LogRange::Single(lower));
    let LogRange::Split { lower, upper } = z.conj().ln_lower_at(32)? else {
        return Err("expected reflected sides".into());
    };
    assert_eq!(lower.re, Bounds::singleton(D::ZERO)?);
    assert_eq!(upper.re, hull.re);
    Ok(())
}

#[test]
fn near_the_unit_circle() -> Result {
    let z = point(D::new(6, 1), D::new(-8, 1))?;
    assert_eq!(z.ln_at(16)?.hull().re, Bounds::singleton(D::ZERO)?);
    let almost = point(D::ONE, D::new(1, 250))?.ln_at(24)?.hull();
    let (lo, hi) = almost.re.into_bounds();
    assert!(lo > D::new(499, 503) && hi == D::new(5, 501));
    assert!(almost.im.as_bounds().0 > &D::new(99, 252));
    Ok(())
}

#[test]
fn excluded_origin_and_output_limits() -> Result {
    for coordinates in [[0, 0, 0, 0], [-2, 0, -1, 0], [-1, 1, -1, 1], [0, 4, -1, 2]] {
        let z = rect(coordinates)?;
        assert_eq!(z.ln_at(10), Err(RealError::Domain));
        assert_eq!(z.ln_lower_at(10), Err(RealError::Domain));
    }
    let one = point(D::ONE, -D::ZERO)?;
    let exactly_zero = one.ln_at(4096)?.hull();
    assert_eq!(exactly_zero.re, Bounds::singleton(D::ZERO)?);
    assert_eq!(exactly_zero.im, Bounds::singleton(D::ZERO)?);
    for p in [0, 4097, usize::MAX] {
        assert_eq!(one.ln_at(p), Err(RealError::Limit));
    }
    Ok(())
}
