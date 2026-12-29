//! Standard normal and Cauchy density ranges for measured arguments.

use numkit::{
    Ball, Context, Decimal as D, MAX_EXPONENT, Rounding,
    real::{Bounds, RealError, RealSet, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;
type Density = fn(&RealSet, usize) -> core::result::Result<SetImage, RealError>;
const LAWS: [Density; 2] = [RealSet::normal_pdf_at, RealSet::cauchy_pdf_at];

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

fn ball(c: D, r: D) -> Result<RealSet> {
    Ok(Ball::new(c, r)?.into())
}

fn defined(y: SetImage) -> Result<Bounds> {
    match y {
        SetImage::Defined(v) => Ok(v),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

fn positive(n: u8, exponent: i64) -> Result<D> {
    Ok(D::from_parts(false, n.into(), exponent)?)
}

#[test]
fn both_signs_and_reciprocal_switch_against_arb() -> Result {
    let mut count = 0;
    for row in include_str!("symmetric_pdf.txt").lines() {
        let [arg, a, b, c, d]: [&str; 5] = row
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "missing density reference")?;
        let t: D = arg.parse()?;
        let p = if arg == "0.625" {
            256
        } else if arg.starts_with("2145966026.") {
            7
        } else {
            34
        };
        let mut cx = Context::new(p)?;
        for (density, lo, hi) in [
            (RealSet::normal_pdf_at as Density, a, b),
            (RealSet::cauchy_pdf_at as Density, c, d),
        ] {
            let expected = Bounds::new(lo.parse()?, hi.parse()?)?.round_with(&mut cx)?;
            for x in [point(t.clone())?, ball(-&t, D::ZERO)?] {
                assert_eq!(defined(density(&x, p)?)?, expected, "{arg}");
                count += 1;
            }
        }
    }
    assert_eq!(count, 52);
    Ok(())
}

#[test]
fn closest_and_farthest_distances_include_crossings_and_contacts() -> Result {
    for density in LAWS {
        for (a, b, near, far) in [
            (-5, -1, 1, 5),
            (-4, 0, 0, 4),
            (-3, 1, 0, 3),
            (-2, 4, 0, 4),
            (0, 7, 0, 7),
            (1, 5, 1, 5),
        ] {
            let upper = defined(density(&point(D::from(near))?, 12)?)?;
            let lower = defined(density(&point(D::from(far))?, 12)?)?;
            let range = lower.hull(upper);
            let c = D::new(5 * i128::from(a + b), 1);
            let r = D::new(5 * i128::from(b - a), 1);
            let x = RealSet::from(Bounds::new(D::from(a), D::from(b))?);
            assert_eq!(defined(density(&x, 12)?)?, range);
            assert_eq!(defined(density(&ball(c, r)?, 12)?)?, range);
        }
    }
    Ok(())
}

#[test]
fn normal_cutoff_and_rounded_subnormals() -> Result {
    for p in [1, 7, 34, 4096] {
        let mut cx = Context::new(p)?;
        assert_eq!(cx.exponents(), (-MAX_EXPONENT, MAX_EXPONENT));
        assert_eq!(cx.etiny(), -MAX_EXPONENT - (p as i64 - 1));
        let first = cx.next_plus(&D::ZERO);
        assert_eq!(first, positive(1, cx.etiny())?);
        let tiny = Bounds::new(D::ZERO, first)?;
        for x in [D::from(3_000_000_000u32), positive(9, MAX_EXPONENT)?] {
            assert_eq!(defined(point(-x)?.normal_pdf_at(p)?)?, tiny);
        }
        if p <= 34 {
            for x in [2_145_966_027u32, 2_999_999_999] {
                assert_eq!(defined(point(D::from(x))?.normal_pdf_at(p)?)?, tiny);
            }
        }
    }
    let x = point("2145966026.28934724398910614633957221313238682".parse()?)?;
    let exp = Context::new(7)?.etiny();
    let sub = Bounds::new(positive(3, exp)?, positive(4, exp)?)?;
    assert_eq!(defined(x.normal_pdf_at(7)?)?, sub);
    Ok(())
}

#[test]
fn cauchy_reciprocal_scale_sweep_and_last_grid_units() -> Result {
    let pi = "3.1415926535897932384626433832795028841971693993751058209749445923"
        .parse::<D>()?
        .to_rational()?;
    let upper = &pi + D::new(1, 64).to_rational()?;
    for scale in -80..=80 {
        let x = D::new(1, scale);
        let q = x.to_rational()?;
        let den = numkit::Rational::ONE + &q * &q;
        let (l, h) = defined(point(x)?.cauchy_pdf_at(20)?)?.into_bounds();
        assert!(l.to_rational()? * &den * &upper <= numkit::Rational::ONE);
        assert!(h.to_rational()? * &den * &pi >= numkit::Rational::ONE);
    }
    for p in [1, 2, 7, 34, 4096] {
        let cx = Context::new(p)?;
        let exp = cx.etiny();
        let cutoff = (1 - exp) / 2;
        let tiny = Bounds::new(D::ZERO, positive(1, exp)?)?;
        assert_eq!(
            defined(point(positive(1, cutoff)?)?.cauchy_pdf_at(p)?)?,
            tiny
        );
        if (7..=34).contains(&p) {
            let lo = if exp % 2 == 0 { 31 } else { 3 };
            let sub = Bounds::new(positive(lo, exp)?, positive(lo + 1, exp)?)?;
            assert_eq!(
                defined(point(positive(1, cutoff - 1)?)?.cauchy_pdf_at(p)?)?,
                sub
            );
        }
    }
    Ok(())
}

#[test]
fn overflowing_ball_endpoints_and_tiny_arguments() -> Result {
    let c = positive(9, MAX_EXPONENT)?;
    let r = positive(8, MAX_EXPONENT)?;
    let huge = positive(1, MAX_EXPONENT + 1)?;
    let mut cx = Context::new(12)?.with_rounding(Rounding::Ceiling);
    assert!(cx.add(&c, &r).is_infinite());
    for density in LAWS {
        let peak = defined(density(&point(-D::ZERO)?, 12)?)?;
        let near_zero = point(positive(1, -MAX_EXPONENT - 300)?)?;
        assert_eq!(defined(density(&near_zero, 12)?)?, peak);
        for center in [c.clone(), -&c] {
            let touching = ball(center.clone(), c.clone())?;
            let expected = Bounds::new(D::ZERO, peak.as_bounds().1.clone())?;
            assert_eq!(defined(density(&touching, 12)?)?, expected);
            let away = ball(center, r.clone())?;
            let tiny = Bounds::new(D::ZERO, cx.next_plus(&D::ZERO))?;
            assert_eq!(defined(density(&away, 12)?)?, tiny);
            assert_eq!(defined(density(&ball(huge.clone(), D::ONE)?, 12)?)?, tiny);
        }
    }
    Ok(())
}

#[test]
fn precision_and_empty() {
    for density in LAWS {
        assert_eq!(density(&RealSet::Empty, 4096), Ok(SetImage::Empty));
        for p in [0, 4097, usize::MAX] {
            assert_eq!(density(&RealSet::Empty, p), Err(RealError::Limit));
        }
    }
}
