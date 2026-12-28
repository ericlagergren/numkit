//! Odd-degree Student probabilities from independent incomplete beta values.

use numkit::{Ball, Context, Decimal as D, MAX_EXPONENT};
use numkit_real::{Bounds, DecimalReal as Real, DecimalSet as RealSet, RealError, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(bounds) => Ok(bounds),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

#[test]
fn incomplete_beta_references_and_reflection() -> Result {
    let mut cx = Context::new(40)?;
    let mut count = 0;
    for line in include_str!("student_odd.txt").lines() {
        let mut fields = line.split_whitespace();
        let df: u32 = fields.next().ok_or("missing df")?.parse()?;
        let x: D = fields.next().ok_or("missing argument")?.parse()?;
        let lower: D = fields.next().ok_or("missing CDF")?.parse()?;
        let upper: D = fields.next().ok_or("missing SF")?.parse()?;
        assert!(fields.next().is_none());
        let t = point(x.clone())?;
        let mirror = point(-&x)?;
        let cdf = t.student_t_cdf_at(df, 34)?;
        let sf = t.student_t_sf_at(df, 34)?;
        assert_eq!(cdf, mirror.student_t_sf_at(df, 34)?);
        assert_eq!(sf, mirror.student_t_cdf_at(df, 34)?);
        for (image, target) in [(cdf, lower), (sf, upper)] {
            let bounds = defined(image)?;
            assert!(*bounds.as_bounds().0 > D::ZERO && *bounds.as_bounds().1 <= D::ONE);
            assert!(
                bounds.contains(target.clone()),
                "{df}, {x}: {bounds} vs {target}"
            );
            assert!(bounds.width_with(&mut cx)? <= cx.mul(&target, &D::new(2, 33)));
        }
        count += 1;
    }
    assert_eq!(count, 72);
    Ok(())
}

#[test]
fn one_degree_matches_the_cauchy_angle() -> Result {
    for x in [D::new(1, 3), D::new(5, 1), D::ONE, D::from(2), D::from(100)] {
        let angle = Real::from(1).atan2(Real::try_from(x.clone())?);
        let reference = (angle / Real::pi()).enclose(50)?;
        assert!(defined(point(x)?.student_t_sf_at(1, 34)?)?.encloses(reference));
    }
    Ok(())
}

#[test]
fn square_underflow_preserves_the_cauchy_tail() -> Result {
    let scale = MAX_EXPONENT / 2 + 100;
    let x = D::from_parts(false, 1u8.into(), scale)?;
    let direct = point(x.clone())?;
    let mirror = point(-x)?;
    let sf = defined(direct.student_t_sf_at(1, 16)?)?;
    assert_eq!(sf, defined(mirror.student_t_cdf_at(1, 16)?)?);
    assert!(sf.as_bounds().0 > &D::ZERO);
    assert_eq!(sf.as_bounds().1.adjusted(), -scale - 1);
    let huge = point(D::from_parts(false, 9u8.into(), MAX_EXPONENT)?)?;
    let tail = defined(huge.student_t_sf_at(63, 16)?)?;
    assert_eq!(tail.as_bounds().0, &D::ZERO);
    assert!(tail.as_bounds().1 > &D::ZERO);
    assert!(defined(huge.student_t_cdf_at(63, 16)?)?.contains(D::ONE));
    Ok(())
}

#[test]
fn whole_measurements_zero_and_work_limits() -> Result {
    let half = Bounds::singleton(D::new(5, 1))?;
    let zero = point(-D::ZERO)?;
    let ball = RealSet::from(Ball::new(D::ONE, D::from(9))?);
    let left = point(D::from(-8))?;
    let right = point(D::from(10))?;
    for df in [1, 7, 63] {
        assert_eq!(defined(zero.student_t_cdf_at(df, 1)?)?, half);
        assert_eq!(defined(zero.student_t_sf_at(df, 256)?)?, half);
        let cdf =
            defined(left.student_t_cdf_at(df, 7)?)?.hull(defined(right.student_t_cdf_at(df, 7)?)?);
        let sf =
            defined(left.student_t_sf_at(df, 7)?)?.hull(defined(right.student_t_sf_at(df, 7)?)?);
        assert_eq!(defined(ball.student_t_cdf_at(df, 7)?)?, cdf);
        assert_eq!(defined(ball.student_t_sf_at(df, 7)?)?, sf);
        assert!(cdf.contains(D::new(5, 1)) && sf.contains(D::new(5, 1)));
    }
    assert_eq!(zero.student_t_sf_at(63, 0), Err(RealError::Limit));
    assert_eq!(zero.student_t_cdf_at(63, 257), Err(RealError::Limit));
    let switch = point(D::from(3))?;
    let sf = defined(switch.student_t_sf_at(9, 256)?)?;
    assert!(sf.width_with(&mut Context::DEFAULT.clone())? <= D::new(2, 258));
    Ok(())
}
