//! Guarded complex segment integrals and independent quadrature bounds.
use numkit::{
    Ball, Complex, Context, Decimal as D,
    real::{Bounds, ComplexBallPolynomial as Poly, RealError},
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;
type Coeff = Complex<Ball<D>>;

fn point(x: i32, y: i32) -> Test<Coeff> {
    Ok(Complex::new(
        Ball::new(x.into(), D::ZERO)?,
        Ball::new(y.into(), D::ZERO)?,
    ))
}

fn endpoint(x: i32, y: i32) -> Complex<D> {
    Complex::new(x.into(), y.into())
}

fn identity() -> Test<Poly> {
    Ok(Poly::new(&[point(1, 0)?, point(0, 0)?])?)
}

fn check(x: &Ball<D>, lo: &str, hi: &str, negate: bool) -> Test {
    let b = Bounds::new(lo.parse()?, hi.parse()?)?;
    let b = if negate { b.try_neg()? } else { b };
    assert!(x.interval_with(&mut { Context::UNLIMITED })?.encloses(b));
    Ok(())
}

#[test]
fn acb_on_uncertain_complex_cubics() -> Test {
    // P(z) = a + bz + cz³. Vary both coordinates of a and b.
    let p = Poly::new(&[
        Complex::new(
            Ball::new(D::new(3125, 5), D::ZERO)?,
            Ball::new(D::new(-625, 4), D::ZERO)?,
        ),
        point(0, 0)?,
        Complex::new(
            Ball::new(D::new(25, 2), D::new(3125, 5))?,
            Ball::new(D::new(-375, 3), D::new(3125, 5))?,
        ),
        Complex::new(
            Ball::new(D::from(2), D::new(625, 4))?,
            Ball::new(D::new(5, 1), D::new(625, 4))?,
        ),
    ])?;
    let a = Complex::new(D::new(-5, 1), D::new(25, 2));
    let b = Complex::new(D::new(75, 2), D::new(-125, 3));
    for (from, to, reverse) in [(&a, &b, false), (&b, &a, true)] {
        for (order, digits) in [(0, 1), (3, 16), (12, 42)] {
            let inverse = p.integral_recip_between(from, to, order, digits)?;
            let log = p.integral_ln_between(from, to, order, digits)?;
            let mut count = 0;
            for row in include_str!("guarded_segments.txt")
                .lines()
                .filter(|r| !r.starts_with('#'))
            {
                let mut cols = row.split_whitespace();
                for x in [&inverse.re, &inverse.im, &log.re, &log.im] {
                    check(
                        x,
                        cols.next().ok_or("missing lower")?,
                        cols.next().ok_or("missing upper")?,
                        reverse,
                    )?;
                }
                assert_eq!(cols.next(), None);
                count += 1;
            }
            assert_eq!(count, 16);
        }
    }
    Ok(())
}

#[test]
fn pi_over_four_and_logarithm_primitive() -> Test {
    let a = endpoint(0, 0);
    let b = endpoint(1, 0);
    let c = endpoint(2, 0);
    let p = Poly::new(&[point(1, 0)?, point(0, 0)?, point(1, 0)?])?;
    let z = identity()?;
    // ∫ 1/(1+x²) dx from 0 to 1 is π/4. ∫ ln(x) dx from 1 to
    // 2 is 2 ln(2) − 1. Enclose adjacent 45-place Arb brackets.
    for n in [0, 8, 64] {
        let inverse = p.integral_recip_between(&a, &b, n, 28)?;
        check(
            &inverse.re,
            "0.785398163397448309615660845819875721049292349",
            "0.785398163397448309615660845819875721049292350",
            false,
        )?;
        assert!(inverse.im.contains(&D::ZERO));
        let log = z.integral_ln_between(&c, &b, n, 28)?;
        check(
            &log.re,
            "0.386294361119890618834464242916353136151000268",
            "0.386294361119890618834464242916353136151000269",
            true,
        )?;
        assert!(log.im.contains(&D::ZERO));
        if n == 64 {
            for axis in [&inverse.re, &inverse.im, &log.re, &log.im] {
                assert!(axis.radius() < &D::new(1, 19));
            }
        }
    }
    Ok(())
}

#[test]
fn midpoint_failure_and_inconclusive_disks() -> Test {
    let p = identity()?;
    let a = endpoint(-1, 0);
    let b = endpoint(1, 0);
    let c = endpoint(2, 0);
    assert_eq!(
        p.integral_recip_between(&a, &b, 0, 16),
        Err(RealError::Domain)
    );
    assert_eq!(p.integral_ln_between(&a, &b, 0, 16), Err(RealError::Domain));
    assert_eq!(
        p.integral_recip_between(&a, &c, 4, 16),
        Err(RealError::Unresolved)
    );
    assert_eq!(
        p.integral_ln_between(&a, &c, 4, 16),
        Err(RealError::Unresolved)
    );
    // The cut matters for log even on a segment excluding zero.
    let negative = endpoint(-2, 0);
    assert!(p.integral_recip_between(&a, &negative, 8, 16).is_ok());
    assert_eq!(
        p.integral_ln_between(&a, &negative, 8, 16),
        Err(RealError::Domain)
    );
    let uncertain = Poly::new(&[Complex::new(
        Ball::new(D::ONE, D::ONE)?,
        Ball::new(D::ZERO, D::ZERO)?,
    )])?;
    assert_eq!(
        uncertain.integral_recip_between(&a, &b, 0, 16),
        Err(RealError::Unresolved)
    );
    assert_eq!(
        uncertain.integral_ln_between(&a, &b, 0, 16),
        Err(RealError::Unresolved)
    );
    Ok(())
}

#[test]
fn split_a_regular_segment_when_the_disk_reaches_zero() -> Test {
    let p = identity()?;
    let a = endpoint(1, -1);
    let b = endpoint(1, 1);
    let mid = endpoint(1, 0);
    // The full disk is tangent to zero, but neither half disk is.
    assert_eq!(
        p.integral_recip_between(&a, &b, 24, 28),
        Err(RealError::Unresolved)
    );
    assert_eq!(
        p.integral_ln_between(&a, &b, 24, 28),
        Err(RealError::Unresolved)
    );
    let left = p.integral_recip_between(&a, &mid, 24, 28)?;
    let right = p.integral_recip_between(&mid, &b, 24, 28)?;
    let value = left.add_with(&right, &mut Context::new(28)?)?;
    // ln(1+i) − ln(1−i) = iπ/2.
    assert!(value.re.contains(&D::ZERO));
    check(
        &value.im,
        "1.57079632679489661923132169163975144209858",
        "1.57079632679489661923132169163975144209859",
        false,
    )?;
    assert!(p.integral_ln_between(&a, &mid, 24, 28).is_ok());
    assert!(p.integral_ln_between(&mid, &b, 24, 28).is_ok());
    Ok(())
}

#[test]
fn separated_sides_and_true_cut_crossing() -> Test {
    let p = identity()?;
    for sign in [-1, 1] {
        let a = Complex::new(-D::ONE, D::new(sign, 80));
        let b = Complex::new(-D::ONE, D::new(sign * 2, 80));
        let other = Complex::new(-D::ONE, D::new(-sign * 2, 80));
        let value = p.integral_ln_between(&a, &b, 12, 24)?;
        // The displacement ±i·10⁻⁸⁰ and argument near ±π produce
        // a strictly negative real part on either side of the cut.
        let bound = Bounds::new(D::new(-315, 82), D::new(-314, 82))?;
        assert!(bound.encloses(value.re.interval_with(&mut { Context::UNLIMITED })?));
        assert_eq!(
            p.integral_ln_between(&a, &other, 12, 24),
            Err(RealError::Unresolved)
        );
        assert!(p.integral_recip_between(&a, &other, 12, 24).is_ok());
    }
    Ok(())
}

#[test]
fn short_displacement_empty_segments_and_limits() -> Test {
    let unit = Poly::new(&[point(1, 0)?])?;
    let zero = Poly::new(&[])?;
    let a = Complex::new("1e40".parse()?, "-1e40".parse()?);
    let b = Complex::new(
        "10000000000000000000000000000000000000001".parse()?,
        "-10000000000000000000000000000000000000002".parse()?,
    );
    assert_eq!(unit.integral_recip_between(&a, &b, 0, 1)?, point(1, -2)?);
    assert_eq!(unit.integral_ln_between(&a, &b, 0, 16)?, point(0, 0)?);
    assert_eq!(zero.integral_recip_between(&a, &a, 64, 4096)?, point(0, 0)?);
    assert_eq!(zero.integral_ln_between(&a, &a, 64, 4096)?, point(0, 0)?);
    assert_eq!(
        zero.integral_recip_between(&a, &b, 1, 16),
        Err(RealError::Domain)
    );
    assert_eq!(
        zero.integral_ln_between(&a, &b, 1, 16),
        Err(RealError::Domain)
    );
    for (order, digits) in [(65, 16), (1, 0), (2, usize::MAX), (usize::MAX, usize::MAX)] {
        assert_eq!(
            unit.integral_recip_between(&a, &a, order, digits),
            Err(RealError::Limit)
        );
        assert_eq!(
            unit.integral_ln_between(&a, &a, order, digits),
            Err(RealError::Limit)
        );
    }
    for x in [D::NAN, D::INFINITY, -D::INFINITY] {
        let bad = Complex::new(D::ZERO, x);
        assert_eq!(
            unit.integral_recip_between(&bad, &a, 1, 16),
            Err(RealError::Domain)
        );
        assert_eq!(
            unit.integral_ln_between(&a, &bad, 1, 16),
            Err(RealError::Domain)
        );
    }
    Ok(())
}
