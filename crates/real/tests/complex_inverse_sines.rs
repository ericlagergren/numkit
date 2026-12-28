//! Invert Acb image boxes of known complex arguments.
use numkit::{Ball, Complex, Context, Decimal as D};
use numkit_real::{Bounds, ComplexBoxInverseSines, RealError};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;
type Z = Complex<Ball<D>>;

fn rotate(z: &Z) -> Z {
    Z::new(z.im.clone(), -z.re.clone())
}

fn point(x: D, y: D) -> Test<Z> {
    Ok(Z::new(Ball::new(x, D::ZERO)?, Ball::new(y, D::ZERO)?))
}

fn check(z: Z, x: i32, y: i32, p: usize) -> Test {
    assert!(z.contains(&Complex::new(D::from(x), D::from(y))));
    if p == 60 {
        let limit = "1e-45".parse::<D>()?;
        assert!(z.re.radius() < &limit && z.im.radius() < &limit);
    }
    Ok(())
}

#[test]
fn independent_acb_sine_and_cosine_witnesses() -> Test {
    let mut cx = Context::new(160)?;
    let mut count = 0;
    for line in include_str!("complex_functions.txt").lines() {
        let mut row = line.split_whitespace();
        let mut integer = || row.next()?.parse::<i32>().ok();
        let (Some(x), Some(y)) = (integer(), integer()) else {
            continue;
        };
        if x.abs() > 2 || y.abs() > 2 {
            continue;
        }
        let mut fields = row.skip(4);
        let mut next = || -> Test<D> { Ok(fields.next().ok_or("missing endpoint")?.parse()?) };
        let mut axis = || -> Test<Ball<D>> {
            let bounds = Bounds::new(next()?, next()?)?;
            Ok(Ball::from_interval_with(bounds, &mut cx)?)
        };
        let sin = Z::new(axis()?, axis()?);
        let cos = Z::new(axis()?, axis()?);
        for p in [1, 16, 60] {
            if x.abs() <= 1 {
                check(sin.asin_at(p)?, x, y, p)?;
                check(rotate(&sin).asinh_at(p)?, y, -x, p)?;
                count += 2;
            }
            // cos(w) = cos(−w). Choose 0 ≤ Re(w) < π, with Im(w) ≤ 0
            // on the left boundary to take the selected cut value.
            let u = x.abs();
            let v = match x.cmp(&0) {
                core::cmp::Ordering::Less => -y,
                core::cmp::Ordering::Equal => -y.abs(),
                core::cmp::Ordering::Greater => y,
            };
            check(cos.acos_at(p)?, u, v, p)?;
            // cosh(±i w) = cos(w). Choose nonnegative real part and
            // nonnegative imaginary part on the real cut.
            let angle = if v > 0 { -u } else { u };
            check(cos.acosh_at(p)?, v.abs(), angle, p)?;
            count += 2;
        }
    }
    assert_eq!(count, 240);
    Ok(())
}

fn positive(b: &Ball<D>) -> bool {
    b.center() > b.radius()
}

fn both(b: &Ball<D>) -> bool {
    b.contains(&D::ONE) && b.contains(&-D::ONE)
}

#[test]
fn cut_limits_contact_and_signed_zero() -> Test {
    for x in [-2, 2] {
        let axis = Ball::new(D::from(x), D::ZERO)?;
        let half = D::new(5, 1);
        let above = Z::new(axis.clone(), Ball::new(half.clone(), half.clone())?);
        let below = Z::new(axis, Ball::new(-half.clone(), half)?);
        assert!(positive(&above.asin_at(24)?.im));
        assert!(positive(&-above.acos_at(24)?.im));
        assert!(positive(&rotate(&above).asinh_at(24)?.re));
        assert!(both(&below.asin_at(24)?.im));
        assert!(both(&below.acos_at(24)?.im));
        assert!(both(&rotate(&below).asinh_at(24)?.re));
        if x < 0 {
            assert!(positive(&above.acosh_at(24)?.im));
            assert!(both(&below.acosh_at(24)?.im));
        }
        for y in [D::ZERO, -D::ZERO] {
            let z = point(D::from(x), y)?;
            assert!(positive(&z.asin_at(24)?.im));
            assert!(positive(&-z.acos_at(24)?.im));
            assert!(positive(&rotate(&z).asinh_at(24)?.re));
            if x < 0 {
                assert!(positive(&z.acosh_at(24)?.im));
            }
        }
        let lower = point(D::from(x), D::new(-1, 30))?;
        assert!(positive(&-lower.asin_at(24)?.im));
        assert!(positive(&lower.acos_at(24)?.im));
    }
    Ok(())
}

#[test]
fn wide_box_clipping_and_real_branch_points() -> Test {
    // Independent distance intervals both reach zero, so the computed
    // lower bound of A needs clipping to 1 before dividing x by A.
    let wide = Ball::new(D::ZERO, D::from(2))?;
    let z = Z::new(wide, Ball::new(D::ZERO, D::ONE)?);
    let a = z.asin_at(16)?;
    let b = z.acos_at(16)?;
    let h = z.acosh_at(16)?;
    assert!(both(&a.im) && both(&b.im) && both(&h.im));
    assert!(both(&rotate(&z).asinh_at(16)?.re));
    assert!(a.contains_zero() && b.contains_zero() && h.contains_zero());

    // The entire real segment [−1, 1] gives zero height.
    let segment = Z::new(Ball::new(D::ZERO, D::ONE)?, Ball::new(D::ZERO, D::ZERO)?);
    for axis in [
        segment.asin_at(24)?.im,
        segment.acos_at(24)?.im,
        segment.acosh_at(24)?.re,
        rotate(&segment).asinh_at(24)?.re,
    ] {
        assert!(axis.is_singleton() && axis.contains(&D::ZERO));
    }
    for x in [-D::ONE, D::ONE] {
        let w = point(x, D::new(1, 70))?;
        assert!(w.asin_at(12)?.im.contains(&D::ZERO));
        assert!(positive(&w.asin_at(160)?.im));
    }
    Ok(())
}

#[test]
fn precision_and_working_range_limits() -> Test {
    let zero = point(D::ZERO, D::ZERO)?;
    for p in [0, 4097, usize::MAX] {
        assert_eq!(zero.asin_at(p), Err(RealError::Limit));
        assert_eq!(zero.acos_at(p), Err(RealError::Limit));
        assert_eq!(zero.asinh_at(p), Err(RealError::Limit));
        assert_eq!(zero.acosh_at(p), Err(RealError::Limit));
    }
    let huge = point(D::ONE, "1e900000000000000000".parse()?)?;
    assert!(matches!(huge.asin_at(16), Err(RealError::Arithmetic(_))));
    Ok(())
}
