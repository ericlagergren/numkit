//! Validate compact square and square-root endpoints by rational squaring.
#![cfg(feature = "alloc")]

use numkit::{
    Ball, CompactBall as B, Context, ConversionError, Decimal as D, MAX_EXPONENT, Rational as Q,
    Rounding, Status,
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn ball(center: &str, radius: &str) -> Test<B> {
    Ok(B::new(center.parse()?, radius.parse()?)?)
}

fn bounds(x: &B) -> Test<[Q; 2]> {
    let m = x.center().to_rational()?;
    let r = x.radius().to_rational()?;
    Ok([&m - &r, m + r])
}

fn verify_root(x: &B, y: &B) -> Test {
    let [a, b] = bounds(x)?;
    let [l, h] = bounds(y)?;
    assert!(l <= Q::ZERO || &l * &l <= a, "{x:?} {y:?}");
    assert!(h >= Q::ZERO && &h * &h >= b, "{x:?} {y:?}");
    if a == Q::ZERO {
        assert_eq!(l, Q::ZERO);
    }
    assert!(y.radius().precision() <= 18);
    Ok(())
}

fn verify_square(x: &B, y: &B) -> Test {
    let [a, b] = bounds(x)?;
    let [l, h] = bounds(y)?;
    for z in [&a * &a, &b * &b] {
        assert!(l <= z && z <= h, "{x:?} {y:?}");
    }
    if a <= Q::ZERO && b >= Q::ZERO {
        assert_eq!(l, Q::ZERO);
    }
    assert!(y.radius().precision() <= 18);
    Ok(())
}

#[test]
fn narrow_broad_and_domain_edges() -> Test {
    for p in [1, 2, 4, 18, 70] {
        let mut cx = Context::new(p)?;
        for exponent in [-401, -2, 0, 37, 150] {
            for center in [-9, 0, 1, 4, 9, 32] {
                for (radius, gap) in [
                    (0, 0),
                    (1, 150),
                    (1, 3),
                    (1, 2),
                    (9, 2),
                    (1, 1),
                    (1, 0),
                    (4, 0),
                    (10, 0),
                ] {
                    let x = B::new(D::new(center, -exponent), D::new(radius, gap - exponent))?;
                    let sq = x.square_direct(&mut cx)?;
                    verify_square(&x, &sq)?;
                    if *x.center() >= x.radius() {
                        verify_root(&x, &x.sqrt_direct(&mut cx)?)?;
                    } else {
                        cx.clear_status();
                        assert_eq!(x.sqrt_direct(&mut cx), Err(ConversionError::Invalid));
                        assert_eq!(cx.status(), Status::INVALID_OPERATION);
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn compact_clearance_checks_fall_back_to_full_bounds() -> Test {
    for (x, cx) in [
        // A broad radicand.
        (ball("1.1", "1")?, Context::new(60)?),
        // Half a unit of the last place is broad relative to m at p=1.
        (ball("2", "0.00001")?, Context::new(1)?),
        // m=3.2 is exact. Only q/2=0.140625 triggers the full kernel.
        (ball("10.24", "0.9")?, Context::new(7)?),
        // A nonzero root rounds to zero.
        (
            ball("0.000001", "1e-10")?,
            Context::new(1)?.with_exponents(-1, 1)?,
        ),
    ] {
        let mut compact = cx.with_rounding(Rounding::Down).with_traps(Status::INEXACT);
        let mut reference = compact;
        let y = x.sqrt_direct(&mut compact)?;
        let full = Ball::from(x.clone()).sqrt_direct(&mut reference)?;
        assert_eq!(y, B::try_from(full)?);
        assert_eq!(compact.status(), reference.status());
        assert_eq!(compact.rounding, Rounding::Down);
        assert_eq!(compact.traps, Status::INEXACT);
        verify_root(&x, &y)?;
    }
    Ok(())
}

#[test]
fn compact_half_width_keeps_zero_exact() -> Test {
    let a = ball("1", "1")?;
    let b = ball("-1.234567890123456789123456789", "2")?;
    for clamp in [false, true] {
        let mut cx = Context::new(60)?.with_exponents(-2, 1)?.with_clamp(clamp);
        let root = a.sqrt_direct(&mut cx)?;
        let square = b.square_direct(&mut cx)?;
        for (x, y, full) in [
            (&a, &root, Ball::from(a.clone()).sqrt_direct(&mut cx)?),
            (&b, &square, Ball::from(b.clone()).square_direct(&mut cx)?),
        ] {
            assert!(y.center() > full.center(), "{x:?}");
            assert_eq!(y.center(), &y.radius());
            assert!(Ball::from(y.clone()).contains_ball(&full));
        }
        verify_root(&a, &root)?;
        verify_square(&b, &square)?;
    }
    Ok(())
}

#[test]
fn compact_half_width_must_fit_the_center_range() -> Test {
    // (|a|+3)²/2 is just below 10. Its upper compact bound is 10.
    let x = ball("1.472135954999579392818347337", "3")?;
    let mut cx = Context::new(34)?.with_exponents(-3, 0)?;
    let full = Ball::from(x.clone()).square_direct(&mut cx)?;
    assert!(full.center() < &D::from(10));
    cx.clear_status();
    assert_eq!(x.square_direct(&mut cx), Err(ConversionError::Range));
    assert!(cx.status().contains(Status::OVERFLOW));
    let mut wider = Context::new(34)?;
    let y = x.square_direct(&mut wider)?;
    assert_eq!(y, ball("10", "10")?);
    verify_square(&x, &y)?;
    Ok(())
}

#[test]
fn exact_centers_keep_thin_widths() -> Test {
    let mut cx = Context::new(70)?;
    for x in [
        ball("4", "1e-80")?,
        ball("0.01", "1e-120")?,
        ball("9e300", "1e-100")?,
    ] {
        let mut reference = cx;
        let full = Ball::from(x.clone()).sqrt_direct(&mut reference)?;
        let root = x.sqrt_direct(&mut cx)?;
        assert_eq!(cx.status(), Status::EMPTY);
        assert_eq!(root.center(), full.center());
        assert!(root.radius() >= *full.radius());
        assert!(root.radius() <= full.radius() * &"1.0000000000000001".parse::<D>()?);
        assert_eq!(x.square_direct(&mut cx)?, x.mul_direct(&x, &mut cx)?);
        verify_root(&x, &root)?;
    }
    Ok(())
}

#[test]
fn exact_mode_signed_zero_and_inherited_status() -> Test {
    let mut cx = Context::UNLIMITED;
    let z = ball("-0", "0")?;
    assert!(z.sqrt_direct(&mut cx)?.center().is_sign_negative());
    assert!(!z.square_direct(&mut cx)?.center().is_sign_negative());
    assert_eq!(ball("16", "0")?.sqrt_direct(&mut cx)?, ball("4", "0")?);
    let x = ball("4", "1e-40")?;
    verify_root(&x, &x.sqrt_direct(&mut cx)?)?;
    assert_eq!(cx.status(), Status::EMPTY);
    assert!(ball("2", "0")?.sqrt_direct(&mut cx).is_err());

    let mut cx = Context::new(3)?
        .with_rounding(Rounding::Ceiling)
        .with_traps(Status::INEXACT);
    assert_eq!(
        ball("2", "0")?.sqrt_direct(&mut cx)?,
        ball("1.41", "0.005")?
    );
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert_eq!(ball("4", "0")?.sqrt_direct(&mut cx)?, ball("2", "0")?);
    assert_eq!(cx.rounding, Rounding::Ceiling);
    assert_eq!(cx.traps, Status::INEXACT);
    Ok(())
}

#[test]
fn raw_radius_floor_and_sparse_centers() -> Test {
    let mut cx = Context::new(34)?;
    let quantum = D::from_parts(
        false,
        1u8.into(),
        -MAX_EXPONENT - Context::MAX_PRECISION as i64,
    )?;
    let x = B::new(D::from(4), quantum.clone())?;
    assert_eq!(x.sqrt_direct(&mut cx)?.radius(), quantum);
    let huge = ball("1e1000000000000", "1")?;
    let root = huge.sqrt_direct(&mut cx)?;
    assert_eq!(root.center(), &"1e500000000000".parse::<D>()?);
    assert!(root.radius() > "5e-500000000001".parse::<D>()?);
    assert!(root.radius() < "6e-500000000001".parse::<D>()?);
    Ok(())
}
