//! Compare binary Cartesian products with exact dyadic corners and endpoint bounds.
#![cfg(feature = "alloc")]

use numkit::{
    Ball, BigUint, Complex, ConversionError, FloatContext, Interval, Rounding, Status,
    binary::{Context, Float},
};

type Test = Result<(), Box<dyn std::error::Error>>;
type Axis = Ball<Float>;
type Rect = Complex<Axis>;

// Reference projection through intervals. Keep its flags even on error.
fn projected(z: &Rect, w: &Rect, cx: &mut Context) -> Result<Rect, ConversionError> {
    let mut work = cx.temporary()?;
    let mut project = || {
        let mut bounds = |x: &Axis| {
            if x.is_singleton() {
                Interval::singleton(x.center().clone())
            } else {
                x.interval_with(&mut work)
            }
        };
        let (a, b, c, d) = (
            bounds(&z.re)?,
            bounds(&z.im)?,
            bounds(&w.re)?,
            bounds(&w.im)?,
        );
        let re = a.mul_add_with(&c, &b.mul_with(&d, &mut work)?.try_neg()?, &mut work)?;
        let im = b.mul_add_with(&c, &a.mul_with(&d, &mut work)?, &mut work)?;
        Ok(Complex::new(
            Ball::from_interval_with(re, cx)?,
            Ball::from_interval_with(im, cx)?,
        ))
    };
    let result = project();
    cx.raise(work.status());
    result
}

fn axis(center: i32, r: u32, e: i64) -> Result<Axis, ConversionError> {
    Ball::new(
        Float::from(center),
        Float::from_parts(false, BigUint::from(r), e)?,
    )
}

// Each component is affine in one coordinate when the other three are
// fixed. Its extrema therefore occur among the sixteen independent corners.
fn corners(z: &Rect, w: &Rect, product: &Rect) {
    let mut exact = Context::UNLIMITED;
    let [a, b, c, d] = [&z.re, &z.im, &w.re, &w.im].map(|x| {
        [
            exact.sub(x.center(), x.radius()),
            exact.add(x.center(), x.radius()),
        ]
    });
    for x in &a {
        for y in &b {
            for u in &c {
                for v in &d {
                    let xu = exact.mul(x, u);
                    let yv = exact.mul(y, v);
                    let yu = exact.mul(y, u);
                    let xv = exact.mul(x, v);
                    let re = exact.sub(&xu, &yv);
                    let im = exact.add(&yu, &xv);
                    assert!(product.contains(&Complex::new(re, im)));
                }
            }
        }
    }
    assert!(exact.status().is_empty());
}

#[test]
fn small_radii_survive_endpoint_rounding() -> Test {
    for p in [8, 24, 53, 113, 257, 512] {
        let e = -(p as i64) - 8;
        for signs in 0..8 {
            let signed = |n: i32, bit| if signs & bit == 0 { n } else { -n };
            let z = Complex::new(axis(signed(3, 1), 2, e)?, axis(signed(5, 2), 1, e)?);
            let w = Complex::new(axis(signed(7, 4), 2, e)?, axis(-2, 1, e)?);
            let mut cx = Context::new(p)?
                .with_rounding(Rounding::Floor)
                .with_traps(Status::INEXACT);
            assert_eq!(cx.div(&Float::ONE, &Float::ZERO), Float::INFINITY);
            let mut reference = cx;
            let wide = projected(&z, &w, &mut reference)?;
            let got = z.mul_with(&w, &mut cx)?;
            corners(&z, &w, &got);
            assert!(wide.contains_box(&got));
            assert!(got.re.radius() < wide.re.radius());
            assert!(got.im.radius() < wide.im.radius());
            assert_eq!(cx.status(), reference.status());
            assert!(cx.status().contains(Status::DIVISION_BY_ZERO));
            assert_eq!(cx.check(), Err(Status::INEXACT));
            assert_eq!(cx.rounding, Rounding::Floor);
        }
    }
    Ok(())
}

#[test]
fn sparse_radii_and_exact_cancellation() -> Test {
    for e in [-60, -1_000_000, -numkit::MAX_EXPONENT / 3] {
        let z = Complex::new(axis(1, 1, e)?, axis(1, 1, e)?);
        let mut cx = Context::new(53)?;
        let wide = projected(&z, &z, &mut cx)?;
        let got = z.mul_with(&z, &mut cx)?;
        assert!(wide.contains_box(&got));
        assert_eq!(got.re.center(), &Float::ZERO);
        assert_eq!(got.im.center(), &Float::from(2));
        // Each product contributes 2r + r². Their sum is just above 4r.
        let upper = Float::from_parts(false, BigUint::from((1u64 << 52) + 1), e - 50)?;
        assert_eq!(got.re.radius(), &upper);
        assert_eq!(got.im.radius(), &upper);
        assert_eq!(cx.status(), Status::ROUNDED | Status::INEXACT);
    }
    Ok(())
}

#[test]
fn fallback_preserves_projection_and_flags() -> Test {
    let normal = Context::new(8)?;
    let narrow = normal.with_exponents(-4, 4)?;
    for (n, m, e, mut cx) in [
        (19, 31, -15, normal), // rounded center
        (1, 1, -16, narrow),   // subnormal radius
        (1, 1, -15, Context::UNLIMITED),
        (4097, 1, -20, normal), // operand exceeds working precision
        (24, 2, -15, narrow),   // overflow
    ] {
        let zero = axis(0, 0, 0)?;
        let z = Complex::new(axis(n, 1, e)?, zero.clone());
        let w = Complex::new(axis(m, 1, e)?, zero);
        let mut reference = cx;
        let want = projected(&z, &w, &mut reference);
        assert_eq!(z.mul_with(&w, &mut cx), want);
        assert_eq!(cx.status(), reference.status());
    }
    Ok(())
}

#[test]
fn shifted_centers_require_exact_inclusion() -> Test {
    let mut cx = Context::new(4)?;
    // The spread around the exact center gives 2 ± 9/8. It extends
    // below 1, the projected lower bound, despite its smaller radius.
    let z = Complex::new(axis(6, 0, 0)?, axis(-8, 1, -5)?);
    let w = Complex::new(axis(-5, 1, -4)?, axis(4, 1, -4)?);
    let wide = projected(&z, &w, &mut cx)?;
    let got = z.mul_with(&w, &mut cx)?;
    let crossing = axis(2, 9, -3)?;
    assert!(crossing.radius() < wide.re.radius() && !wide.re.contains_ball(&crossing));
    assert_eq!(got.re, wide.re);
    corners(&z, &w, &got);

    // Cancellation moves the real center from 1/512 to zero. Here
    // both ends of the new ball are inside the projected interval.
    let z = Complex::new(axis(-6, 3, -10)?, axis(-6, 0, 0)?);
    let w = Complex::new(axis(-5, 1, -9)?, axis(-5, 1, -12)?);
    let wide = projected(&z, &w, &mut cx)?;
    let got = z.mul_with(&w, &mut cx)?;
    assert_eq!(got.re, axis(0, 15, -9)?);
    assert_ne!(got.re.center(), wide.re.center());
    assert!(wide.contains_box(&got));
    corners(&z, &w, &got);
    Ok(())
}
