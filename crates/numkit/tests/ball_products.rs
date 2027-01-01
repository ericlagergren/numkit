//! Exact rational references for direct decimal ball arithmetic.
#![cfg(all(feature = "apd", feature = "apr"))]

use numkit::{Ball, Context, ConversionError, Decimal, MAX_PRECISION, Rational, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;
type B = Ball<Decimal>;

fn point(x: Decimal) -> Result<B, ConversionError> {
    B::new(x, Decimal::ZERO)
}

// Form true endpoints of the stored numbers, independently of the
// outward-rounded endpoint path and of all context exponent limits.
fn bounds(x: &B) -> Result<[Rational; 2], ConversionError> {
    let m = x.center().to_rational()?;
    let r = x.radius().to_rational()?;
    Ok([&m - &r, m + r])
}

#[track_caller]
fn contains([lo, hi]: &[Rational; 2], value: Rational) {
    assert!(lo <= &value && &value <= hi, "{value} outside [{lo}, {hi}]");
}

#[test]
fn all_independent_corners() -> Test {
    let mut inputs = vec![
        point(Decimal::ZERO)?,
        point(Decimal::new(-12345, 4))?,
        B::new(Decimal::new(3, 2), Decimal::new(2, 1))?,
        B::new(Decimal::new(-999, 3), Decimal::new(1, 4))?,
        B::new(Decimal::from(3), Decimal::from(3))?,
        B::new(Decimal::new(-9, 1), Decimal::new(111, 2))?,
        B::new(Decimal::new(1, 6), Decimal::new(2, 7))?,
    ];
    inputs.push(B::new(
        format!("1.{}", "37".repeat(60)).parse()?,
        Decimal::new(1, 70),
    )?);
    let z = B::new(Decimal::new(-123, 2), Decimal::new(34, 5))?;
    let zs = bounds(&z)?;
    for precision in [1, 3, 8, 48] {
        let mut cx = Context::new(precision)?.with_rounding(Rounding::Down);
        for a in &inputs {
            let xs = bounds(a)?;
            let square = bounds(&a.square_direct(&mut cx)?)?;
            for x in &xs {
                contains(&square, x * x);
            }
            if a.contains(&Decimal::ZERO) {
                contains(&square, Rational::ZERO);
            }
            for b in &inputs {
                let ys = bounds(b)?;
                let sum = bounds(&a.add_direct(b, &mut cx)?)?;
                let difference = bounds(&a.sub_direct(b, &mut cx)?)?;
                let product = bounds(&a.mul_direct(b, &mut cx)?)?;
                let fused = bounds(&a.fma_direct(b, &z, &mut cx)?)?;
                for x in &xs {
                    for y in &ys {
                        contains(&sum, x + y);
                        contains(&difference, x - y);
                        contains(&product, x * y);
                        for w in &zs {
                            contains(&fused, x * y + w);
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn ties_carries_and_clamp() -> Test {
    let mut cx = Context::new(3)?
        .with_exponents(-4, 2)?
        .with_clamp(true)
        .with_rounding(Rounding::Floor);
    cx.traps = Status::INEXACT;
    let one = point(Decimal::ONE)?;
    for (value, expected) in [
        ("1.245", "1.24"),
        ("-1.255", "-1.26"),
        ("9.995", "10"),
        ("100.5", "100"),
        ("99.95", "100"),
    ] {
        let x: Decimal = value.parse()?;
        let product = point(x.clone())?.mul_direct(&one, &mut cx)?;
        assert_eq!(product.center(), &expected.parse::<Decimal>()?);
        assert!(product.contains(&x));
        assert!(product.radius() > &Decimal::ZERO);
        assert_eq!(cx.check(), Err(Status::INEXACT));
    }
    assert_eq!(cx.rounding, Rounding::Floor);
    assert_eq!(cx.traps, Status::INEXACT);
    // Previous inexact flags and additional zeros from clamping cannot
    // create uncertainty for an exactly representable result.
    let exact = point(Decimal::new(1, -2))?.mul_direct(&one, &mut cx)?;
    assert!(exact.is_singleton());
    assert_eq!(exact.center().exponent(), 0);
    assert!(cx.status().contains(Status::CLAMPED | Status::INEXACT));
    Ok(())
}

#[test]
fn underflow_in_the_nominal_value_and_each_radius_term() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let tiny = Decimal::new(1, 4);
    let x = point(tiny.clone())?;
    let tenth = point(Decimal::new(1, 1))?;
    let zero = x.mul_direct(&tenth, &mut cx)?;
    assert_eq!(zero.center(), &Decimal::ZERO);
    assert_eq!(zero.radius(), &tiny);
    assert!(zero.contains(&Decimal::new(1, 5)));
    assert!(cx.clear_status().contains(Status::UNDERFLOW));
    let r = B::new(Decimal::ZERO, tiny.clone())?;
    let linear = r.mul_direct(&tenth, &mut cx)?;
    assert_eq!(linear.radius(), &tiny);
    assert!(cx.clear_status().contains(Status::UNDERFLOW));
    let quadratic = r.mul_direct(&r, &mut cx)?;
    assert_eq!(quadratic.radius(), &tiny);
    assert!(cx.clear_status().contains(Status::UNDERFLOW));
    let square = r.square_direct(&mut cx)?;
    assert!(square.contains(&Decimal::ZERO));
    assert!(square.contains(&Decimal::new(1, 8)));
    let almost_normal = point(Decimal::new(995, 5))?.mul_direct(&point(Decimal::ONE)?, &mut cx)?;
    assert_eq!(almost_normal.center(), &Decimal::new(1, 2));
    assert_eq!(almost_normal.radius(), &tiny);
    Ok(())
}

#[test]
fn minimum_quantum_at_the_library_precision_limit() -> Test {
    let mut cx = Context::new(MAX_PRECISION)?;
    let tiny = Decimal::from_parts(false, 1_u8.into(), cx.etiny())?;
    let x = point(tiny.clone())?;
    let quarter = point(Decimal::new(25, 2))?;
    let result = x.mul_direct(&quarter, &mut cx)?;
    assert!(result.center().is_zero());
    assert_eq!(result.radius(), &tiny);
    assert!(cx.status().contains(Status::UNDERFLOW));
    Ok(())
}

#[test]
fn cancellation_and_overflow() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let x = point(Decimal::from(999))?;
    let two = point(Decimal::from(2))?;
    let z = point(Decimal::from(-1997))?;
    let answer = x.fma_direct(&two, &z, &mut cx)?;
    assert_eq!(answer, point(Decimal::ONE)?);
    assert_eq!(cx.clear_status(), Status::EMPTY);
    assert_eq!(x.sub_direct(&x, &mut cx)?, point(Decimal::ZERO)?);
    assert_eq!(x.mul_direct(&two, &mut cx), Err(ConversionError::Range));
    assert!(cx.clear_status().contains(Status::OVERFLOW));
    let wide = B::new(Decimal::ZERO, Decimal::from(999))?;
    for failure in [
        wide.add_direct(&wide, &mut cx),
        wide.mul_direct(&two, &mut cx),
        wide.fma_direct(&two, &x, &mut cx),
        wide.square_direct(&mut cx),
    ] {
        assert_eq!(failure, Err(ConversionError::Range));
    }
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn square_preserves_zero_and_avoids_full_square_overflow() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let x = B::new(Decimal::new(5, 1), Decimal::new(25, 1))?;
    let square = x.square_direct(&mut cx)?;
    assert_eq!(
        square.into_parts(),
        (Decimal::new(45, 1), Decimal::new(45, 1))
    );
    // The true upper endpoint is 1600. Both 800s fit the context.
    let y = B::new(Decimal::ZERO, Decimal::from(40))?;
    assert_eq!(
        y.square_direct(&mut cx)?.into_parts(),
        (Decimal::from(800), Decimal::from(800))
    );
    Ok(())
}

#[test]
fn tiny_spread_on_a_huge_center() -> Test {
    let x = B::new(Decimal::new(1, -200), Decimal::new(1, 200))?;
    let y = point(Decimal::from(2))?;
    let mut cx = Context::new(8)?;
    let direct = x.mul_direct(&y, &mut cx)?;
    let endpoint = x.mul_with(&y, &mut cx)?;
    assert_eq!(direct.radius(), &Decimal::new(2, 200));
    assert_eq!(direct.relative_accuracy_digits(), Some(400));
    assert!(direct.radius() < endpoint.radius());
    for v in bounds(&x)? {
        contains(&bounds(&direct)?, &v + &v);
    }
    Ok(())
}

#[test]
fn exact_context_rejects_storage_limit_in_center_or_radius() -> Test {
    let mut cx = Context::UNLIMITED;
    let huge: Decimal = "1e999999999999999".parse()?;
    let x = point(huge.clone())?;
    assert_eq!(
        x.add_direct(&point(Decimal::ONE)?, &mut cx),
        Err(ConversionError::Range)
    );
    assert!(cx.clear_status().contains(Status::INSUFFICIENT_STORAGE));
    let a = B::new(Decimal::ZERO, huge)?;
    let b = B::new(Decimal::ZERO, Decimal::ONE)?;
    assert_eq!(a.sub_direct(&b, &mut cx), Err(ConversionError::Range));
    assert!(cx.status().contains(Status::INSUFFICIENT_STORAGE));
    Ok(())
}
