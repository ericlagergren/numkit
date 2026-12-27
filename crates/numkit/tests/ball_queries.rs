//! Compare ball membership with integer distances and test scale extremes.
use numkit::{Ball, ConversionError, Fixed32, Scaled128, d32};

#[test]
fn exact_distances() -> Result<(), ConversionError> {
    for center in -15i32..=15 {
        for radius in 0..=12 {
            let x = Ball::new(
                Scaled128::new(center.into(), 1),
                Scaled128::new(radius.into(), 2),
            )?;
            for n in -20i32..=20 {
                let point = Scaled128::new((n * 77).into(), 3);
                assert_eq!(
                    x.contains(&point),
                    (n * 77 - center * 100).abs() <= radius * 10
                );
            }
        }
    }
    let min = Fixed32::<0>::MIN;
    let max = Fixed32::<0>::MAX;
    let x = Ball::new(min, max)?;
    assert!(x.contains(&min));
    assert!(x.contains(&Fixed32::from_raw(-1)));
    assert!(!x.contains(&Fixed32::ZERO));
    assert!(!x.contains(&max));
    Ok(())
}

#[test]
fn sparse_exponents_and_signs() -> Result<(), ConversionError> {
    let huge = Scaled128::new(1, i32::MIN);
    let tiny = Scaled128::new(1, i32::MAX);
    let x = Ball::new(huge, tiny)?;
    assert_eq!(x.relative_accuracy_digits(), Some(u64::from(u32::MAX)));
    assert!(x.contains(&huge));
    assert!(!x.contains(&tiny));
    let y = Ball::new(huge, huge)?;
    assert!(y.contains(&tiny));
    assert!(!y.contains(&Scaled128::new(-1, i32::MAX)));
    let z = Ball::new(-d32::ZERO, d32::ZERO)?;
    assert!(z.contains(&d32::ZERO));
    assert_eq!(z.relative_accuracy_digits(), None);
    assert!(!z.contains(&d32::INFINITY));
    assert!(!z.contains(&d32::NAN));
    let narrow = Ball::new(d32::ONE, d32::MIN_POSITIVE_SUBNORMAL)?;
    assert!(!narrow.contains(&d32::ONE.next_up()));
    assert!(narrow.try_interval()?.contains(d32::ONE.next_up()));
    Ok(())
}

#[test]
fn relative_orders() -> Result<(), ConversionError> {
    for (center, radius, orders) in [
        ("0", "0.1", Some(0)),
        ("-10.00", "0.1", Some(2)),
        ("9.999", "0.1000", Some(1)),
        ("10", "0.10001", Some(1)),
        ("1", "-0", None),
        ("1000", "10.000", Some(2)),
    ] {
        let x = Ball::new(center.parse::<d32>().unwrap(), radius.parse().unwrap())?;
        assert_eq!(x.relative_accuracy_digits(), orders);
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn promoted() -> Result<(), Box<dyn std::error::Error>> {
    use numkit::Decimal;
    let center: Decimal = format!("1{}1", "0".repeat(250)).parse()?;
    let ball = Ball::new(center.clone(), Decimal::ONE)?;
    assert!(ball.contains(&Decimal::new(1, -251)));
    assert_eq!(ball.relative_accuracy_digits(), Some(251));
    assert!(
        ball.interval_with(&mut numkit::Context::new(8)?)?
            .contains(center)
    );
    Ok(())
}
