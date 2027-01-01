//! Single-variable powers and independent real exponents.

use numkit::{
    Ball, Bid32, Bid64, Bid96, Bid128, Bid256, ConversionError, Dpd32, Dpd64, Dpd96, Dpd128,
    Dpd256, Fixed64, Interval, dec,
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn integer_domains() -> Test {
    type F = Fixed64<3>;
    let point = |n: i64| F::from_raw(n * 1000);
    let range = |a, b| Interval::new(point(a), point(b));
    let x = range(-2, 3)?;
    assert_eq!(x.try_pown(0)?, range(1, 1)?);
    assert_eq!(x.try_pown(1)?, x);
    assert_eq!(x.try_pown(2)?, x.try_square()?);
    assert_eq!(x.try_pown(3)?, range(-8, 27)?);
    assert_eq!(x.try_pown(6)?, range(0, 729)?);
    assert_eq!(range(-3, -2)?.try_pown(3)?, range(-27, -8)?);
    assert_eq!(x.try_pown(-2), Err(ConversionError::DivisionByZero));
    assert_eq!(
        range(-2, 0)?.try_recip(),
        Err(ConversionError::DivisionByZero)
    );
    assert_eq!(range(-1, -1)?.try_pown(i32::MIN)?, range(1, 1)?);
    assert_eq!(
        range(-4, -2)?.try_pown(-2)?.bounds(),
        (F::from_raw(62), F::from_raw(250))
    );
    assert_eq!(
        range(3, 3)?.try_recip()?.bounds(),
        (F::from_raw(333), F::from_raw(334))
    );
    assert_eq!(range(0, 0)?.try_pown(0)?, range(1, 1)?);
    // The destination cannot enclose one. A zero divisor still takes precedence.
    let tiny = Interval::singleton(numkit::Numeric::<2, 4>::ZERO)?;
    assert_eq!(tiny.try_recip(), Err(ConversionError::DivisionByZero));
    assert_eq!(tiny.try_pown(-1), Err(ConversionError::DivisionByZero));
    let b = Ball::new(point(-1), point(2))?;
    assert!(b.try_powi(5)?.try_interval()?.encloses(range(-243, 1)?));
    assert_eq!(b.try_powi(-3), Err(ConversionError::DivisionByZero));
    Ok(())
}

#[test]
fn real_exponents() -> Test {
    let base = Interval::new(dec!(0.5 as Bid64), dec!(4 as Bid64))?;
    let power = Interval::new(dec!(-2 as Bid64), dec!(1.5 as Bid64))?;
    let image = base.try_pow(power)?;
    assert!(image.encloses(Interval::new(dec!(0.0625 as Bid64), dec!(8 as Bid64))?));
    assert!(image.lower() > dec!(0.06249 as Bid64) && image.upper() < dec!(8.001 as Bid64));
    let ball = Ball::try_from_interval(base)?.try_pow(Ball::try_from_interval(power)?)?;
    assert!(ball.try_interval()?.encloses(image));
    assert_eq!(power.try_pow(base), Err(ConversionError::Invalid));
    assert_eq!(
        Interval::singleton(Bid64::ZERO)?.try_pow(power),
        Err(ConversionError::Invalid)
    );
    Ok(())
}

#[test]
fn all_float_widths() -> Test {
    macro_rules! check {
        ($($ty:ident),+) => {$({
            let one = $ty::ONE;
            let x = Interval::new(-one, one)?;
            assert_eq!(x.try_pown(7)?, x.try_powi(7)?);
            assert_eq!(x.try_pown(8)?, Interval::new($ty::ZERO, one)?);
            let ball = Ball::new(one, $ty::ZERO)?;
            assert_eq!(ball.try_pow(ball)?, ball);
            assert!(Interval::singleton($ty::MAX)?.try_pown(2).is_err());
        })+};
    }
    check!(
        Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
    );
    Ok(())
}

#[cfg(all(feature = "apd", feature = "apr"))]
#[test]
fn context_and_enclosure() -> Test {
    use numkit::{Context, Decimal, Rounding, Status};
    let mut cx = Context::new(5)?.with_rounding(Rounding::HalfFloor);
    cx.raise(Status::CLAMPED);
    let x = Interval::new(Decimal::from(-3), Decimal::from(2))?;
    assert_eq!(
        x.powi_with(3, &mut cx)?,
        Interval::new(Decimal::from(-27), Decimal::from(8))?
    );
    assert_eq!(
        x.powi_with(4, &mut cx)?,
        Interval::new(Decimal::ZERO, Decimal::from(81))?
    );
    assert_eq!(
        x.powi_with(-1, &mut cx),
        Err(ConversionError::DivisionByZero)
    );
    assert_eq!(x.pow_with(&x, &mut cx), Err(ConversionError::Invalid));
    let y = Interval::singleton(Decimal::from(3))?;
    let result = y.powi_with(-5, &mut cx)?;
    let ball = Ball::from_interval_with(y, &mut cx)?.powi_with(-5, &mut cx)?;
    assert!(ball.interval_with(&mut cx)?.encloses(result.clone()));
    let bounds = result.into_bounds();
    let exact = numkit::Rational::ONE.checked_div(&Decimal::from(243).to_rational()?)?;
    assert!(bounds.0.to_rational()? <= exact && exact <= bounds.1.to_rational()?);
    assert!(cx.status().contains(Status::CLAMPED | Status::INEXACT));
    assert_eq!(cx.rounding, Rounding::HalfFloor);
    Ok(())
}

#[cfg(feature = "apd")]
#[test]
fn arb_powers() -> Test {
    use numkit::{Context, Decimal};
    for line in include_str!("interval_powers.txt").lines() {
        let mut iter = line.split_whitespace();
        let (b, e) = (iter.next().unwrap(), iter.next().unwrap());
        let lo: Decimal = iter.next().unwrap().parse()?;
        let hi: Decimal = iter.next().unwrap().parse()?;
        for digits in [8, 34, 72] {
            let mut cx = Context::new(digits)?;
            let base = Ball::new(b.parse::<Decimal>()?, Decimal::ZERO)?;
            let power = Ball::new(e.parse::<Decimal>()?, Decimal::ZERO)?;
            let out = base.pow_with(&power, &mut cx)?;
            assert!(
                out.contains(&lo) && out.contains(&hi),
                "{b}^{e} at {digits} digits"
            );
        }
        macro_rules! check {
            ($($ty:ident),+) => {$({
                let base = Interval::singleton(b.parse::<$ty>()?)?;
                let power = Interval::singleton(e.parse::<$ty>()?)?;
                let (a, z) = base.try_pow(power)?.bounds();
                assert!(Decimal::from(a) <= lo && Decimal::from(z) >= hi, "{b}^{e}");
            })+};
        }
        check!(
            Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
        );
    }
    Ok(())
}
