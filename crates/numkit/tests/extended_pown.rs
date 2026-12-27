//! Independent integer-power witnesses and domain limits.

use core::{fmt::Debug, str::FromStr};

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, Decoration, DotNetDecimal,
    Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, ExtendedInterval as E, Fixed32, Fixed64, Fixed96,
    Fixed128, Fixed256, IntervalEndpoint, Numeric, Scaled96, Scaled128, Scaled256,
};
type Test = Result<(), Box<dyn std::error::Error>>;

fn check<T: IntervalEndpoint + FromStr + Debug>() -> Test
where
    T::Err: std::error::Error + 'static,
{
    let minus: T = "-1".parse()?;
    let zero: T = "0".parse()?;
    let one: T = "1".parse()?;
    let origin = E::new(Some(zero), Some(zero));
    let unit = E::new(Some(one), Some(one));
    let span = E::new(Some(minus), Some(one));
    let ray = E::new(Some(one), None);
    let trv = Decoration::Trv;
    for n in [i32::MIN, -3, -1, 0, 1, 2, i32::MAX] {
        assert_eq!(E::<T>::empty().try_pown(n)?, E::empty());
        assert_eq!(E::<T>::nai().try_pown(n)?, E::nai());
        assert_eq!(unit.try_pown(n)?, unit);
    }
    assert_eq!(origin.try_pown(0)?, unit);
    assert_eq!(origin.try_pown(-2)?, E::empty());
    assert_eq!(span.try_pown(i32::MIN)?, ray.weaken(trv));
    assert_eq!(span.try_pown(i32::MIN + 1)?, E::entire().weaken(trv));
    assert_eq!(span.try_pown(i32::MAX)?, span);
    assert_eq!(span.try_pown(i32::MAX - 1)?, E::new(Some(zero), Some(one)));
    assert_eq!(ray.try_pown(0)?, unit.weaken(Decoration::Dac));
    assert_eq!(
        ray.try_pown(-7)?,
        E::new(Some(zero), Some(one)).weaken(Decoration::Dac)
    );
    let weak = E::new(None, Some(minus)).weaken(Decoration::Def);
    assert_eq!(weak.try_pown(3)?, weak);
    assert_eq!(weak.try_pown(4)?, ray.weaken(Decoration::Def));
    Ok(())
}

#[test]
fn all_formats() -> Test {
    macro_rules! formats {
        ($($t:ty),+) => {$(check::<$t>()?;)+};
    }
    formats!(
        Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
        Fixed32<0>, Fixed64<0>, Fixed96<0>, Fixed128<0>, Fixed256<0>, Numeric<8,0>,
        Scaled96, Scaled128, Scaled256, Compact64, DotNetDecimal
    );
    Ok(())
}

// A dyadic grid makes every finite extremum exact on this decimal grid.
// Evaluate every grid point in the input, adding the limits at zero and
// infinity. Sentinel values are outside every finite input and output.
const GRID: [i64; 9] = [i64::MIN, -4, -2, -1, 0, 1, 2, 4, i64::MAX];
const UNIT: i64 = 100_000_000;
type F = Fixed64<8>;

fn endpoint(x: i64) -> Option<F> {
    (x != i64::MIN && x != i64::MAX).then(|| F::from_raw(x))
}

fn reference(a: i64, b: i64, n: i32) -> E<F> {
    let mut lo = i64::MAX;
    let mut hi = i64::MIN;
    let mut add = |v| {
        lo = lo.min(v);
        hi = hi.max(v);
    };
    for x in GRID.into_iter().filter(|x| a <= *x && *x <= b) {
        if n == 0 {
            add(UNIT);
        } else if x == i64::MIN || x == i64::MAX {
            add(if n < 0 {
                0
            } else if n % 2 == 0 {
                i64::MAX
            } else {
                x
            });
        } else if n > 0 {
            add(UNIT * x.pow(n.unsigned_abs()));
        } else if x != 0 {
            add(UNIT / x.pow(n.unsigned_abs()));
        } else {
            if a < 0 {
                add(if n % 2 == 0 { i64::MAX } else { i64::MIN });
            }
            if b > 0 {
                add(i64::MAX);
            }
        }
    }
    if lo > hi {
        return E::empty();
    }
    let cap = if n < 0 && a <= 0 && b >= 0 {
        Decoration::Trv
    } else if a == i64::MIN || b == i64::MAX {
        Decoration::Dac
    } else {
        Decoration::Com
    };
    E::new(endpoint(lo), endpoint(hi)).weaken(cap)
}

#[test]
fn all_dyadic_limits() -> Test {
    for a in GRID.into_iter().filter(|&x| x != i64::MAX) {
        for b in GRID.into_iter().filter(|&x| x != i64::MIN && x >= a) {
            let input = |x| endpoint(x).map(|_| F::from_raw(x * UNIT));
            let x = E::new(input(a), input(b));
            assert_eq!(x.try_pown(-1)?, x.try_recip()?);
            assert_eq!(x.try_pown(2)?, x.try_square()?);
            for n in -4..=4 {
                assert_eq!(x.try_pown(n)?, reference(a, b, n), "{x:?} ^ {n}");
            }
        }
    }
    Ok(())
}

#[test]
fn only_selected_bounds_must_fit() -> Test {
    let big = Bid32::MAX;
    let small = Bid32::MIN_POSITIVE_SUBNORMAL;
    let zero = Bid32::ZERO;
    let ray = E::new(Some(zero), None);
    let span = E::new(Some(-small), Some(big));
    assert_eq!(span.try_pown(3), Err(ConversionError::Range));
    assert_eq!(span.try_pown(-2)?, ray.weaken(Decoration::Trv));
    assert_eq!(E::new(None, Some(big)).try_pown(2)?, ray);
    assert_eq!(
        E::new(Some(small), None).try_pown(-2),
        Err(ConversionError::Range)
    );
    let z = E::new(Some(-zero), Some(zero));
    assert_eq!(z.try_pown(-1)?, E::empty());
    assert_eq!(
        E::new(None, Some(-zero)).try_pown(-3)?,
        E::new(None, Some(zero)).weaken(Decoration::Trv)
    );
    type Coarse = Fixed32<-1>;
    assert_eq!(
        E::<Coarse>::entire().try_pown(0)?.bounds(),
        Some((Some(Coarse::ZERO), Some(Coarse::from_raw(1))))
    );
    assert!(E::<Numeric<2, 4>>::entire().try_pown(0).is_err());
    Ok(())
}

#[cfg(feature = "alloc")]
mod decimal {
    use numkit::{Context, Decimal as D, DecimalOperand, Rational, Rounding, Status};

    use super::{Bid32, ConversionError, Debug, Decoration, E, Test};

    fn enclosure<T: DecimalOperand + numkit::DecimalArithmetic + numkit::DecimalConvert + Debug>(
        y: E<T>,
        exact: &Rational,
    ) -> Test {
        let Some((Some(lo), Some(hi))) = y.as_bounds() else {
            return Err("expected a finite interval".into());
        };
        assert_eq!(y.decoration(), Decoration::Com);
        assert!(lo.as_decimal().to_rational()? <= *exact, "{y:?} vs {exact}");
        assert!(hi.as_decimal().to_rational()? >= *exact, "{y:?} vs {exact}");
        Ok(())
    }

    #[test]
    fn exact_rational_points() -> Test {
        for m in -50..=50 {
            if m == 0 {
                continue;
            }
            let x = D::new(m * 13, 2);
            let word: Bid32 = x.to_string().parse()?;
            let a = E::new(Some(x.clone()), Some(x.clone()));
            let b = E::new(Some(word), Some(word));
            for n in -11..=11 {
                let exact = x.to_rational()?.checked_powi(n)?;
                enclosure(b.try_pown(n)?, &exact)?;
                for digits in [1, 5, 20] {
                    let mut cx = Context::new(digits)?;
                    enclosure(a.powi_with(n, &mut cx)?, &exact)?;
                }
            }
        }
        Ok(())
    }

    #[test]
    fn context_and_clipping() -> Test {
        let mut cx = Context::new(3)?
            .with_exponents(-2, 2)?
            .with_rounding(Rounding::ZeroFiveUp)
            .with_traps(Status::INEXACT);
        let two = D::from(2);
        let zero = D::ZERO;
        let both = E::new(Some(-two.clone()), Some(D::new(1, 7)));
        assert_eq!(
            both.powi_with(-2, &mut cx)?,
            E::new(Some(D::new(25, 2)), None).weaken(Decoration::Trv)
        );
        assert_eq!(
            both.powi_with(-3, &mut cx)?,
            E::entire().weaken(Decoration::Trv)
        );
        assert!(cx.status().is_empty());
        let big = E::new(Some(D::from(1000)), None);
        assert_eq!(big.powi_with(3, &mut cx), Err(ConversionError::Range));
        assert!(cx.status().contains(Status::OVERFLOW));
        let left = E::new(None, Some(D::from(-3))).weaken(Decoration::Def);
        let y = left.powi_with(-3, &mut cx)?;
        assert_eq!(y.decoration(), Decoration::Def);
        assert!(y.contains(D::new(-37, 3)) && y.contains(zero.clone()));
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert!(
            cx.clear_status()
                .contains(Status::OVERFLOW | Status::INEXACT)
        );
        assert_eq!(cx.rounding, Rounding::ZeroFiveUp);
        let x = E::new(Some(D::new(9999, 1)), None);
        assert_eq!(x.powi_with(1, &mut cx)?, E::new(Some(D::from(999)), None));
        assert!(!cx.clear_status().contains(Status::OVERFLOW));
        for x in [E::<D>::nai(), E::empty()] {
            assert_eq!(x.powi_with(0, &mut cx)?, x);
        }
        let z = E::new(Some(zero.clone()), Some(zero));
        assert_eq!(z.powi_with(-1, &mut cx)?, E::empty());
        assert_eq!(z.powi_with(0, &mut cx)?, E::new(Some(D::ONE), Some(D::ONE)));
        assert!(cx.status().is_empty());
        Ok(())
    }

    #[test]
    fn clamp_constant_bounds() -> Test {
        let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
        let ray = E::new(Some(D::ZERO), None);
        let result = ray.powi_with(-2, &mut cx)?;
        let (lo, hi) = result.into_bounds().ok_or("missing power bounds")?;
        assert_eq!(lo.ok_or("missing lower limit")?.exponent(), -2);
        assert_eq!(hi, None);
        assert_eq!(cx.status(), Status::CLAMPED);
        Ok(())
    }
}
