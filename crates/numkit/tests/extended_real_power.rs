//! Real power images from an exact grid, poles and independent Arb bounds.
use core::fmt::Debug;

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, ConversionError, DecimalArithmetic, DecimalConvert,
    Decoration, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, ExtendedInterval as E, Fixed64, Rounding,
};
type Test = Result<(), Box<dyn std::error::Error>>;

// Sixteenths. All ordinary nonzero finite extrema lie in [1/16, 16].
const INF: i32 = 16384;
const BASE: [i32; 7] = [-INF, -16, 0, 4, 16, 64, INF];
const EXP: [i32; 7] = [-INF, -16, 0, 8, 16, 32, INF];

fn sets(grid: [i32; 7]) -> Vec<(i32, i32)> {
    let mut v = Vec::new();
    for a in grid.into_iter().filter(|&x| x != INF) {
        for b in grid.into_iter().filter(|&x| x >= a && x != -INF) {
            v.push((a, b));
        }
    }
    v
}

fn set<T: DecimalArithmetic + DecimalConvert>(a: i32, b: i32) -> Result<E<T>, ConversionError> {
    let number = |v: i32| {
        (v.abs() != INF)
            .then(|| {
                T::try_from_rounded(
                    &Fixed64::<4>::from_raw(i64::from(v) * 625),
                    Rounding::HalfEven,
                )
            })
            .transpose()
    };
    Ok(E::new(number(a)?, number(b)?))
}

fn grid<T: DecimalArithmetic + DecimalConvert + Debug>(
    mut power: impl FnMut(E<T>, E<T>) -> Result<E<T>, ConversionError>,
) -> Test {
    for (a, b) in sets(BASE) {
        for (c, d) in sets(EXP) {
            let x = set(a, b)?;
            let y = set(c, d)?;
            let mut cap = x.decoration().min(y.decoration());
            // Exhaust the grid of point pairs. For limiting points use
            // exponents outside the range of the ordinary finite images.
            let mut values = Vec::new();
            for u in BASE.into_iter().filter(|v| a <= *v && *v <= b) {
                for v in EXP.into_iter().filter(|v| c <= *v && *v <= d) {
                    if u < 0 || (u == 0 && v <= 0) {
                        cap = Decoration::Trv;
                    }
                    if u < 0 {
                        continue;
                    }
                    if u == 0 && v > 0 {
                        values.push(0);
                    }
                    if u == 0 && b == 0 {
                        continue;
                    }
                    let log2 = match u {
                        0 => -32, // limit from above
                        4 => -2,
                        16 => 0,
                        64 => 2,
                        _ => 32, // unbounded above
                    };
                    let k = log2 * v / 16;
                    values.push(if k < -4 {
                        0
                    } else if k > 4 {
                        INF
                    } else {
                        1 << (k + 4)
                    });
                }
            }
            values.sort_unstable();
            let expected = match (values.first(), values.last()) {
                (Some(&lo), Some(&hi)) => set(lo, hi)?.weaken(cap),
                _ => E::empty(),
            };
            assert_eq!(power(x, y)?, expected, "[{a},{b}]^[{c},{d}] in sixteenths");
        }
    }
    Ok(())
}

#[test]
fn directed_power_grid() -> Test {
    macro_rules! formats {
        ($($t:ty),+) => {$(grid(E::<$t>::try_pow)?;)+};
    }
    formats!(
        Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
    );
    Ok(())
}

#[test]
fn decorations_signs_and_limits() -> Test {
    let (z, o) = (Bid32::ZERO, Bid32::ONE);
    let zero = E::new(Some(-z), Some(z));
    let one = E::new(Some(o), Some(o));
    let left = E::new(None, Some(-o));
    let whole = E::entire();
    for x in [zero, one, left, whole, E::empty(), E::nai()] {
        assert_eq!(x.try_pow(E::nai())?, E::nai());
        assert_eq!(E::nai().try_pow(x)?, E::nai());
        if !x.is_nai() {
            assert_eq!(x.try_pow(E::empty())?, E::empty());
            assert_eq!(E::empty().try_pow(x)?, E::empty());
        }
    }
    assert_eq!(zero.try_pow(zero)?, E::empty());
    assert_eq!(zero.try_pow(one)?, zero);
    assert_eq!(left.try_pow(one)?, E::empty());
    assert_eq!(whole.try_pow(zero)?, one.weaken(Decoration::Trv));
    assert_eq!(one.try_pow(whole)?, one.weaken(Decoration::Dac));
    assert_eq!(
        one.weaken(Decoration::Def).try_pow(whole)?,
        one.weaken(Decoration::Def)
    );
    // Unbounded limits decide both extrema, despite a finite overflowing corner.
    let big = Bid32::MAX;
    let span = E::new(Some(z), Some(big));
    let both = E::new(Some(-big), Some(big));
    assert_eq!(
        span.try_pow(both)?,
        E::new(Some(z), None).weaken(Decoration::Trv)
    );
    assert_eq!(
        span.try_pow(E::new(Some(o), Some(big))),
        Err(ConversionError::Range)
    );
    let point = E::new(Some(big), Some(big));
    assert_eq!(
        point.try_pow(E::new(None, Some("-2".parse()?)))?.bounds(),
        Some((Some(z), Some(Bid32::MIN_POSITIVE_SUBNORMAL)))
    );
    Ok(())
}

#[cfg(feature = "alloc")]
mod decimal {
    use numkit::{Context, Decimal as D, DecimalOperand, Status};

    use super::{
        Bid32, Bid64, Bid96, Bid128, Bid256, ConversionError, Decoration, Dpd32, Dpd64, Dpd96,
        Dpd128, Dpd256, E, Rounding, Test, grid,
    };

    fn point(x: D) -> E<D> {
        E::new(Some(x.clone()), Some(x))
    }

    #[test]
    fn exact_grid_without_transcendental_budget() -> Test {
        let mut cx = Context::UNLIMITED;
        grid(|x: E<D>, y| x.pow_with(&y, &mut cx))?;
        assert!(cx.status().is_empty());
        assert_eq!(
            point(D::from(3)).pow_with(&point(D::new(15, 1)), &mut cx),
            Err(ConversionError::Range)
        );
        assert!(cx.status().contains(Status::INSUFFICIENT_STORAGE));
        Ok(())
    }

    #[test]
    fn arb_powers() -> Test {
        for line in include_str!("interval_powers.txt").lines() {
            let mut fields = line.split_whitespace();
            let [a, b, lo, hi] = [(); 4].map(|_| fields.next().unwrap_or_default());
            let (lo, hi) = (lo.parse::<D>()?, hi.parse::<D>()?);
            let base = point(a.parse()?);
            let exponent = point(b.parse()?);
            for p in [8, 34, 72] {
                let mut cx = Context::new(p)?;
                let y = base.pow_with(&exponent, &mut cx)?;
                assert!(
                    y.contains(lo.clone()) && y.contains(hi.clone()),
                    "{a}^{b} at {p}"
                );
            }
            macro_rules! formats {
                ($($t:ty),+) => {$({
                    let x=a.parse::<$t>()?;
                    let y=b.parse::<$t>()?;
                    let result=E::new(Some(x),Some(x)).try_pow(E::new(Some(y),Some(y)))?;
                    let Some((Some(l),Some(h)))=result.bounds() else {return Err("expected finite endpoints".into());};
                    assert!(*l.as_decimal() <= lo && *h.as_decimal() >= hi,"{a}^{b}");
                })+};
            }
            formats!(
                Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
            );
        }
        Ok(())
    }

    #[test]
    fn context_and_domains() -> Test {
        let mut cx = Context::new(4)?
            .with_exponents(-3, 3)?
            .with_rounding(Rounding::HalfFloor)
            .with_traps(Status::INEXACT);
        let z = point(D::ZERO);
        let ray = E::new(Some(D::ZERO), None);
        let whole = E::entire();
        assert_eq!(z.pow_with(&z, &mut cx)?, E::empty());
        assert_eq!(
            ray.pow_with(&whole, &mut cx)?,
            ray.clone().weaken(Decoration::Trv)
        );
        assert_eq!(E::<D>::nai().pow_with(&E::empty(), &mut cx)?, E::nai());
        assert!(cx.status().is_empty());
        let huge = point(D::from(1000));
        assert_eq!(
            huge.pow_with(&point(D::from(2)), &mut cx),
            Err(ConversionError::Range)
        );
        assert!(cx.status().contains(Status::OVERFLOW));
        let exponent = E::new(Some(D::new(-25, 1)), Some(D::new(15, 1))).weaken(Decoration::Def);
        let base = E::new(Some(D::new(25, 2)), Some(D::from(4)));
        let y = base.pow_with(&exponent, &mut cx)?;
        assert_eq!(y.decoration(), Decoration::Def);
        assert!(y.contains(D::new(3125, 5)) && y.contains(D::from(32)));
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert!(cx.status().contains(Status::OVERFLOW));
        assert_eq!(cx.rounding, Rounding::HalfFloor);
        Ok(())
    }

    #[test]
    fn clamp_constant_bounds() -> Test {
        let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
        for (base, exponent) in [(2, 0), (1, 2), (0, 2)] {
            let result = point(D::from(base)).pow_with(&point(D::from(exponent)), &mut cx)?;
            let (lo, hi) = result.into_bounds().ok_or("missing power bounds")?;
            assert_eq!(lo.ok_or("missing lower bound")?.exponent(), -2);
            assert_eq!(hi.ok_or("missing upper bound")?.exponent(), -2);
            assert_eq!(cx.clear_status(), Status::CLAMPED);
        }
        let ray = E::new(Some(D::ZERO), None);
        let result = ray.pow_with(&point(D::ONE), &mut cx)?;
        let (lo, hi) = result.into_bounds().ok_or("missing power bounds")?;
        assert_eq!(lo.ok_or("missing lower limit")?.exponent(), -2);
        assert_eq!(hi, None);
        assert_eq!(cx.status(), Status::CLAMPED);
        Ok(())
    }
}
