//! Reverse absolute value checked by forward witnesses on a signed grid.

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, Decoration, DotNetDecimal,
    Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, ExtendedInterval, Fixed32, Fixed64, Fixed96, Fixed128,
    Fixed256, IntervalEndpoint, Numeric, Scaled96, Scaled128, Scaled256,
};

type Test = Result<(), ConversionError>;
type F = Fixed32<-1>;
type E = ExtendedInterval<F>;

// A coefficient of ±6 lies beyond every finite boundary on this grid.
// A negative scale ensures that the endpoint type cannot represent 1.
fn grid_interval(a: i32, b: i32) -> E {
    E::new(
        (a > -6).then(|| F::from_raw(a)),
        (b < 6).then(|| F::from_raw(b)),
    )
}

fn component(points: &[i32]) -> E {
    let (Some(&a), Some(&b)) = (points.first(), points.last()) else {
        return E::empty();
    };
    grid_interval(a, b).weaken(Decoration::Trv)
}

#[test]
fn forward_witnesses() -> Test {
    let mut sets = Vec::new();
    for a in -6i32..=5 {
        for b in a.max(-5)..=6 {
            sets.push(grid_interval(a, b));
        }
    }
    assert_eq!(sets.len(), 89);
    for &target in &sets {
        for &domain in &sets {
            let points: Vec<_> = (-6i32..=6)
                .filter(|&n| {
                    domain.contains(F::from_raw(n)) && target.contains(F::from_raw(n.abs()))
                })
                .collect();
            let mut groups = points.chunk_by(|&x, &y| y == x + 1);
            let (a, b) = target.try_abs_rev_to_pair_in(domain)?;
            assert_eq!(a, component(groups.next().unwrap_or_default()));
            assert_eq!(b, component(groups.next().unwrap_or_default()));
            assert!(groups.next().is_none());
            assert_eq!(target.try_abs_rev_in(domain)?, component(&points));
        }
    }
    Ok(())
}

fn extremes<T: IntervalEndpoint + core::fmt::Debug>(min: T, max: T) -> Test {
    let point = |x| ExtendedInterval::new(Some(x), Some(x));
    let target = point(max);
    let (a, b) = target.try_abs_rev_to_pair()?;
    let negative = max.try_neg()?;
    assert_eq!(a, point(negative).weaken(Decoration::Trv));
    assert_eq!(b, target.weaken(Decoration::Trv));
    assert_eq!(target.try_abs_rev()?, a.hull(b));
    let smallest = point(min);
    assert!(smallest.try_abs_rev()?.is_empty());
    let at_min = target.try_abs_rev_in(smallest)?;
    assert_eq!(at_min.is_empty(), min < negative);
    let whole = ExtendedInterval::new(Some(min), None);
    let valid = smallest.weaken(Decoration::Trv);
    assert_eq!(whole.try_abs_rev_in(smallest)?, valid);
    Ok(())
}

#[test]
fn all_endpoint_limits() -> Test {
    extremes(Bid32::MIN, Bid32::MAX)?;
    extremes(Bid64::MIN, Bid64::MAX)?;
    extremes(Bid96::MIN, Bid96::MAX)?;
    extremes(Bid128::MIN, Bid128::MAX)?;
    extremes(Bid256::MIN, Bid256::MAX)?;
    extremes(Dpd32::MIN, Dpd32::MAX)?;
    extremes(Dpd64::MIN, Dpd64::MAX)?;
    extremes(Dpd96::MIN, Dpd96::MAX)?;
    extremes(Dpd128::MIN, Dpd128::MAX)?;
    extremes(Dpd256::MIN, Dpd256::MAX)?;
    extremes(Fixed32::<-1>::MIN, Fixed32::<-1>::MAX)?;
    extremes(Fixed64::<2>::MIN, Fixed64::<2>::MAX)?;
    extremes(Fixed96::<2>::MIN, Fixed96::<2>::MAX)?;
    extremes(Fixed128::<2>::MIN, Fixed128::<2>::MAX)?;
    extremes(Fixed256::<2>::MIN, Fixed256::<2>::MAX)?;
    extremes(Numeric::<10, 2>::MIN, Numeric::<10, 2>::MAX)?;
    extremes(Compact64::MIN, Compact64::MAX)?;
    extremes(DotNetDecimal::MIN, DotNetDecimal::MAX)?;
    extremes(Scaled96::MIN, Scaled96::MAX)?;
    extremes(Scaled128::MIN, Scaled128::MAX)?;
    extremes(Scaled256::MIN, Scaled256::MAX)?;
    Ok(())
}

#[test]
fn preserve_runtime_scales() -> Test {
    let x = Compact64::new((1i128 << 55) - 1, i8::MAX.into())?;
    let target = ExtendedInterval::new(Some(x), Some(x));
    let (left, _) = target.try_abs_rev_to_pair()?;
    let (Some(a), Some(b)) = left.bounds().ok_or(ConversionError::Invalid)? else {
        return Err(ConversionError::Invalid);
    };
    assert_eq!(a.coefficient(), -x.coefficient());
    assert_eq!((a.scale(), b.scale()), (x.scale(), x.scale()));
    let x = Scaled128::new(i128::MAX, i32::MAX);
    let target = ExtendedInterval::new(Some(x), None);
    let (left, _) = target.try_abs_rev_to_pair()?;
    let (_, Some(b)) = left.bounds().ok_or(ConversionError::Invalid)? else {
        return Err(ConversionError::Invalid);
    };
    assert_eq!((b.coefficient(), b.scale()), (-i128::MAX, i32::MAX));
    Ok(())
}

#[test]
fn zero_signs_and_nai() -> Test {
    for v in [-Bid32::ZERO, Bid32::ZERO] {
        let y = ExtendedInterval::new(Some(v), Some(v));
        let (a, b) = y.try_abs_rev_to_pair()?;
        assert!(b.is_empty());
        let (Some(lo), Some(hi)) = a.bounds().ok_or(ConversionError::Invalid)? else {
            return Err(ConversionError::Invalid);
        };
        assert!(lo.is_zero() && lo.is_sign_negative());
        assert!(hi.is_zero() && !hi.is_sign_negative());
        let z = y.try_abs_rev_in(y)?;
        let (Some(lo), Some(hi)) = z.bounds().ok_or(ConversionError::Invalid)? else {
            return Err(ConversionError::Invalid);
        };
        assert_eq!(lo.is_sign_negative(), v.is_sign_negative());
        assert_eq!(hi.is_sign_negative(), v.is_sign_negative());
    }
    for (c, x) in [(E::nai(), E::empty()), (E::empty(), E::nai())] {
        let (a, b) = c.try_abs_rev_to_pair_in(x)?;
        assert!(a.is_nai() && b.is_nai());
        assert!(c.try_abs_rev_in(x)?.is_nai());
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn decimal_rounds_only_surviving_bounds() -> Result<(), Box<dyn std::error::Error>> {
    use numkit::{Context, Decimal as D, Rounding, Status};

    let mut cx = Context::new(2)?
        .with_exponents(-2, 2)?
        .with_rounding(Rounding::Down)
        .with_traps(Status::INEXACT);
    let point = |x: D| ExtendedInterval::new(Some(x.clone()), Some(x));
    let target = point(D::new(123, 2));
    let miss = point(D::new(12, 1));
    assert!(target.abs_rev_in_with(&miss, &mut cx)?.is_empty());
    let y = ExtendedInterval::new(Some(D::new(1, -80)), None);
    let whole = ExtendedInterval::entire().weaken(Decoration::Trv);
    assert_eq!(y.abs_rev_with(&mut cx)?, whole);
    assert!(cx.status().is_empty());
    let range = Err(ConversionError::Range);
    assert_eq!(y.abs_rev_to_pair_with(&mut cx), range);
    assert!(cx.status().contains(Status::OVERFLOW));

    let (a, b) = target.abs_rev_to_pair_in_with(&target, &mut cx)?;
    assert!(b.is_empty());
    let bounds = Some((Some(D::new(12, 1)), Some(D::new(13, 1))));
    assert_eq!(a.into_bounds(), bounds);
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert_eq!(cx.rounding, Rounding::Down);
    assert!(cx.status().contains(Status::ROUNDED | Status::OVERFLOW));

    let tiny = ExtendedInterval::new(Some(D::new(1, 80)), None);
    let (left, right) = tiny.abs_rev_to_pair_with(&mut cx)?;
    let a = ExtendedInterval::new(None, Some(-D::ZERO)).weaken(Decoration::Trv);
    let b = ExtendedInterval::new(Some(D::ZERO), None).weaken(Decoration::Trv);
    assert_eq!((left, right), (a, b));
    assert!(cx.status().contains(Status::UNDERFLOW));
    Ok(())
}

#[test]
fn shared_traits_preserve_exact_reverse_components() -> Test {
    fn reflect<T: numkit::Arithmetic + numkit::Convert>(
        interval: ExtendedInterval<T>,
    ) -> Result<(ExtendedInterval<T>, ExtendedInterval<T>), ConversionError> {
        interval.try_abs_rev_to_pair()
    }

    let n = Fixed32::<0>::from_raw;
    let interval = |a, b| ExtendedInterval::new(Some(n(a)), Some(n(b)));
    let reflected = reflect(interval(2, 3))?;
    assert_eq!(reflected, interval(4, 9).try_square_rev_to_pair()?);
    assert_eq!(reflected.0, interval(-3, -2).weaken(Decoration::Trv));
    assert_eq!(reflected.1, interval(2, 3).weaken(Decoration::Trv));
    Ok(())
}
