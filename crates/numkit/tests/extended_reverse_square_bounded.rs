//! Exact domain comparisons before directed square roots on bounded endpoints.

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, Decoration, DotNetDecimal,
    Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, ExtendedInterval, Fixed32, Fixed64, Fixed96, Fixed128,
    Fixed256, IntervalEndpoint, Numeric, Scaled96, Scaled128, Scaled256,
};

type Test = Result<(), ConversionError>;
type F = Fixed32<0>;
type E = ExtendedInterval<F>;

// A coefficient of ±6 lies beyond every finite boundary on this grid.
// Every finite square root in this grid is an integer.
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
    let ends = [-9, -4, -1, 0, 1, 4, 9];
    let mut targets = Vec::new();
    for a in ends.map(Some).into_iter().chain([None]) {
        for b in ends.map(Some).into_iter().chain([None]) {
            if !matches!((a, b), (Some(x), Some(y)) if x > y) {
                targets.push(E::new(a.map(F::from_raw), b.map(F::from_raw)));
            }
        }
    }
    assert_eq!(targets.len() * sets.len(), 3827);
    for target in targets {
        for &domain in &sets {
            let points: Vec<_> = (-6i32..=6)
                .filter(|&n| {
                    domain.contains(F::from_raw(n)) && target.contains(F::from_raw(n * n))
                })
                .collect();
            let mut groups = points.chunk_by(|&x, &y| y == x + 1);
            let (a, b) = target.try_square_rev_to_pair_in(domain)?;
            assert_eq!(a, component(groups.next().unwrap_or_default()));
            assert_eq!(b, component(groups.next().unwrap_or_default()));
            assert!(groups.next().is_none());
            assert_eq!(target.try_square_rev_in(domain)?, component(&points));
        }
    }
    Ok(())
}

fn check<T: IntervalEndpoint + core::str::FromStr + core::fmt::Debug>() -> Test {
    let point = |s: &str| -> Result<_, ConversionError> {
        let x = s.parse::<T>().map_err(|_| ConversionError::Invalid)?;
        Ok(ExtendedInterval::new(Some(x), Some(x)))
    };
    let target = point("2")?;
    let (a, b) = target.try_square_rev_to_pair()?;
    assert_eq!(target.try_square_rev()?, a.hull(b));
    for side in [a, b] {
        let (Some(lo), Some(hi)) = side.bounds().ok_or(ConversionError::Invalid)? else {
            return Err(ConversionError::Invalid);
        };
        assert!(lo < hi);
        for v in [lo, hi] {
            let x = ExtendedInterval::new(Some(v), Some(v));
            assert!(target.try_square_rev_in(x)?.is_empty());
        }
        let result = target.try_square_rev_to_pair_in(side)?;
        assert_eq!(result, (side, ExtendedInterval::empty()));
    }
    let squares = target.hull(point("4")?);
    for x in [point("-2")?, point("-1.5")?, point("1.5")?, point("2")?] {
        assert_eq!(squares.try_square_rev_in(x)?, x.weaken(Decoration::Trv));
    }
    Ok(())
}

#[test]
fn reject_spurious_rounded_solutions_in_all_formats() -> Test {
    check::<Bid32>()?;
    check::<Bid64>()?;
    check::<Bid96>()?;
    check::<Bid128>()?;
    check::<Bid256>()?;
    check::<Dpd32>()?;
    check::<Dpd64>()?;
    check::<Dpd96>()?;
    check::<Dpd128>()?;
    check::<Dpd256>()?;
    check::<Fixed32<2>>()?;
    check::<Fixed64<2>>()?;
    check::<Fixed96<2>>()?;
    check::<Fixed128<2>>()?;
    check::<Fixed256<2>>()?;
    check::<Numeric<10, 2>>()?;
    check::<Compact64>()?;
    check::<DotNetDecimal>()?;
    check::<Scaled96>()?;
    check::<Scaled128>()?;
    check::<Scaled256>()?;
    Ok(())
}

#[test]
fn full_precision_cancellation() -> Result<(), Box<dyn std::error::Error>> {
    // x² = 1 + 2×10⁻⁷⁵ + 10⁻¹⁵⁰. Rounding x² to the endpoint
    // scale before comparing would lose the only differing digit.
    let x: Fixed256<75> = format!("1.{}1", "0".repeat(74)).parse()?;
    let y: Fixed256<75> = format!("1.{}2", "0".repeat(74)).parse()?;
    let z: Fixed256<75> = format!("1.{}3", "0".repeat(74)).parse()?;
    let point = |v| ExtendedInterval::new(Some(v), Some(v));
    let between = point(y).hull(point(z));
    for d in [point(x), point(-x)] {
        assert!(point(y).try_square_rev_in(d)?.is_empty());
        assert!(point(z).try_square_rev_in(d)?.is_empty());
        assert_eq!(between.try_square_rev_in(d)?, d.weaken(Decoration::Trv));
    }
    Ok(())
}

#[test]
fn extreme_runtime_scales_and_asymmetric_minimum() -> Test {
    let point = |v| ExtendedInterval::new(Some(v), Some(v));
    let min = [0, 0, 0, 1 << 63];
    let tiny = Scaled256::new(min, i32::MAX);
    let huge = Scaled256::MAX;
    assert!(point(huge).try_square_rev_in(point(tiny))?.is_empty());
    let small = Scaled256::from_i128(1, i32::MAX);
    for x in [Scaled256::MIN, huge] {
        assert!(point(small).try_square_rev_in(point(x))?.is_empty());
    }
    // (−2²⁵⁵)² = 2⁵¹⁰ lies strictly between 3×10¹⁵³ and 4×10¹⁵³.
    // Compare two 154-digit magnitudes without negating the minimum.
    let d = point(Scaled256::new(min, 0));
    let a = point(Scaled256::from_i128(3, -153));
    let b = point(Scaled256::from_i128(4, -153));
    assert!(a.try_square_rev_in(d)?.is_empty());
    assert!(b.try_square_rev_in(d)?.is_empty());
    assert_eq!(a.hull(b).try_square_rev_in(d)?, d.weaken(Decoration::Trv));
    Ok(())
}

#[test]
fn touching_components_and_selected_range_errors() -> Test {
    let c = Fixed32::<-1>::from_raw;
    let target = ExtendedInterval::new(Some(c(1)), None);
    let (a, b) = target.try_square_rev_to_pair()?;
    assert_eq!(a.bounds(), Some((None, Some(c(0)))));
    assert_eq!(b.bounds(), Some((Some(c(0)), None)));
    let z = ExtendedInterval::new(Some(c(0)), Some(c(0)));
    assert!(target.try_square_rev_in(z)?.is_empty());

    let x = Fixed32::<12>::MAX;
    let ray = ExtendedInterval::new(Some(x), None);
    let whole = ExtendedInterval::entire().weaken(Decoration::Trv);
    assert_eq!(ray.try_square_rev()?, whole);
    let point = ExtendedInterval::new(Some(x), Some(x));
    assert!(ray.try_square_rev_in(point)?.is_empty());
    let range = Err(ConversionError::Range);
    assert_eq!(ray.try_square_rev_to_pair(), range);
    Ok(())
}

#[test]
fn signed_zero_and_nai() -> Test {
    for t in [Bid32::ZERO, -Bid32::ZERO] {
        let y = ExtendedInterval::new(Some(t), Some(t));
        let z = y.try_square_rev()?;
        let (Some(a), Some(b)) = z.bounds().ok_or(ConversionError::Invalid)? else {
            return Err(ConversionError::Invalid);
        };
        assert!(a.is_zero() && a.is_sign_negative());
        assert!(b.is_zero() && !b.is_sign_negative());
    }
    for (c, x) in [(E::nai(), E::empty()), (E::empty(), E::nai())] {
        let (a, b) = c.try_square_rev_to_pair_in(x)?;
        assert!(a.is_nai() && b.is_nai());
        assert!(c.try_square_rev_in(x)?.is_nai());
    }
    Ok(())
}
