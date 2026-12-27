//! All endpoint patterns, including singleton ties and unbounded sides.

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, DecimalArithmetic,
    DecimalConvert, Decoration, DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
    ExtendedInterval as E, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Interval, Numeric,
    Overlap as O, Rounding, Scaled96, Scaled128, Scaled256,
};

type Bounds = Option<(i32, i32)>;

// Check the mutually exclusive definitions directly on ordered integers.
// Sentinel endpoints −4 and 4 stand for the two missing bounds.
fn reference(x: Bounds, y: Bounds) -> Option<O> {
    let (a, b, c, d) = match (x, y) {
        (None, None) => return Some(O::BothEmpty),
        (None, _) => return Some(O::FirstEmpty),
        (_, None) => return Some(O::SecondEmpty),
        (Some((a, b)), Some((c, d))) => (a, b, c, d),
    };
    let matches = [
        (b < c, O::Before),
        (a < b && b == c && c < d, O::Meets),
        (a < c && c < b && b < d, O::Overlaps),
        (a == c && b < d, O::Starts),
        (c < a && b < d, O::ContainedBy),
        (c < a && b == d, O::Finishes),
        (a == c && b == d, O::Equals),
        (a < c && b == d, O::FinishedBy),
        (a < c && d < b, O::Contains),
        (a == c && d < b, O::StartedBy),
        (c < a && a < d && d < b, O::OverlappedBy),
        (c < d && d == a && a < b, O::MetBy),
        (d < a, O::After),
    ];
    let mut states = matches
        .iter()
        .filter_map(|&(ok, state)| ok.then_some(state));
    let state = states.next();
    assert!(state.is_some(), "unclassified {x:?} {y:?}");
    assert_eq!(states.next(), None);
    state
}

fn grid<T: DecimalArithmetic + DecimalConvert>() -> Result<(), ConversionError> {
    let mut sets = vec![(None, E::<T>::empty(), None)];
    let n = |x| T::try_from_rounded(&Fixed32::<0>::from_raw(x), Rounding::HalfEven);
    for a in -4..=3 {
        for b in a.max(-3)..=4 {
            let lo = if a == -4 { None } else { Some(n(a)?) };
            let hi = if b == 4 { None } else { Some(n(b)?) };
            let finite = lo
                .clone()
                .zip(hi.clone())
                .map(|(x, y)| Interval::new(x, y))
                .transpose()?;
            sets.push((Some((a, b)), E::new(lo, hi), finite));
        }
    }
    assert_eq!(sets.len(), 44);
    let mut seen = std::collections::HashSet::new();
    for (x, first, a) in &sets {
        assert_eq!(first.overlap(&E::nai()), None);
        assert_eq!(E::nai().overlap(first), None);
        for (y, second, b) in &sets {
            let want = reference(*x, *y).ok_or(ConversionError::Invalid)?;
            seen.insert(want);
            assert_eq!(first.overlap(second), Some(want));
            assert_eq!(second.overlap(first), Some(want.reverse()));
            assert_eq!(want.reverse().reverse(), want);
            assert_eq!(
                first
                    .clone()
                    .weaken(Decoration::Trv)
                    .overlap(&second.clone().weaken(Decoration::Def)),
                Some(want)
            );
            if let (Some(a), Some(b)) = (a, b) {
                assert_eq!(a.overlap(b), want);
                assert_eq!(b.overlap(a), want.reverse());
            }
        }
    }
    assert_eq!(seen.len(), 16);
    assert_eq!(E::<T>::nai().overlap(&E::nai()), None);
    Ok(())
}

#[test]
fn all_bounded_formats() -> Result<(), ConversionError> {
    grid::<Bid32>()?;
    grid::<Bid64>()?;
    grid::<Bid96>()?;
    grid::<Bid128>()?;
    grid::<Bid256>()?;
    grid::<Dpd32>()?;
    grid::<Dpd64>()?;
    grid::<Dpd96>()?;
    grid::<Dpd128>()?;
    grid::<Dpd256>()?;
    grid::<Fixed32<2>>()?;
    grid::<Fixed64<4>>()?;
    grid::<Fixed96<9>>()?;
    grid::<Fixed128<20>>()?;
    grid::<Fixed256<40>>()?;
    grid::<Numeric<9, 4>>()?;
    grid::<Scaled96>()?;
    grid::<Scaled128>()?;
    grid::<Scaled256>()?;
    grid::<Compact64>()?;
    grid::<DotNetDecimal>()
}

#[test]
fn zeros_quanta_and_invalid_inputs() -> Result<(), Box<dyn std::error::Error>> {
    let a: Interval<Bid32> = "[-0.00, 2]".parse()?;
    let b: Interval<Bid32> = "[0, 2.000]".parse()?;
    assert_eq!(a.overlap(&b), O::Equals);
    let point = Interval::singleton(-Bid32::ZERO)?;
    assert_eq!(point.overlap(&b), O::Starts);
    let end = Interval::new(-Bid32::ONE, Bid32::ZERO)?;
    assert_eq!(point.overlap(&end), O::Finishes);
    assert_eq!(end.overlap(&b), O::Meets);
    for invalid in [
        E::new(Some(Bid32::ONE), Some(Bid32::ZERO)),
        E::new(Some(Bid32::NAN), None),
        E::new(None, Some(Bid32::INFINITY)),
        E::entire().weaken(Decoration::Ill),
    ] {
        assert_eq!(invalid.overlap(&E::from(a)), None);
        assert_eq!(E::empty().overlap(&invalid), None);
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn decimal_without_context() -> Result<(), Box<dyn std::error::Error>> {
    use numkit::Decimal;
    grid::<Decimal>()?;
    let x: Interval<Decimal> = "[-0, 1e999999999999999999]".parse()?;
    let y: Interval<Decimal> =
        "[1e-999999999999999999, 1.000000000000000000000000000000000000000000000000000001]"
            .parse()?;
    assert_eq!(x.overlap(&y), O::Contains);
    let ray = E::new(Some(Decimal::ZERO), None);
    assert_eq!(ray.overlap(&E::from(x)), Some(O::StartedBy));
    assert_eq!(ray.overlap(&E::from(y)), Some(O::Contains));
    Ok(())
}
