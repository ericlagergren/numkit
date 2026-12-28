//! Exact pointwise extrema of bounded and unbounded operands.
use core::{fmt::Debug, str::FromStr};

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, DecimalArithmetic, DecimalConvert, Decoration,
    DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, ExtendedInterval as E, Fixed32, Fixed64,
    Fixed96, Fixed128, Fixed256, Numeric, ParseError, Scaled96, Scaled128, Scaled256,
};

fn check<T>() -> Result<(), T::Err>
where
    T: DecimalArithmetic + DecimalConvert + FromStr + Debug,
{
    // Embed the infinite endpoints at -3 and 3, outside the finite grid.
    let set = |a: i32, b: i32| -> Result<_, T::Err> {
        Ok(E::new(
            (a != -3).then(|| a.to_string().parse::<T>()).transpose()?,
            (b != 3).then(|| b.to_string().parse::<T>()).transpose()?,
        ))
    };
    let mut sets = Vec::new();
    for a in -3..=2 {
        for b in a.max(-2)..=3 {
            sets.push((a, b, set(a, b)?));
        }
    }
    assert_eq!(sets.len(), 26);
    for &(a, b, ref x) in &sets {
        for &(c, d, ref y) in &sets {
            let cap = x.decoration().min(y.decoration());
            let min = set(a.min(c), b.min(d))?.weaken(cap);
            let max = set(a.max(c), b.max(d))?.weaken(cap);
            assert_eq!(x.clone().min(y.clone()), min);
            assert_eq!(x.clone().max(y.clone()), max);
            let weak = x.clone().weaken(Decoration::Def);
            assert_eq!(weak.clone().max(y.clone()), max.weaken(Decoration::Def));
            assert_eq!(y.clone().min(weak), min.weaken(Decoration::Def));
        }
    }
    for x in [E::nai(), E::empty()] {
        for y in [E::empty(), E::entire(), set(0, 0)?] {
            assert_eq!(x.clone().min(y.clone()), x);
            assert_eq!(x.clone().max(y.clone()), x);
            assert_eq!(y.clone().min(x.clone()), x);
            assert_eq!(y.max(x.clone()), x);
        }
    }
    Ok(())
}

#[test]
fn extrema_on_all_formats() -> Result<(), Box<dyn std::error::Error>> {
    macro_rules! formats {
        ($($t:ty),+) => {$(check::<$t>()?;)+};
    }
    formats!(
        Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
        Fixed32<0>, Fixed64<0>, Fixed96<0>, Fixed128<0>, Fixed256<0>, Numeric<8,0>,
        Scaled96, Scaled128, Scaled256, Compact64, DotNetDecimal
    );
    #[cfg(feature = "alloc")]
    check::<numkit::Decimal>()?;
    Ok(())
}

#[test]
fn opposite_zeros_and_equal_quanta() -> Result<(), ParseError> {
    let set = |x| E::new(Some(x), Some(x));
    let neg = set(-Bid64::ZERO);
    let pos = set(Bid64::ZERO);
    let bits = |x: E<Bid64>| x.bounds().and_then(|(a, _)| a).map(Bid64::to_bits);
    for (x, y) in [(neg, pos), (pos, neg)] {
        assert_eq!(bits(x.min(y)), bits(neg));
        assert_eq!(bits(x.max(y)), bits(pos));
    }
    let unit = set("1.00".parse()?);
    let one = set(Bid64::ONE);
    assert_eq!(bits(unit.max(one)), bits(unit));
    assert_eq!(bits(one.min(unit)), bits(one));
    Ok(())
}
