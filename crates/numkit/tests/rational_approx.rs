//! Exact searches with open bounds and arbitrary denominator limits.

use core::ops::Bound::{Excluded, Included, Unbounded};

#[cfg(feature = "alloc")]
use numkit::{BigInt, BigUint, Rational};
use numkit::{
    ConversionError::{self, Invalid, Range},
    Fixed256, Rational32 as R, Rational256,
};

#[test]
fn exhaustive_intervals() -> Result<(), ConversionError> {
    // Enumerate rational candidates by denominator and then magnitude.
    // The mediant guarantees a candidate by denominator 6 + 8.
    for a in -12..=12 {
        for b in -16..=16 {
            let x = R::new(a, 6)?;
            let y = R::new(b, 8)?;
            for lo in [Included(x), Excluded(x)] {
                for hi in [Included(y), Excluded(y)] {
                    let open_lo = i32::from(matches!(lo, Excluded(_)));
                    let open_hi = i32::from(matches!(hi, Excluded(_)));
                    let mut expected = Err(Invalid);
                    'search: for q in 1..=14 {
                        for n in 0..=2 * q {
                            for p in [n, -n] {
                                if a * q + open_lo <= 6 * p && 8 * p <= b * q - open_hi {
                                    expected = R::new(p, q as u32);
                                    break 'search;
                                }
                            }
                        }
                    }
                    assert_eq!(
                        R::simplest_between_bounds(lo, hi),
                        expected,
                        "{lo:?}..{hi:?}"
                    );
                    #[cfg(feature = "alloc")]
                    {
                        let (lo, hi) = (lo.map(Rational::from), hi.map(Rational::from));
                        assert_eq!(
                            Rational::simplest_between_bounds(lo.as_ref(), hi.as_ref()),
                            expected.map(Rational::from),
                            "{lo:?}..{hi:?}"
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn endpoint_limits() -> Result<(), ConversionError> {
    const HALF: Result<R, ConversionError> =
        R::simplest_between_bounds(Excluded(R::ZERO), Excluded(R::ONE));
    assert_eq!(HALF?, R::new(1, 2)?);
    assert_eq!(
        R::simplest_between_bounds(Unbounded, Included(R::ONE)),
        Err(Invalid)
    );
    let x = R::new(1, u32::MAX)?;
    assert_eq!(
        R::simplest_between_bounds(Excluded(R::ZERO), Included(x))?,
        x
    );
    assert_eq!(
        R::simplest_between_bounds(Excluded(R::ZERO), Excluded(x)),
        Err(Range)
    );
    let x = Rational256::new(Fixed256::from_i128(1), [u64::MAX; 4])?;
    assert_eq!(
        Rational256::simplest_between_bounds(Excluded(Rational256::ZERO), Included(x))?,
        x
    );
    assert_eq!(
        Rational256::simplest_between_bounds(Excluded(Rational256::ZERO), Excluded(x)),
        Err(Range)
    );
    #[cfg(feature = "alloc")]
    {
        let x = Rational::from(x);
        let y = Rational::simplest_between_bounds(Excluded(&Rational::ZERO), Excluded(&x))?;
        assert_eq!(
            y,
            Rational::from_ratio(1.into(), BigUint::from(1u8) << 256usize)?
        );
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn exhaustive_caps() -> Result<(), ConversionError> {
    use numkit::RationalRounding::{Ceiling, Floor, Nearest};
    for n in -12i32..=12 {
        for d in 1..=11 {
            let x = Rational::new(n.into(), d as u128)?;
            for cap in 1..=8 {
                for mode in [Nearest, Floor, Ceiling] {
                    let mut best = None;
                    for q in 1..=cap {
                        let floor = (n * q).div_euclid(d);
                        for p in [floor, floor + 1] {
                            let delta = p * d - n * q;
                            if (mode == Ceiling && delta < 0) || (mode == Floor && delta > 0) {
                                continue;
                            }
                            if best.is_none_or(|(r, s, e)| (delta.abs() * s, q, p) < (e * q, s, r))
                            {
                                best = Some((p, q, delta.abs()));
                            }
                        }
                    }
                    let (p, q, _) = best.ok_or(Invalid)?;
                    let expected = Rational::new(p.into(), q as u128)?;
                    let max = BigUint::from(cap as u32);
                    let y = x.limit_denominator_big_round(max.clone(), mode)?;
                    assert_eq!(y, expected, "{n}/{d}, cap {cap}, {mode:?}");
                    if mode == Nearest {
                        assert_eq!(x.limit_denominator_big(max)?, expected);
                        assert_eq!(x.limit_denominator(cap as u64)?, expected);
                    }
                }
            }
        }
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn large_caps() -> Result<(), ConversionError> {
    assert_eq!(
        Rational::ONE.limit_denominator_big(BigUint::ZERO),
        Err(Invalid)
    );
    for bits in [64usize, 128, 256, 1024] {
        let max = (BigUint::from(1u8) << bits) - 1u8;
        for sign in [-1, 1] {
            let x = Rational::from_ratio(BigInt::from(sign), &max + 1u8)?;
            let expected = Rational::from_ratio(BigInt::from(sign), max.clone())?;
            assert_eq!(x.limit_denominator_big(max.clone())?, expected);
            assert_eq!(x.limit_denominator_big(&max + 1u8)?, x);
            let tie = Rational::from_ratio(BigInt::from(sign), &max * 2u8)?;
            assert_eq!(tie.limit_denominator_big(max.clone())?, Rational::ZERO);
        }
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn already_within_component_caps() -> Result<(), Box<dyn std::error::Error>> {
    use numkit::RationalRounding;
    for k in [127usize, 128, 200, 255, 1000, 2000] {
        let d = (BigUint::from(1u8) << k) + 1u8;
        let r = Rational::from_ratio(-BigInt::from(&d - 1u8), d)?;
        for mode in [
            RationalRounding::Floor,
            RationalRounding::Ceiling,
            RationalRounding::Nearest,
        ] {
            assert_eq!(r.limit_bits(k as u32 + 1, k as u32 + 1, mode)?, r);
            assert_ne!(r.limit_bits(k as u32 + 1, k as u32, mode)?, r);
            assert_eq!(r.limit_bits(0, k as u32, mode), Err(Invalid));
        }
    }
    Ok(())
}
