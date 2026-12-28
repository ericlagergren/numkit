//! Directed binary rounding using an exact magnitude comparison.

use core::cmp::Ordering;

use super::{BinaryCut, Format, reduced_parts};
use crate::Rational;

impl Format {
    /// Magnitude at a finite bit pattern or halfway to its successor.
    /// Subnormals use the minimum normal exponent without a hidden bit.
    /// At MAX the same spacing gives the overflow midpoint.
    fn boundary(self, bits: u64, midpoint: bool) -> Rational {
        let field = (bits >> self.fraction) as i32;
        let hidden = 1u64 << self.fraction;
        let fraction = bits & (hidden - 1);
        let m = if field == 0 {
            fraction
        } else {
            hidden + fraction
        };
        let e = field.max(1) - self.bias - self.fraction;
        let (m, e) = if midpoint {
            (2 * m + 1, e - 1)
        } else {
            reduced_parts(m, e)
        };
        Rational::from_reduced_dyadic(false, m, e)
    }

    /// Compare a finite magnitude with exact rational cuts. Positive
    /// encodings are ordered by value, and infinity is a strict upper
    /// bound. Equality at any finite candidate is exact. Otherwise the
    /// final comparison classifies the gap for every rounding mode.
    pub(crate) fn compare_cut(self, compare: impl Fn(Rational) -> Ordering) -> BinaryCut {
        if compare(Rational::ZERO).is_eq() {
            return BinaryCut {
                bits: 0,
                half: None,
            };
        }
        let (mut lo, mut hi) = (0, self.infinity());
        while hi - lo > 1 {
            let bits = lo + (hi - lo) / 2;
            match compare(self.boundary(bits, false)) {
                Ordering::Less => hi = bits,
                Ordering::Greater => lo = bits,
                Ordering::Equal => return BinaryCut { bits, half: None },
            }
        }
        BinaryCut {
            bits: lo,
            half: Some(compare(self.boundary(lo, true))),
        }
    }
}

#[test]
fn all_half_magnitudes_and_midpoints() -> Result<(), crate::ConversionError> {
    // Binary32 represents every magnitude and every midpoint of the
    // two 16-bit layouts exactly, including half the least subnormal.
    for format in [crate::HalfFormat::Binary16, crate::HalfFormat::BFloat16] {
        let layout = format.layout();
        for bits in 0..layout.infinity() as u16 {
            let x = format.to_f32(bits);
            let next = format.to_f32(bits + 1);
            let spacing = if next.is_infinite() {
                x - format.to_f32(bits - 1)
            } else {
                next - x
            };
            for (value, half) in [(x, None), (x + spacing * 0.5, Some(Ordering::Equal))] {
                let exact = Rational::from_f32(value)?;
                let cut = layout.compare_cut(|q| exact.cmp(&q));
                assert_eq!((cut.bits, cut.half), (u64::from(bits), half));
            }
        }
    }
    Ok(())
}

#[test]
fn binary64_midpoints() -> Result<(), crate::ConversionError> {
    // Arbitrary fractions exercise even the binary64 cuts outside the
    // coefficient limits of a linear algebraic defining polynomial.
    let two = Rational::from_integer(2);
    for (bits, spacing) in [
        (0, -1074),
        (f64::MIN_POSITIVE.to_bits() - 1, -1074),
        (1.0f64.to_bits() - 1, -53),
        (1.0f64.to_bits(), -52),
        (f64::MAX.to_bits(), 971),
    ] {
        let lower = Rational::from_f64(f64::from_bits(bits))?;
        let quarter = two.checked_powi(spacing - 2)?;
        for i in 0..=3 {
            let x = &lower + &quarter * Rational::from_integer(i);
            let cut = super::F64.compare_cut(|q| x.cmp(&q));
            assert_eq!(cut.bits, bits);
            assert_eq!(cut.half, (i != 0).then(|| i.cmp(&2)));
        }
    }
    Ok(())
}
